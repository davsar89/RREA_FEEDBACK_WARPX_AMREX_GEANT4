"""Far-field radio (sferic) waveform from a profiled-video capture directory.

Method (Dwyer & Cummer, JGR 118, 3769, 2013, doi:10.1002/jgra.50188; repo
copy docs/papers/tgf_radio_dwyer_cummer.pdf): for the azimuthally symmetric
RZ source only the vertical current moment M(t) = integral Jz dV [A*m] radiates, and
the radiation field of a compact vertical current element is

    E_theta(R, theta, t) = mu0 * sin(theta) / (4 pi R) * dM/dt  (retarded),

doubled for the perfectly conducting ground image when the receiver is at
the ground (their section 8).  dipole_field_terms() below carries that term
together with the near-field pair and the E_r component, so a near-field
consumer (the ALOFT EFCM panels of plot_rrea_radio_multiband.py) shares one
implementation with the far-field one.

The current capture contract records the current moments every diagnostic
interval in global_jz_kinetic_e_A_m (all kinetic electrons),
global_jz_positron_A_m, and global_jz_fluid_A_m (sigma*Ez conduction,
including low-energy electron and both ion drift channels). M(t) is their
sum. The companion global_jz_kinetic_e_ge_1MeV_A_m column is retained as a
diagnostic component. All four columns are required and must be finite.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

from rrea_video_contract import dedup_reduced_rows_by_step

C_LIGHT = 299792458.0  # m/s
MU0 = 1.25663706212e-6  # V*s/(A*m)
EPS0 = 8.8541878128e-12  # F/m
ELEMENTARY_CHARGE_C = 1.602176634e-19

# Dwyer & Cummer reference values used to normalize this run against an
# average TGF: the RREA front speed (Coleman & Dwyer 2006, their section 10.4),
# the runaway count of a 13 km source (section 10.3, k*N_TGF = 8.8e19 at
# k = 220 m), and the total runaway path length Omega (section 10.1).
BETA_AVALANCHE = 0.89
DC_N_TGF = 4.0e17
DC_OMEGA_M = 2.2e20

EXACT_JZ_COLUMNS = (
    "global_jz_kinetic_e_A_m",
    "global_jz_kinetic_e_ge_1MeV_A_m",
    "global_jz_positron_A_m",
    "global_jz_fluid_A_m",
)

# Quasi-electrostatic ordering policy (engineering gates, not constants of
# nature): eps_QE = L/(c*tau_M) compares electromagnetic communication time
# over L against the material Maxwell relaxation time.  Below the warning
# limit the QE ordering may be defensible; at/above the outside limit a
# same-step global field response is outside the intended model ordering.
QE_WARNING_LIMIT = 0.1
QE_OUTSIDE_LIMIT = 1.0
QE_DEFINITION_VERSION = "qe_validity_v2"
QE_FIELD_MODEL = "quasi_electrostatic_conductivity_poisson"
QE_SCOPE_FORMAT = "rrea_field_model_scope_v2"
QE_SCOPE_WATERMARK = "QE SCOPE NOT ESTABLISHED — MODEL-SCOPE OUTPUT, NOT A PREDICTION"
# Per-product scope contracts: the keys of each policy dict ARE the required
# metrics, each with its own sampling floor.  The radio products gate on the
# scale of the current that actually carries the recorded moment plus the
# domain metric; the energetic source-geometry sensitivities are reported but
# not gated (their frame cadence is a capture choice, not a product one).
# max_sample_gap_s is the density guard (it admits one skipped reduced row at
# the default 125 ns cadence); min_sample_count only rejects degenerate
# few-sample series, sized so a legitimate 2.5 us early-window artifact still
# passes rather than being pushed into a false model-scope override.
QE_PRODUCT_CONTRACTS = {
    "radio": {
        "fluid_current_rms": {"min_sample_count": 20, "max_sample_gap_s": 5.0e-7},
        "domain": {"min_sample_count": 20, "max_sample_gap_s": 2.5e-7},
    },
}


# CSV helpers duplicated from scripts/rrea_profiled_atmosphere.py (read_reduced
# / as_float) so this file runs self-contained against bare CSVs on OLIVIA.
def read_csv_rows(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        raise SystemExit(f"missing input file: {path}")
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise SystemExit(f"{path} has no data rows")
    return rows


def as_float(row: dict[str, str], key: str, default: float = math.nan) -> float:
    raw = (row.get(key) or "").strip()
    if not raw:
        return default
    try:
        return float(raw)
    except ValueError:
        return default


def load_reduced(path: Path) -> dict:
    ordered = dedup_reduced_rows_by_step(read_csv_rows(path), source=path)
    time_s = np.array([as_float(r, "time_s") for r in ordered])
    missing = [key for key in EXACT_JZ_COLUMNS if key not in ordered[0]]
    if missing:
        raise SystemExit(
            "rrea_reduced.csv is missing required exact current-moment columns: "
            + ", ".join(missing)
        )
    out: dict = {
        "time_s": time_s,
        "n_ge1MeV": np.nan_to_num(
            np.array([as_float(r, "N_kinetic_e_ge_1MeV_real", 0.0) for r in ordered])
        ),
        "n_kinetic": np.nan_to_num(
            np.array([as_float(r, "N_kinetic_e_real", 0.0) for r in ordered])
        ),
        "n_positron": np.nan_to_num(
            np.array([as_float(r, "N_positron_real", 0.0) for r in ordered])
        ),
    }
    for key in EXACT_JZ_COLUMNS:
        values = np.array([as_float(row, key) for row in ordered])
        if not np.all(np.isfinite(values)):
            raise SystemExit(
                f"rrea_reduced.csv exact current-moment column {key} "
                "contains a missing, malformed, or non-finite value"
            )
        out[key] = values
    # Fluid Maxwell time (domain min), nan-tolerant: older captures may
    # predate the column, and eps_QE degrades rather than failing the run.
    out["min_tau_m"] = np.array([as_float(r, "min_tau_m") for r in ordered])
    # sigma|Ez|-weighted conduction-current moments (captures from the B2
    # engine build onward); nan-tolerant for the same reason.
    for key in ("fluid_current_rms_r_m", "fluid_current_rms_z_m"):
        out[key] = np.array([as_float(r, key) for r in ordered])
    return out


def load_source_geometry(path: Path, min_macros: int) -> dict:
    """Read the energetic-source dimensions for smearing and eps_QE."""
    rows = read_csv_rows(path)
    peak = {"w": -1.0, "rms_r": math.nan, "rms_z": math.nan, "span_z": math.nan}
    frames: dict[str, list[float]] = {"time_s": [], "span_z_m": [], "max_r_m": []}
    for row in rows:
        w = as_float(row, "energetic_weight", 0.0)
        macros = as_float(row, "energetic_macro_count", 0.0)
        if not (w > 0.0) or macros < min_macros:
            continue  # zero-weight frames carry 0.0 placeholders for all means
        if w > peak["w"]:
            peak = {
                "w": w,
                "rms_r": as_float(row, "rms_r_m"),
                "rms_z": as_float(row, "rms_z_m"),
                "span_z": as_float(row, "max_z_m") - as_float(row, "min_z_m"),
            }
        # Per-frame extent series (eps_QE): as_float defaults to NaN and the
        # peak-only finiteness check below does not cover these rows.
        t_row = as_float(row, "time_s")
        span = as_float(row, "max_z_m") - as_float(row, "min_z_m")
        r_ext = as_float(row, "max_r_m")
        if all(math.isfinite(v) and v >= 0.0 for v in (t_row, span, r_ext)):
            frames["time_s"].append(t_row)
            frames["span_z_m"].append(span)
            frames["max_r_m"].append(r_ext)
    if peak["w"] < 0.0:
        raise SystemExit(
            "particle_moments.csv has no usable source-geometry frame "
            f"(>= {min_macros} macros)"
        )
    geometry_values = (peak["rms_r"], peak["rms_z"], peak["span_z"])
    if not all(math.isfinite(value) and value >= 0.0 for value in geometry_values):
        raise SystemExit("particle_moments.csv source geometry is missing or non-finite")
    return {
        "peak_rms_r_m": peak["rms_r"],
        "peak_rms_z_m": peak["rms_z"],
        "peak_span_z_m": peak["span_z"],
        "frames": {key: np.array(vals) for key, vals in frames.items()},
    }


def load_current_profile(path: Path) -> dict:
    """Read the dM/dz side-car (rrea_video/current_profile.csv, B3+ captures).

    Returns z-bin centers and per-component bin-integral series [A*m]: the
    bins of one row sum to the corresponding global_jz_* value, so the
    finite-source retarded integral can treat each bin as a vertical current
    element at its bin-center altitude.  Restart legs overlap like the
    reduced CSV: rows are deduped by step, keep-last.
    """
    rows = read_csv_rows(path)
    by_step: dict[int, dict] = {}
    for row in rows:
        by_step[int(float(row["step"]))] = row
    ordered = [by_step[key] for key in sorted(by_step)]
    first = ordered[0]
    nbins = int(float(first["nbins"]))
    z_lo, z_hi = float(first["z_lo_m"]), float(first["z_hi_m"])
    out = {
        "time_s": np.array([as_float(r, "time_s") for r in ordered]),
        "z_centers_m": z_lo + (np.arange(nbins) + 0.5) * (z_hi - z_lo) / nbins,
    }
    for comp in ("jz_fluid_A_m", "jz_kinetic_e_A_m", "jz_positron_A_m"):
        cols = [f"{comp}_b{b}" for b in range(nbins)]
        values = np.array([[as_float(r, c) for c in cols] for r in ordered])
        if not np.all(np.isfinite(values)):
            raise SystemExit(
                f"current_profile.csv component {comp} has a missing or "
                "non-finite value")
        out[comp] = values
    return out


def load_capture_extents(path: Path) -> dict:
    """Domain extents from rrea_video/video_capture_metadata.json.

    Single owner for "how big is the mesh" on the analysis side: eps_QE's
    domain ratio and the span-saturation warning both read it, so neither
    can hardcode one profile's geometry (capture_defaults is a 1.2 km
    radius; only the e125 profile is 10 km).
    """
    if not path.exists():
        raise SystemExit(f"missing capture metadata: {path}")
    try:
        meta = json.loads(path.read_text(encoding="utf-8"))
    except ValueError as exc:
        raise SystemExit(f"unreadable capture metadata {path}: {exc}")
    out = {}
    for key in ("r_max_m", "z_max_m"):
        value = float(meta.get(key, math.nan))
        if not (math.isfinite(value) and value > 0.0):
            raise SystemExit(f"capture metadata {path} lacks finite {key}")
        out[key] = value
    return out


def regrid_uniform(t: np.ndarray, series: list[np.ndarray]) -> tuple[np.ndarray, list[np.ndarray], float]:
    dt = float(np.median(np.diff(t)))
    jitter = float(np.max(np.abs(np.diff(t) - dt)))
    if jitter > 0.01 * dt:
        print(
            f"WARNING: non-uniform reduced sampling (max deviation {jitter:.3g} s "
            f"vs dt {dt:.3g} s); regridding by linear interpolation"
        )
    tu = np.arange(t[0], t[-1] + 0.5 * dt, dt)
    return tu, [np.interp(tu, t, y) for y in series], dt


def current_moment_series(
    capture_dir: Path,
    min_frame_macros: int = 10,
) -> dict:
    """Return the exact uniform-grid vertical current moment M(t) [A*m]."""
    reduced = load_reduced(capture_dir / "rrea_reduced.csv")
    geometry = None
    try:
        geometry = load_source_geometry(
            capture_dir / "rrea_video" / "particle_moments.csv", min_frame_macros
        )
    except SystemExit as exc:
        print(f"note: particle moments unavailable ({exc}); smearing estimate skipped")
    extents = None
    try:
        extents = load_capture_extents(
            capture_dir / "rrea_video" / "video_capture_metadata.json"
        )
    except SystemExit as exc:
        print(f"note: capture metadata unavailable ({exc}); "
              "eps_QE and span-saturation checks skipped")

    t_u, (jk, jg, jp, jf, n1, nk), dt = regrid_uniform(
        reduced["time_s"],
        [
            reduced["global_jz_kinetic_e_A_m"],
            reduced["global_jz_kinetic_e_ge_1MeV_A_m"],
            reduced["global_jz_positron_A_m"],
            reduced["global_jz_fluid_A_m"],
            reduced["n_ge1MeV"],
            reduced["n_kinetic"],
        ],
    )
    return {
        "t_s": t_u,
        "dt_s": dt,
        "m_moment": jk + jp + jf,
        "label": "recorded currents: kinetic e- + positrons + fluid conduction",
        "components": {
            "kinetic_e": jk,
            "kinetic_e_ge_1MeV": jg,
            "positron": jp,
            "fluid": jf,
        },
        "n_ge1MeV": n1,
        "n_kinetic": nk,
        "reduced": reduced,
        "source_geometry": geometry,
        "capture_extents": extents,
    }


def boxcar_kernel_taps(dt: float, window_s: float, n_samples: int) -> int:
    """Odd tap count boxcar will REALLY use (0 when it smooths nothing).

    The realized window is not the requested one: rounding to samples and then
    forcing an odd length can drop a sample, so a 0.5 us request at the
    production 125 ns cadence realizes as 3 taps = 0.375 us.  Any label that
    quotes a smoothing corner must be built from this, never from the request
    -- the figure printed a corner derived from the request for months.
    """
    n = int(round(window_s / dt))
    # np.convolve(..., "same") returns the KERNEL length when the kernel is
    # longer than the signal -- clamp (odd, <= len(y)) so short captures
    # keep their length.
    n = min(n, n_samples)
    if n % 2 == 0:
        n -= 1
    return n if n >= 3 else 0


def boxcar_corner_hz(dt: float, taps: int) -> float:
    """Exact -3 dB frequency of the realized `taps`-point moving average.

    |H(f)| = |sin(pi f N dt) / (N sin(pi f dt))| -- the discrete Dirichlet
    kernel, NOT the continuous 0.443/window approximation, which is wrong by
    40% once N is as small as 3.  Monotone below the first null at
    f = 1/(N dt), so bisect there.  Infinite when nothing is smoothed.
    """
    if taps < 3:
        return math.inf

    def magnitude(f: float) -> float:
        x = math.pi * f * dt
        return abs(math.sin(taps * x) / (taps * math.sin(x)))

    lo, hi = 0.0, 1.0 / (taps * dt)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if magnitude(mid) > 1.0 / math.sqrt(2.0):
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def boxcar(y: np.ndarray, dt: float, window_s: float) -> np.ndarray:
    n = boxcar_kernel_taps(dt, window_s, len(y))
    if n == 0:
        return y
    kernel = np.ones(n)
    # Edge-corrected normalization so the ends are unbiased.
    return np.convolve(y, kernel, "same") / np.convolve(np.ones_like(y), kernel, "same")


def butterworth_band_mask(freq: np.ndarray, f_lo: float, f_hi: float, order: int = 4) -> np.ndarray:
    # Zero-phase magnitude-only band-pass applied in the frequency domain
    # (acausal; fine for analysis, avoids Gibbs ringing of a hard mask and
    # avoids a scipy dependency).
    h = np.zeros_like(freq)
    positive = freq > 0
    f = freq[positive]
    h[positive] = 1.0 / np.sqrt(1.0 + (f_lo / f) ** (2 * order)) / np.sqrt(
        1.0 + (f / f_hi) ** (2 * order)
    )
    return h


def cumulative_charge_moment(m_moment: np.ndarray, dt: float) -> np.ndarray:
    """Trapezoid integral of a current moment, zero at the first sample."""
    return np.concatenate(
        [[0.0], np.cumsum(0.5 * (m_moment[1:] + m_moment[:-1]) * dt)]
    )


def dipole_field_terms(
    m_moment: np.ndarray,
    dt: float,
    distance_m: float,
    zenith_rad: float,
    image_factor: float = 1.0,
    *,
    p_moment: np.ndarray | None = None,
    dm_dt: np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Retarded vertical-dipole field terms [V/m] for one observer geometry.

    p_moment/dm_dt override the copies derived here.  A caller working on a
    RETARDED time axis must pass them, derived on the SOURCE axis: integrating
    a time-shifted current from zero silently discards whatever charge
    accumulated before that element's first retarded sample, which is a
    constant static offset per element (up to 8.3 us of missing current at the
    aircraft standoff here).  The RC high-pass hides it on the EFCM panels;
    the field-mill and static panels wear it.

    Jefimenko's equation for a compact vertical current element (Dwyer &
    Cummer eq 12) expanded into the standard dipole terms, with the charge
    moment p(t) = integral M dt:

        E_theta = sin(theta)/(4 pi eps0) [p/R^3 + M/(c R^2)] + radiation
        E_r     = 2 cos(theta)/(4 pi eps0) [p/R^3 + M/(c R^2)]

    The bracket is common to both components; E_r has no radiation term.
    Callers take the vertical component with

        e_z = e_r cos(theta) - e_theta sin(theta),

    which degenerates to E_r for an observer directly overhead (the LIP
    field-mill case, where the radiation term is exactly zero) and to
    -E_theta for a receiver on the ground at theta = 90 deg.  The EFCM's
    flat plate points along the aircraft heading and reads the HORIZONTAL
    in-plane component e_r sin(theta) + e_theta cos(theta) instead, which
    is sin(theta) cos(theta) (3N + S) in terms of the near bracket N and
    radiation magnitude S -- zero on axis AND at theta = 90 deg, maximal
    at 45 deg.  image_factor = 2 adds the co-directed perfectly conducting
    ground image (their section 8).
    """
    near = image_factor / (4.0 * math.pi * EPS0)
    if p_moment is None:
        p_moment = cumulative_charge_moment(m_moment, dt)
    if dm_dt is None:
        dm_dt = np.gradient(m_moment, dt)
    static = near * p_moment / distance_m**3
    induction = near * m_moment / (C_LIGHT * distance_m**2)
    radiation = image_factor * MU0 * dm_dt / (4.0 * math.pi * distance_m)
    sin_theta, cos_theta = math.sin(zenith_rad), math.cos(zenith_rad)
    return {
        "p_moment": p_moment,
        "e_theta_static": sin_theta * static,
        "e_theta_induction": sin_theta * induction,
        "e_theta_radiation": sin_theta * radiation,
        "e_r_static": 2.0 * cos_theta * static,
        "e_r_induction": 2.0 * cos_theta * induction,
    }


def radiated_field(
    m_moment: np.ndarray,
    dt: float,
    distance_m: float,
    zenith_rad: float,
    image_factor: float,
) -> np.ndarray:
    """Far-field E_theta radiation term alone."""
    return dipole_field_terms(
        m_moment, dt, distance_m, zenith_rad, image_factor
    )["e_theta_radiation"]


def finite_source_fields(
    profile: dict,
    t_s: np.ndarray,
    dt: float,
    observer_alt_msl_m: float,
    offset_m: float,
    z0_alt_msl_m: float,
    smooth_window_s: float = 0.0,
    retard_ref_m: float | None = None,
) -> dict[str, np.ndarray]:
    """Aircraft fields from the z-resolved current profile, bin by bin.

    A z-RESOLVED LINE DIPOLE, radially collapsed: each of the dM/dz side-car's
    z-bins is a vertical current element at its own slant range and polar
    angle, but the whole radial current distribution of a bin sits on the
    symmetry axis.  That is the model's binding approximation, not a detail:
    the run's own moments put ~2.2 km of rms radius on the conduction current,
    whose unresolved path spread (2 rms_r sin theta / c) is ~8 us at the
    aircraft -- 93% of the source-size smearing this module reports, and the
    reason source_context's corner, not the digitizer, bounds what these
    fields can say.  Resolving it needs (r, z) current, which the capture does
    not record.

    Within that approximation the axial treatment is the edge-charge model
    (lambda = -int dI/dz dt): adjacent bins' implicit edge charges telescope,
    and the residual per-bin multipole error is O((dz/R_b)^2) ~ 3e-5 here, so
    it removes the (L_z/R)^2 point-dipole geometry error that is of order
    unity at the aircraft standoff.  Current that exits the domain top has its
    charge left at the top edge: for an OPEN boundary that is a closure
    assumption, not charge conservation -- p = int M dt holds exactly only up
    to the boundary flux term, and the escaping charge physically keeps going.

    Returns e_z (vertical, +z up), e_h (horizontal in-plane, positive AWAY
    from the source axis -- instrument sign conventions belong to the
    caller), e_z_static (static terms only: what survives a field mill's
    quasi-static sampling), and m_check (the bin-summed moment, which must
    reproduce the reduced-CSV M(t) -- callers gate on it).

    retard_ref_m applies the DIFFERENTIAL retardation (R_b - ref)/c per
    bin.  Bin ranges span kilometres at the aircraft, ~19 us of relative
    delay against microsecond pulses; the common ref/c stays unapplied so
    every consumer keeps the repo's source-time axis convention.
    """
    m_bins = (
        profile["jz_fluid_A_m"]
        + profile["jz_kinetic_e_A_m"]
        + profile["jz_positron_A_m"]
    )
    t_prof = profile["time_s"]
    dt_prof = float(np.median(np.diff(t_prof))) if t_prof.size > 1 else dt
    smooth_taps = boxcar_kernel_taps(dt_prof, smooth_window_s, t_prof.size)
    e_z = np.zeros_like(t_s)
    e_h = np.zeros_like(t_s)
    e_z_static = np.zeros_like(t_s)
    m_check = np.zeros_like(t_s)
    delays_s: list[float] = []
    for i_bin, z_center in enumerate(profile["z_centers_m"]):
        vertical_m = observer_alt_msl_m - (z0_alt_msl_m + z_center)
        r_b = math.hypot(offset_m, vertical_m)
        theta_b = math.atan2(offset_m, vertical_m)
        t_bin = t_s
        delay_s = 0.0
        if retard_ref_m is not None:
            delay_s = (r_b - retard_ref_m) / C_LIGHT
            t_bin = t_s - delay_s
        delays_s.append(delay_s)
        # Smooth, integrate and differentiate on the SOURCE axis, then carry
        # all three to the retarded axis.  Interpolating the current alone and
        # rebuilding p from it there restarts the charge integral at whatever
        # sample the shift happens to land on.
        m_src = m_bins[:, i_bin]
        if smooth_taps:
            m_src = boxcar(m_src, dt_prof, smooth_window_s)
        p_src = cumulative_charge_moment(m_src, dt_prof)
        dm_src = np.gradient(m_src, dt_prof)
        # right=: values past the record only ever reach samples the caller
        # masks (see valid_interval_s); nothing inside the authenticated
        # window reads them, because p(t) depends on the current at t' <= t.
        m_b = np.interp(t_bin, t_prof, m_src, left=0.0, right=m_src[-1])
        p_b = np.interp(t_bin, t_prof, p_src, left=0.0, right=p_src[-1])
        dm_b = np.interp(t_bin, t_prof, dm_src, left=0.0, right=0.0)
        terms = dipole_field_terms(
            m_b, dt, r_b, theta_b, p_moment=p_b, dm_dt=dm_b)
        e_r = terms["e_r_static"] + terms["e_r_induction"]
        e_theta = (
            terms["e_theta_static"]
            + terms["e_theta_induction"]
            + terms["e_theta_radiation"]
        )
        sin_t, cos_t = math.sin(theta_b), math.cos(theta_b)
        e_z += e_r * cos_t - e_theta * sin_t
        e_h += e_r * sin_t + e_theta * cos_t
        e_z_static += (
            terms["e_r_static"] * cos_t - terms["e_theta_static"] * sin_t
        )
        # Un-shifted, un-smoothed sum: the conservation gate compares the
        # bins against the reduced-CSV moment, not against a filtered copy.
        m_check += np.interp(t_s, t_prof, m_bins[:, i_bin],
                             left=0.0, right=m_bins[-1, i_bin])
    # Observer times every bin can answer from recorded source, without
    # extrapolation: the farthest bin sets how late the window opens, the
    # nearest how early it must close.
    valid_lo = float(t_prof[0] + max(delays_s))
    valid_hi = float(t_prof[-1] + min(delays_s))
    return {"e_z": e_z, "e_h": e_h, "e_z_static": e_z_static,
            "m_check": m_check,
            "valid_interval_s": (valid_lo, valid_hi),
            "smooth_taps": smooth_taps,
            "smooth_window_s": smooth_taps * dt_prof,
            "smooth_corner_hz": boxcar_corner_hz(dt_prof, smooth_taps)}


def source_smear_s(
    axial_m: float,
    radial_m: float,
    zenith_rad: float,
    *,
    beta: float = BETA_AVALANCHE,
) -> float:
    """Source-size retardation spread for an extended source, in seconds.

    Dwyer & Cummer eqs 18--19: the axial term carries the
    ``(1 - beta cos theta)`` front-motion compression, because an avalanche
    advancing toward the observer partly outruns its own retardation, while
    the transverse term does not.  Both extents are passed already scaled, so
    the caller chooses the convention (a span, or twice an rms) --- which is
    the whole reason this is shared: the beam-weighted and fluid-weighted
    corners must differ only in WHICH current they describe, never in the
    geometry applied to it.

    The projection uses |cos theta| (a length) but the compression uses the
    SIGNED cosine, as the source equation does: below the source
    (theta > 90 deg) the front recedes and the spread GROWS.  Folding the sign
    into the compression too, as this once did, shrank the ground corner
    instead.

    beta is the front speed the compression assumes; pass 0.0 for a current
    that does not advance with the avalanche.  The conduction current is the
    case that matters -- it flows in the already-ionized channel and has no
    reason to travel at the runaway front's 0.89c.
    """
    cos_theta, sin_theta = math.cos(zenith_rad), math.sin(zenith_rad)
    return (
        axial_m * abs(cos_theta) * (1.0 - beta * cos_theta)
        + radial_m * sin_theta
    ) / C_LIGHT


def preferred_corner(context: dict) -> tuple[float, float, str]:
    """(corner_hz, smear_s, which current) to quote or draw.

    Prefer the fluid-weighted value wherever the capture recorded the
    sigma|Ez|-weighted moments: it describes the conduction current that
    carries ~88% of M, where the beam value describes the ~12% that streams
    across the whole domain.  Single owner of that choice, so the spectrum
    panel and the multiband figure cannot disagree about which corner a band
    is compared against.

    The smearing travels WITH the corner because they are one measurement:
    quoting a beam smearing beside a fluid corner invites a reader to check
    1/(2 pi t) and find it does not reproduce the number printed next to it.
    """
    fluid = context.get("corner_fluid_hz", math.nan)
    if math.isfinite(fluid):
        return float(fluid), float(context["smear_fluid_s"]), "fluid"
    return (float(context.get("corner_hz", math.nan)),
            float(context.get("smear_s", math.nan)), "beam")


def source_context(
    series: dict,
    distance_m: float,
    zenith_rad: float,
) -> dict:
    """Measured validity limits and TGF normalization for one geometry.

    Everything the figures used to assert as fixed prose is computed here
    from the run's own recorded geometry and currents:

    * source-size smearing, carrying the Dwyer & Cummer (1 - beta cos theta)
      front-motion compression on the axial term (their eqs 18-19; section
      13.4 notes it matters at small angles, i.e. for an overhead observer),
      and the corner frequency 1/(2 pi t_smear) above which a point-source
      waveform overestimates the emission;
    * the point-dipole error (L/R)^2 at the plotted standoff;
    * the fluid share of |M| at peak, ~87-89 percent measured in practice
      (their section 5.1).  The smearing above comes from the ENERGETIC-beam
      moments, which describe the minority current; where the capture records
      the sigma|Ez|-weighted fluid moments, the corner of the current that
      actually dominates M is reported beside it and is the one drawn.  The
      beam value is not a bound in a known direction -- on v14 the conduction
      current is the more compact of the two, so it sits BELOW the fluid
      corner;
    * the runaway count and path length the recorded current implies
      (their eq B2, I_re = e v N_re on the >= 1 MeV moment, which is the
      population their N_TGF counts, and Omega = sqrt(2 pi) k N), against an
      average TGF, because the absolute field amplitudes scale with the seed
      normalization of the run and not with any observed TGF.
    """
    m_moment = series["m_moment"]
    i_peak = int(np.argmax(np.abs(m_moment)))
    m_kinetic = series["components"]["kinetic_e_ge_1MeV"]
    j_peak = int(np.argmax(np.abs(m_kinetic)))
    n_re = abs(m_kinetic[j_peak]) / (
        ELEMENTARY_CHARGE_C * BETA_AVALANCHE * C_LIGHT
    )
    context = {
        "m_peak_A_m": float(m_moment[i_peak]),
        "t_peak_s": float(series["t_s"][i_peak]),
        "fluid_fraction": float(
            series["components"]["fluid"][i_peak] / m_moment[i_peak]
        )
        if m_moment[i_peak] != 0.0
        else math.nan,
        "n_re": float(n_re),
        "n_re_ratio": float(n_re / DC_N_TGF),
        "smear_s": math.nan,
        "corner_hz": math.nan,
        # Fluid-weighted counterparts; stay nan on captures older than the B2
        # engine build, which recorded no fluid-current moments.
        "smear_fluid_s": math.nan,
        "corner_fluid_hz": math.nan,
        "dipole_error": math.nan,
        "dipole_error_rms": math.nan,
        "omega_m": math.nan,
        "omega_ratio": math.nan,
    }
    geometry = series["source_geometry"]
    if geometry is not None:
        smear_s = source_smear_s(
            geometry["peak_span_z_m"], 2.0 * geometry["peak_rms_r_m"], zenith_rad)
        omega_m = math.sqrt(2.0 * math.pi) * geometry["peak_rms_z_m"] * n_re
        context.update(
            smear_s=smear_s,
            corner_hz=1.0 / (2.0 * math.pi * smear_s) if smear_s > 0.0 else math.inf,
            dipole_error=(geometry["peak_span_z_m"] / distance_m) ** 2,
            # The span is an EXTREMAL statistic that saturates at the mesh
            # (v9: 99.3% of the domain height), so also quote the rms-based
            # convention -- neither is small at aircraft standoff.
            dipole_error_rms=(2.0 * geometry["peak_rms_z_m"] / distance_m) ** 2,
            omega_m=omega_m,
            omega_ratio=omega_m / DC_OMEGA_M,
        )
        extents = series.get("capture_extents")
        if extents and geometry["peak_span_z_m"] > 0.9 * extents["z_max_m"]:
            print(
                f"WARN: energetic span_z {geometry['peak_span_z_m']:.0f} m is "
                f"{geometry['peak_span_z_m'] / extents['z_max_m']:.0%} of the "
                "domain height -- a domain-saturated extremal statistic; "
                "prefer the (2*rms_z/R)^2 convention"
            )
    context["summary"] = (
        f"source context: |M| peak {context['m_peak_A_m']:.3e} A*m "
        f"({context['m_peak_A_m'] / 1e6:.0f} kA*km, fluid conduction "
        f"{context['fluid_fraction'] * 100.0:.0f}% of it) at "
        f"t = {context['t_peak_s'] * 1e6:.1f} us; implied N_re = "
        f"{context['n_re']:.2e} ({context['n_re_ratio']:.0f}x the average-TGF "
        f"N_TGF = {DC_N_TGF:.0e}), Omega = {context['omega_m']:.2e} m "
        f"({context['omega_ratio']:.0f}x {DC_OMEGA_M:.1e} m) -- absolute "
        "amplitudes scale with this run's seed normalization, not with an "
        "observed TGF.\n"
        f"  at R = {distance_m / 1e3:.1f} km, theta = "
        f"{math.degrees(zenith_rad):.1f} deg: source-size smearing "
        f"{context['smear_s'] * 1e6:.2f} us (corner "
        f"{context['corner_hz'] / 1e3:.1f} kHz, taken from the energetic beam, "
        "not the dominant fluid current), point-dipole error "
        f"(L/R)^2 = {context['dipole_error']:.3g} (span-based), "
        f"(2*rms_z/R)^2 = {context['dipole_error_rms']:.3g}"
    )
    # Captures from the B2 engine build onward record the sigma|Ez|-weighted
    # fluid-current moments -- the channel actually carrying ~88% of M.
    red = series.get("reduced") or {}
    fluid_z = red.get("fluid_current_rms_z_m")
    if fluid_z is not None and np.any(np.isfinite(fluid_z)):
        j = int(np.argmin(np.abs(red["time_s"] - context["t_peak_s"])))
        if np.isfinite(fluid_z[j]) and fluid_z[j] > 0.0:
            context["fluid_rms_z_m"] = float(fluid_z[j])
            context["fluid_rms_r_m"] = float(red["fluid_current_rms_r_m"][j])
            context["dipole_error_fluid"] = (
                2.0 * context["fluid_rms_z_m"] / distance_m) ** 2
            # The smearing above describes the ENERGETIC BEAM, which carries
            # only ~12% of M. It is NOT a bound on the true corner from above,
            # as this once claimed: that rested on the conduction current being
            # "spread over the larger ionized track", and the run's own moments
            # say the opposite. Measured on v14 at the |M| peak, on one 2*rms
            # convention: beam rms_z 3746 m against fluid 422 m (rms_r 2124 vs
            # 2178), i.e. the conduction current is ~9x more COMPACT axially,
            # because the runaways stream across the whole domain while the
            # conduction current sits in the conductive channel. The beam
            # corner therefore lands BELOW the fluid one (9.4 vs 10.8 kHz at
            # ground, 11.9 vs 18.1 kHz at the aircraft). Quote the fluid one,
            # on the same 2*rms convention as dipole_error_fluid.
            # beta = 0: the conduction current flows in the channel the beam
            # already ionized, so it has no front advancing at 0.89c to
            # compress its own retardation.  Applying the beam's compression
            # here shortened the aircraft spread by ~16% (corner 15.2 -> 18.1
            # kHz), flattering exactly the number that bounds the model.
            smear_fluid_s = source_smear_s(
                2.0 * context["fluid_rms_z_m"],
                2.0 * context["fluid_rms_r_m"],
                zenith_rad,
                beta=0.0,
            )
            context["smear_fluid_s"] = smear_fluid_s
            context["corner_fluid_hz"] = (
                1.0 / (2.0 * math.pi * smear_fluid_s)
                if smear_fluid_s > 0.0 else math.inf)
            context["summary"] += (
                f"; FLUID-current rms_z = {context['fluid_rms_z_m'] / 1e3:.2f} km "
                f"(rms_r {context['fluid_rms_r_m'] / 1e3:.2f} km) at the |M| "
                f"peak -> (2*rms_z/R)^2 = {context['dipole_error_fluid']:.3g}, "
                f"smearing {smear_fluid_s * 1e6:.2f} us (corner "
                f"{context['corner_fluid_hz'] / 1e3:.1f} kHz, the dominant "
                "current rather than a bound)"
            )
    return context


def _validate_strict_time(name: str, time_s: np.ndarray) -> None:
    if time_s.ndim != 1:
        raise ValueError(f"{name} time array must be one-dimensional")
    if time_s.size and not np.all(np.isfinite(time_s)):
        raise ValueError(f"{name} time array contains non-finite values")
    if time_s.size > 1 and not np.all(np.diff(time_s) > 0.0):
        raise ValueError(f"{name} time array must be strictly increasing")


def _first_sample_at_or_above_s(
    time_s: np.ndarray, values: np.ndarray, threshold: float
) -> float:
    """First SAMPLED time at/above threshold -- never an interpolated crossing."""
    hit = np.flatnonzero(np.isfinite(values) & (values >= threshold))
    return math.nan if hit.size == 0 else float(time_s[hit[0]])


def _clip_series_to_window(
    time_s: np.ndarray, values: np.ndarray,
    window_s: tuple[float, float], *, name: str,
) -> tuple[np.ndarray, np.ndarray]:
    """Clip one continuous sampled series to the window WITHOUT extrapolating.

    Window endpoints are inserted by interpolation when samples bracket them.
    Internal gaps are not hidden: the returned series carries them, and the
    product gate enforces an allowed max_sample_gap_s.
    """
    _validate_strict_time(name, time_s)
    start_s, stop_s = window_s
    if not (math.isfinite(start_s) and math.isfinite(stop_s) and stop_s >= start_s):
        raise ValueError("analysis window must be finite and ordered")
    if time_s.size == 0 or start_s < time_s[0] or stop_s > time_s[-1]:
        coverage = (
            f"covers [{time_s[0]:.6g}, {time_s[-1]:.6g}] s"
            if time_s.size else "has no samples"
        )
        raise ValueError(
            f"{name} does not cover the requested analysis window "
            f"[{start_s:.6g}, {stop_s:.6g}] s without extrapolation ({coverage})"
        )
    interior = time_s[(time_s > start_s) & (time_s < stop_s)]
    clipped = np.unique(np.concatenate(([start_s], interior, [stop_s])))
    return clipped, np.interp(clipped, time_s, values)


def _qe_metric(
    time_s: np.ndarray, eps: np.ndarray, length_m: np.ndarray, *, definition: str
) -> dict:
    """One NAMED ordering metric: max ratio, sampled detections, coverage."""
    valid = (
        np.isfinite(time_s) & np.isfinite(eps) & np.isfinite(length_m)
        & (eps >= 0.0) & (length_m >= 0.0)
    )
    if not np.any(valid):
        return {"available": False, "status": "UNAVAILABLE", "definition": definition}
    t, v, length = time_s[valid], eps[valid], length_m[valid]
    _validate_strict_time(definition, t)
    i = int(np.argmax(v))
    maximum = float(v[i])
    return {
        "available": True,
        "status": (
            "OUTSIDE_QE_ORDERING" if maximum >= QE_OUTSIDE_LIMIT
            else "MARGINAL_QE_ORDERING" if maximum >= QE_WARNING_LIMIT
            else "WITHIN_QE_ORDERING"
        ),
        "definition": definition,
        "max": maximum,
        "time_of_max_s": float(t[i]),
        "length_m_at_max": float(length[i]),
        # Sampled DETECTIONS, not interpolated physical threshold crossings.
        "first_warning_sample_s": _first_sample_at_or_above_s(t, v, QE_WARNING_LIMIT),
        "first_outside_sample_s": _first_sample_at_or_above_s(t, v, QE_OUTSIDE_LIMIT),
        "sample_count": int(t.size),
        "sample_time_min_s": float(t[0]),
        "sample_time_max_s": float(t[-1]),
        "max_sample_gap_s": float(np.max(np.diff(t))) if t.size > 1 else math.inf,
    }


def qe_validity(
    reduced: dict, geometry: dict | None,
    domain_height_m: float, domain_radius_m: float,
    *, analysis_time_window_s: tuple[float, float] | None = None,
) -> dict:
    """Separately named quasi-electrostatic ORDERING diagnostics.

    eps_QE = L / (c * tau_M) compares the time electromagnetic information
    needs to cross L against the material relaxation time tau_M = eps0/sigma.
    One conductivity-Poisson solve communicates a change across the connected
    mesh within a single update, which is defensible only while eps_QE is
    small.  The thresholds below are repository engineering gates, not
    constants of nature.

    Nothing returned here claims physical validation.  A within-ordering
    result is necessary, never sufficient: it does not establish the closure,
    the boundary, field convergence, particle statistics, or radio timing.
    The legacy one-sided source definition is retained EXACTLY under its own
    name so historical numbers reproduce, with the more physical size
    sensitivities beside it rather than silently redefining it.
    """
    def unavailable(reason: str) -> dict:
        return {
            "available": False,
            "definition_version": QE_DEFINITION_VERSION,
            "field_model": QE_FIELD_MODEL,
            "overall_status": "UNAVAILABLE",
            "reason": reason,
            "metrics": {},
        }

    time_all = np.asarray(reduced["time_s"], dtype=float)
    tau_all = np.asarray(reduced.get("min_tau_m", []), dtype=float)
    if tau_all.size == 0:
        return unavailable("capture has no min_tau_m column")
    if time_all.shape != tau_all.shape:
        raise ValueError("time_s and min_tau_m must have identical shape")
    _validate_strict_time("reduced", time_all)
    # sigma == 0 cells write a finite 1.0e300 sentinel
    # (LowEnergyFluidState.cpp); the domain-min makes it rare, but exclude it
    # defensively or interp would blend it into real values.
    usable = np.isfinite(tau_all) & (tau_all > 0.0) & (tau_all < 1e299)
    if not np.any(usable):
        return unavailable("no usable min_tau_m samples")
    if not (
        math.isfinite(domain_height_m) and math.isfinite(domain_radius_m)
        and domain_height_m > 0.0 and domain_radius_m > 0.0
    ):
        raise ValueError("domain extents must be finite and positive")

    time_tau, tau = time_all[usable], tau_all[usable]
    if analysis_time_window_s is None:
        analysis_time_window_s = (float(time_tau[0]), float(time_tau[-1]))
    window = (float(analysis_time_window_s[0]), float(analysis_time_window_s[1]))

    t_dom, tau_dom = _clip_series_to_window(
        time_tau, tau, window, name="Maxwell-time series"
    )
    l_dom = np.full_like(t_dom, math.hypot(domain_height_m, domain_radius_m))
    metrics = {
        "domain": _qe_metric(
            t_dom, l_dom / (C_LIGHT * tau_dom), l_dom,
            definition="mesh diagonal / (c * domain-min CELL Maxwell time)",
        )
    }

    frames = (geometry or {}).get("frames", {})
    ft = np.asarray(frames.get("time_s", []), dtype=float)
    if ft.size:
        span_z = np.asarray(frames["span_z_m"], dtype=float)
        max_r = np.asarray(frames["max_r_m"], dtype=float)
        if not (ft.shape == span_z.shape == max_r.shape):
            raise ValueError("source geometry arrays have inconsistent shapes")
        # Restart legs can repeat a frame time.  Keep-last, matching the
        # reduced CSV's own dedup convention, rather than failing the figure.
        ft, keep = np.unique(ft[::-1], return_index=True)
        span_z, max_r = span_z[::-1][keep], max_r[::-1][keep]
        # Frames outside the window, or outside tau_M's own coverage, are
        # EXCLUDED rather than extrapolated onto.  Partial coverage cannot
        # pass silently: require_qe_scope checks each metric's span against
        # the window before letting a product use it.
        inside = (
            (ft >= window[0]) & (ft <= window[1])
            & (ft >= time_tau[0]) & (ft <= time_tau[-1])
        )
        ft, span_z, max_r = ft[inside], span_z[inside], max_r[inside]
        if ft.size:
            tau_at = np.interp(ft, time_tau, tau)
            for name, length, definition in (
                ("source_legacy_one_sided", np.maximum(span_z, max_r),
                 "legacy max(span_z_m, max_r_m) -- ONE-SIDED radius, energetic-"
                 "source geometry, domain-min cell Maxwell time"),
                ("source_axis_end_to_end", np.maximum(span_z, 2.0 * max_r),
                 "max(span_z_m, 2*max_r_m) end-to-end sensitivity"),
                ("source_bbox_diagonal", np.hypot(span_z, 2.0 * max_r),
                 "hypot(span_z_m, 2*max_r_m) bounding-box sensitivity"),
            ):
                metrics[name] = _qe_metric(
                    ft, length / (C_LIGHT * tau_at), length, definition=definition
                )

    rms_r = np.asarray(reduced.get("fluid_current_rms_r_m", []), dtype=float)
    rms_z = np.asarray(reduced.get("fluid_current_rms_z_m", []), dtype=float)
    if rms_r.shape == rms_z.shape == time_all.shape:
        finite = usable & np.isfinite(rms_r) & np.isfinite(rms_z)
        if np.any(finite):
            scale = 2.0 * np.maximum(
                np.maximum(rms_r[finite], 0.0), np.maximum(rms_z[finite], 0.0)
            )
            try:
                t_rms, scale = _clip_series_to_window(
                    time_all[finite], scale, window, name="fluid-current RMS scale"
                )
            except ValueError as exc:
                # Coverage is a property of the data, not of user input, so
                # this degrades to UNAVAILABLE and the product gate fails
                # closed on it -- it never silently becomes a pass.
                metrics["fluid_current_rms"] = {
                    "available": False, "status": "UNAVAILABLE",
                    "definition": str(exc),
                }
            else:
                metrics["fluid_current_rms"] = _qe_metric(
                    t_rms, scale / (C_LIGHT * np.interp(t_rms, time_tau, tau)), scale,
                    definition=(
                        "2*max(sigma|Ez|-weighted rms_r, rms_z) paired with the "
                        "domain-min cell Maxwell time"
                    ),
                )

    rank = {"WITHIN_QE_ORDERING": 0, "MARGINAL_QE_ORDERING": 1, "OUTSIDE_QE_ORDERING": 2}
    statuses = [m["status"] for m in metrics.values() if m.get("available")]
    return {
        "available": bool(statuses),
        "definition_version": QE_DEFINITION_VERSION,
        "field_model": QE_FIELD_MODEL,
        "analysis_time_window_s": [window[0], window[1]],
        "warning_threshold": QE_WARNING_LIMIT,
        "outside_threshold": QE_OUTSIDE_LIMIT,
        "overall_status": (
            max(statuses, key=rank.__getitem__) if statuses else "UNAVAILABLE"
        ),
        "metrics": metrics,
        "tau_m_min_s_in_window": float(np.min(tau_dom)),
        "interpretation": (
            "ordering diagnostic only; a within-ordering result is necessary "
            "but not sufficient evidence of validated timing"
        ),
    }


def require_qe_scope(
    qe: dict, *, sampling_policy_by_metric: dict, allow_outside_scope: bool
) -> str | None:
    """Fail closed, or return the watermark an overridden artifact must carry.

    Returns None when every metric this product requires is available, within
    ordering, and sampled densely enough to cover the artifact's own window.
    The policy dict's keys ARE the required-metric list, so a product cannot
    name a metric without also stating how densely it must be sampled.
    """
    failures: list[str] = []
    metrics = qe.get("metrics", {})
    window = qe.get("analysis_time_window_s", [math.nan, math.nan])
    start_s, stop_s = float(window[0]), float(window[1])
    for name, policy in sampling_policy_by_metric.items():
        metric = metrics.get(name)
        if metric is None or not metric.get("available", False):
            failures.append(f"{name}=UNAVAILABLE")
            continue
        if metric["status"] != "WITHIN_QE_ORDERING":
            failures.append(f"{name}={metric['status']}")
        count = int(metric["sample_count"])
        gap = float(metric["max_sample_gap_s"])
        max_gap = float(policy["max_sample_gap_s"])
        if count < int(policy["min_sample_count"]):
            failures.append(f"{name}=INSUFFICIENT_SAMPLE_COUNT({count})")
        if not math.isfinite(gap) or gap > max_gap:
            failures.append(f"{name}=SAMPLE_GAP({gap:.6g}s)")
        if not (
            metric["sample_time_min_s"] <= start_s + max_gap
            and metric["sample_time_max_s"] >= stop_s - max_gap
        ):
            failures.append(f"{name}=WINDOW_NOT_COVERED_WITHIN_ALLOWED_GAP")
    if not failures:
        return None
    message = "QE scope gate failed: " + "; ".join(failures)
    if not allow_outside_scope:
        raise SystemExit(
            f"{message}\nThe conductivity-Poisson field model cannot establish "
            "this artifact's timing over that window. Re-run with "
            "--allow-outside-qe-scope to emit it as a watermarked model-scope "
            "output, or narrow --qe-window-us to an interval that passes."
        )
    print(f"WARN: {message}")
    return QE_SCOPE_WATERMARK


def _json_finite(value):
    """NaN/inf have no JSON spelling; null reads correctly as 'no sample'."""
    if isinstance(value, dict):
        return {key: _json_finite(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_json_finite(item) for item in value]
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def write_field_model_scope(
    path: Path, qe: dict, sampling_policy_by_metric: dict, watermark: str | None
) -> None:
    """Machine-readable ANALYSIS provenance.

    This is not part of the immutable simulation-physics configuration: it
    records which field model produced the capture and what the analysis was
    permitted to claim from it.
    """
    metrics = qe.get("metrics", {})
    payload = {
        "format": QE_SCOPE_FORMAT,
        "field_model": qe.get("field_model", QE_FIELD_MODEL),
        "qe_definition_version": qe.get("definition_version", QE_DEFINITION_VERSION),
        "analysis_time_window_s": qe.get("analysis_time_window_s"),
        "required_metrics": sorted(sampling_policy_by_metric),
        "sampling_policy_by_metric": sampling_policy_by_metric,
        "overall_status": qe.get("overall_status", "UNAVAILABLE"),
        "first_outside_sample_by_metric_s": {
            name: metric.get("first_outside_sample_s")
            for name, metric in metrics.items()
        },
        "metrics": metrics,
        "override_used": watermark is not None,
        "scope_label": watermark,
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(_json_finite(payload), indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def qe_scope_for_product(
    series: dict, *, product: str = "radio",
    window_us: tuple[float, float] | None = None,
    allow_outside_scope: bool = False,
    sidecar_path: Path | None = None,
) -> tuple[dict, str | None]:
    """Compute, gate, and record ONE artifact's field-model scope.

    Both radio figures call this, so a single scope object -- one window, one
    set of statuses -- backs the terminal report, the figure caption, and the
    sidecar.  Downstream consumers must never recompute a second status.
    """
    policy = QE_PRODUCT_CONTRACTS[product]

    def unavailable(reason: str) -> dict:
        return {
            "available": False,
            "definition_version": QE_DEFINITION_VERSION,
            "field_model": QE_FIELD_MODEL,
            "overall_status": "UNAVAILABLE",
            "reason": reason,
            "metrics": {},
        }

    extents = series.get("capture_extents")
    if extents is None:
        qe = unavailable("capture extents unavailable")
    else:
        try:
            qe = qe_validity(
                series["reduced"], series["source_geometry"],
                extents["z_max_m"], extents["r_max_m"],
                analysis_time_window_s=(
                    None if window_us is None
                    else (window_us[0] * 1e-6, window_us[1] * 1e-6)
                ),
            )
        except ValueError as exc:
            # A window outside coverage (or malformed capture arrays) is a
            # fail-closed gate outcome with a readable reason, not a
            # traceback; the override still only yields a watermarked
            # model-scope artifact, never a silent pass.
            qe = unavailable(str(exc))
    if not qe.get("available") and qe.get("reason"):
        print(f"WARN: QE scope unavailable: {qe['reason']}")
    watermark = require_qe_scope(
        qe, sampling_policy_by_metric=policy,
        allow_outside_scope=allow_outside_scope,
    )
    if sidecar_path is not None:
        write_field_model_scope(sidecar_path, qe, policy, watermark)
    return qe, watermark


def format_qe_scope(qe: dict, watermark: str | None) -> str:
    """Terminal report: one line per named metric, then the scope label."""
    if not qe.get("available"):
        return f"field-model scope: UNAVAILABLE ({qe.get('reason', 'no metrics')})"
    window = qe["analysis_time_window_s"]
    lines = [
        f"field-model scope [{qe['field_model']}, {qe['definition_version']}] "
        f"over {window[0] * 1e6:.4g}-{window[1] * 1e6:.4g} us: "
        f"{qe['overall_status']}"
    ]
    for name, metric in qe["metrics"].items():
        if not metric.get("available"):
            lines.append(f"  {name}: UNAVAILABLE")
            continue
        first = metric["first_outside_sample_s"]
        lines.append(
            f"  {name}: max {metric['max']:.3g} at "
            f"{metric['time_of_max_s'] * 1e6:.1f} us "
            f"(L = {metric['length_m_at_max']:.0f} m), {metric['status']}, "
            + (f"first outside sample {first * 1e6:.1f} us"
               if math.isfinite(first) else "no outside sample")
        )
    lines.append(
        f"  tau_M min in window = {qe['tau_m_min_s_in_window'] * 1e6:.3g} us"
    )
    lines.append(
        f"  {watermark}" if watermark
        else "  ordering diagnostic only -- not a timing-validation claim"
    )
    return "\n".join(lines)


def scope_caption_note(qe: dict, watermark: str | None) -> str:
    """One caption sentence stating the artifact's field-model scope.

    Consumers must use THIS scope object's status -- never recompute another
    one -- so the caption, the terminal report, and the sidecar agree.
    """
    if watermark is not None:
        return f" {watermark}."
    if not qe.get("available"):
        return (
            " Field-model scope not quantified (no usable QE ordering "
            "metrics)."
        )
    return (
        f" Field-model scope: {qe['overall_status']} "
        f"(tau_M min = {qe['tau_m_min_s_in_window'] * 1e6:.3g} us over the "
        "analyzed window); an ordering diagnostic, not a timing validation."
    )


def apply_scope_watermark(fig, watermark: str | None) -> None:
    """Stamp an overridden figure so no crop can drop the scope label."""
    if watermark is None:
        return
    fig.text(
        0.5, 0.5, watermark.replace(" — ", "\n"),
        fontsize=18, color="#d62728", alpha=0.30, fontweight="bold",
        ha="center", va="center", rotation=30, zorder=1000, wrap=True,
    )


def amplitude_spectrum(
    e_field: np.ndarray,
    dt: float,
    window: str,
    gain: str = "coherent",
) -> tuple[np.ndarray, np.ndarray]:
    """One-sided |E(f)| [V/m/Hz].

    gain="coherent" preserves peak amplitude and is what the waveform panels
    want; gain="power" preserves energy (Parseval) and is what the spectral
    energy density needs.
    """
    y = e_field - np.mean(e_field)
    if window == "hann":
        w = np.hanning(len(y))
        y = y * w / (np.mean(w) if gain == "coherent" else math.sqrt(np.mean(w**2)))
    freq = np.fft.rfftfreq(len(y), dt)
    return freq, dt * np.abs(np.fft.rfft(y))


def spectral_energy_density(
    e_field: np.ndarray,
    dt: float,
    window: str = "hann",
) -> tuple[np.ndarray, np.ndarray]:
    """Radiated energy per unit area per unit frequency [J/(Hz m^2)].

    Dwyer & Cummer eqs 30-32 with |E| = c|B|: Parseval on S = c eps0 E^2
    gives the one-sided density 2 c eps0 |E(f)|^2.  This is the quantity
    their Figures 4, 5, 12 and 13 compare, and the one that constrains the
    number of avalanche pulses.  Their extra factor 4 for a ground receiver
    comes free when E already carries image_factor = 2.
    """
    freq, spec = amplitude_spectrum(e_field, dt, window, gain="power")
    return freq, 2.0 * C_LIGHT * EPS0 * spec**2


def figure_argument_parser(
    description: str, *, smooth_us_default: float, min_frame_macros_type=int
) -> argparse.ArgumentParser:
    """Common CLI preamble of the three figure scripts (radio, multiband,
    optical): positional capture dir, output PNG, smoothing, and the sparse-
    frame floor.  Script-specific flags are added by the caller."""
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("capture_dir", type=Path)
    parser.add_argument("--output", type=Path, required=True, help="output PNG")
    parser.add_argument("--smooth-us", type=float, default=smooth_us_default)
    parser.add_argument(
        "--min-frame-macros", type=min_frame_macros_type, default=10
    )
    return parser


def add_cloud_arguments(parser: argparse.ArgumentParser) -> None:
    """Cloud-transport flags shared by the optical and multiband figures."""
    parser.add_argument(
        "--no-cloud-scattering", dest="cloud_scattering", action="store_false",
        help="skip the cloudscat transport and show only the free-space "
             "1/(4 pi d^2) curves",
    )
    parser.set_defaults(cloud_scattering=True)
    parser.add_argument(
        "--cloud-top-km", type=float, default=16.0,
        help="cloud top MSL for the transport (default 16; cloudscat ships "
             "12, which is below this campaign's ~12.2 km emission altitude)",
    )
    parser.add_argument(
        "--cloud-photons", type=int, default=200_000,
        help="Monte Carlo photons per band (default 2e5; results are cached "
             "per case)",
    )


def add_qe_scope_arguments(parser: argparse.ArgumentParser) -> None:
    """Field-model scope flags shared by the two radio figure scripts."""
    parser.add_argument(
        "--qe-window-us", type=float, nargs=2, default=None,
        metavar=("T_LO", "T_HI"),
        help="source-time window [us] this artifact analyzes; the scope gate "
             "runs over exactly this interval (default: the full capture)",
    )
    parser.add_argument(
        "--allow-outside-qe-scope", action="store_true",
        help="emit the artifact anyway when the QE scope gate fails, "
             "watermarked as a model-scope output rather than a prediction",
    )


def main() -> None:
    parser = figure_argument_parser(
        __doc__.splitlines()[0], smooth_us_default=0.5
    )
    add_qe_scope_arguments(parser)
    parser.add_argument("--distance-km", type=float, default=100.0)
    parser.add_argument("--zenith-deg", type=float, default=90.0)
    parser.add_argument("--ground-image", dest="ground_image", action="store_true", default=True)
    parser.add_argument("--no-ground-image", dest="ground_image", action="store_false")
    parser.add_argument("--band", type=float, nargs=2, default=[1e3, 5e5], metavar=("F_LO", "F_HI"))
    parser.add_argument("--spectrum-window", choices=["hann", "none"], default="hann")
    parser.add_argument("--full-field", action="store_true",
                        help="also plot electrostatic + induction terms")
    args = parser.parse_args()

    series = current_moment_series(args.capture_dir, args.min_frame_macros)
    t_u = series["t_s"]
    dt = series["dt_s"]
    m_moment = series["m_moment"]
    reduced = series["reduced"]
    print(f"current-moment source: exact -- {series['label']}")

    i_peak = int(np.argmax(reduced["n_ge1MeV"]))
    n_peak = reduced["n_ge1MeV"][i_peak]
    pos_ratio = reduced["n_positron"][i_peak] / max(n_peak, 1.0)
    sub_ratio = (reduced["n_kinetic"][i_peak] - n_peak) / max(n_peak, 1.0)
    print(f"at N>=1MeV peak: positron/electron = {pos_ratio:.2e}, sub-MeV/ge-1MeV = {sub_ratio:.2f}")

    zenith_rad = math.radians(args.zenith_deg)
    distance_m = args.distance_km * 1e3
    context = source_context(series, distance_m, zenith_rad)
    print(context["summary"])
    qe, watermark = qe_scope_for_product(
        series,
        window_us=args.qe_window_us,
        allow_outside_scope=args.allow_outside_qe_scope,
        sidecar_path=args.output.with_name(
            args.output.stem + "_field_model_scope.json"
        ),
    )
    print(format_qe_scope(qe, watermark))

    m_smooth = boxcar(m_moment, dt, args.smooth_us * 1e-6)
    image = 2.0 if args.ground_image else 1.0
    terms = dipole_field_terms(m_smooth, dt, distance_m, zenith_rad, image)
    e_raw = terms["e_theta_radiation"]
    freq_mask = np.fft.rfftfreq(len(e_raw), dt)
    mask_h = butterworth_band_mask(freq_mask, args.band[0], args.band[1])
    e_band = np.fft.irfft(np.fft.rfft(e_raw) * mask_h, n=len(e_raw))
    freq, spec = amplitude_spectrum(e_raw, dt, args.spectrum_window)
    dmdt = np.gradient(m_smooth, dt)

    print(
        f"|E| peak = {np.max(np.abs(e_raw)):.2f} V/m at R={args.distance_km:.0f} km, "
        f"theta={args.zenith_deg:.0f} deg, image x{image:.0f}. Dwyer & Cummer 2013: "
        "~20 kA*km for the relativistic-feedback model (Fig B1; their lightning-"
        "source models reach 50-100+), peak current ~10-100 kA (section 13); the "
        "two measured LF events give ~0.45-1.2 V/m at 470-500 km (Figs 8-9, E = cB "
        "from 1.5/4 nT) after sensor response and ground-wave attenuation, so that "
        "amplitude is not a raw radiation field"
    )

    # --- outputs --------------------------------------------------------------
    args.output.parent.mkdir(parents=True, exist_ok=True)
    csv_path = args.output.with_suffix(".waveform.csv")
    comps = series["components"]
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        if watermark is not None:
            handle.write(f"# {watermark}\n")
        writer.writerow(
            ["t_s", "M_Am", "M_smooth_Am", "dMdt_Am_per_s",
             "E_raw_Vpm", "E_band_Vpm", "M_kinetic_e_Am",
             "M_fluid_Am", "M_positron_Am"]
        )
        for i in range(len(t_u)):
            writer.writerow(
                [f"{t_u[i]:.9e}", f"{m_moment[i]:.6e}", f"{m_smooth[i]:.6e}",
                 f"{dmdt[i]:.6e}", f"{e_raw[i]:.6e}", f"{e_band[i]:.6e}",
                 f"{comps['kinetic_e'][i]:.6e}",
                 f"{comps['fluid'][i]:.6e}",
                 f"{comps['positron'][i]:.6e}"]
            )

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    t_us = t_u * 1e6
    fig, axes = plt.subplots(3, 1, figsize=(11.0, 12.5), dpi=180)
    ax = axes[0]
    ax.plot(t_us, m_moment / 1e6, lw=0.9, color="#1f77b4", label=f"M(t): {series['label']}")
    ax.plot(t_us, comps["kinetic_e"] / 1e6, lw=0.7, ls="--", color="#ff7f0e",
            label="kinetic e-")
    ax.plot(t_us, comps["fluid"] / 1e6, lw=0.7, ls="--", color="#2ca02c",
            label="fluid conduction")
    ax.plot(t_us, comps["positron"] / 1e6, lw=0.7, ls=":", color="#d62728",
            label="positrons")
    ax.set_ylabel("current moment (kA km)")
    ax.legend(loc="lower left", fontsize=8)
    ax.set_title("Vertical current moment (negative: upward electrons, conventional current down)")

    ax = axes[1]
    ax.plot(t_us, e_raw, lw=0.7, color="#d62728", label="radiation term (raw)")
    ax.plot(t_us, e_band, lw=0.9, color="#2ca02c",
            label=f"band {args.band[0]/1e3:.0f}-{args.band[1]/1e3:.0f} kHz")
    if args.full_field:
        ax.plot(t_us, terms["e_theta_static"], lw=0.7, ls="--",
                label="electrostatic term")
        ax.plot(t_us, terms["e_theta_induction"], lw=0.7, ls=":",
                label="induction term")
    ax.set_ylabel(r"$E_\theta$ (V/m)")
    ax.legend(loc="upper left", fontsize=8)
    ax.set_title(
        rf"$E_\theta$ at R={args.distance_km:.0f} km, $\theta$={args.zenith_deg:.0f}$^\circ$"
        rf"{', PEC ground image x2' if args.ground_image else ''} "
        rf"(source time; add R/c = {distance_m/C_LIGHT*1e6:.0f} $\mu$s; "
        r"ground receiver sees $E_z \approx -E_\theta$)"
    )

    ax = axes[2]
    positive = freq > 0
    ax.loglog(freq[positive], np.maximum(spec[positive], 1e-30), lw=0.8, color="#9467bd")
    for f_edge in args.band:
        ax.axvline(f_edge, color="grey", ls="--", lw=0.7)
    ax.axvline(0.5 / dt, color="red", ls=":", lw=0.8)
    ax.text(0.5 / dt, ax.get_ylim()[0], " Nyquist", fontsize=7, color="red",
            rotation=90, va="bottom")
    corner_hz, _corner_smear_s, corner_from = preferred_corner(context)
    if math.isfinite(corner_hz):
        ax.axvline(corner_hz, color="#d62728", ls="--", lw=0.8)
        ax.text(corner_hz, ax.get_ylim()[0],
                f" source-size corner ({corner_from})",
                fontsize=7, color="#d62728", rotation=90, va="bottom")
    ax.set_xlabel("frequency (Hz)")
    ax.set_ylabel("spectral amplitude (V/m/Hz)")
    ax.set_title(f"Amplitude spectrum ({args.spectrum_window} window)")

    for ax in axes[:2]:
        ax.set_xlabel(r"source time ($\mu$s)")
        ax.grid(alpha=0.2)
    axes[2].grid(alpha=0.2, which="both")
    smear_note = (
        f"point-source retardation (smearing {context['smear_s'] * 1e6:.1f} us, "
        f"beam corner {context['corner_hz'] / 1e3:.0f} kHz"
        + (f"; fluid corner {context['corner_fluid_hz'] / 1e3:.0f} kHz"
           if math.isfinite(context["corner_fluid_hz"]) else "")
        + f"; point-dipole error (L/R)^2 = {context['dipole_error']:.3g})"
        if math.isfinite(context["smear_s"])
        else "point-source retardation (source-size smearing unavailable)"
    )
    caveats = (
        "Source: recorded per-step current moments (kinetic e- incl. sub-MeV, "
        "positrons, fluid conduction incl. ion drift). Remaining approximations: "
        f"{smear_note}; electrostatic-PIC source currents; PEC ground, no ionosphere "
        f"(R <~ 150 km). Amplitudes scale with this run's seed normalization: "
        f"implied N_re = {context['n_re']:.2e} = {context['n_re_ratio']:.0f}x the "
        "average-TGF value. Method: Dwyer & Cummer, JGR 2013, "
        "doi:10.1002/jgra.50188." + scope_caption_note(qe, watermark)
    )
    fig.text(0.01, 0.005, caveats, fontsize=6.5, va="bottom")
    apply_scope_watermark(fig, watermark)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(args.output)
    plt.close(fig)
    print(f"Wrote {args.output}")
    print(f"Wrote {csv_path}")


if __name__ == "__main__":
    main()
