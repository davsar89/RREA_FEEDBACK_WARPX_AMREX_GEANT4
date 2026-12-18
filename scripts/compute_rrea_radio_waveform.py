"""Compact-current-moment radio library for the multiband figure.

Method (Dwyer & Cummer, JGR 118, 3769, 2013, doi:10.1002/jgra.50188; repo
copy docs/papers/tgf_radio_dwyer_cummer.pdf): in the compact electric-dipole
approximation, axisymmetry leaves the vertical current moment
M(t) = integral Jz dV [A*m]. Its radiation field is

    E_theta(R, theta, t) = mu0 * sin(theta) / (4 pi R) * dM/dt  (retarded).

An image_factor of 2 applies the far-field PEC ground image (their
section 8). dipole_field_terms() also provides the Coulomb/induction terms.
Finite-source effects require the z-resolved or full Huygens reductions used
by plot_rrea_radio_multiband.py.

The current capture contract records the current moments every diagnostic
interval in global_jz_kinetic_e_A_m (all kinetic electrons),
global_jz_positron_A_m, and global_jz_fluid_A_m (the step-averaged fluid
face current Maxwell receives: drift and diffusion of every carrier). M(t) is
maxwell_jz_moment_A_m, the moment Ampere's law is actually sourced from
(chord-averaged kinetic + fluid face current, averaged over substeps). The
companion global_jz_kinetic_e_ge_1MeV_A_m column is the >= 1 MeV runaway
moment, used for the axial path length. All five columns are required and finite.

M(t) is the moment of the TRUNCATED source: an electron absorbed at the top
boundary stops contributing, so an escape burst injects a spurious dM/dt.
The escaped-charge diagnostic flags this truncation; it does not bound the
waveform error.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from rrea_profiled_atmosphere import read_csv_rows
from rrea_video_stream import dedup_reduced_rows_by_step
from rrea_run_support import (  # SI constants have one owner
    C as C_LIGHT, ELEMENTARY_CHARGE as ELEMENTARY_CHARGE_C, EPS0, MU0)

# Dwyer & Cummer (2013), eq. 36, assumed 13 km event.
DC_OMEGA_M = 2.2e20

JZ_COMPONENTS = {name: f"global_jz_{name}_A_m"
                 for name in ("kinetic_e", "kinetic_e_ge_1MeV", "positron", "fluid")}
EXACT_JZ_COLUMNS = (*JZ_COMPONENTS.values(), "maxwell_jz_moment_A_m")
PROFILE_SPECIES = ("jz_fluid_A_m", "jz_kinetic_e_A_m", "jz_positron_A_m")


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
        "n_ge1MeV": np.array([as_float(r, "N_kinetic_e_ge_1MeV_real") for r in ordered]),
    }
    for key in EXACT_JZ_COLUMNS:
        values = np.array([as_float(row, key) for row in ordered])
        if not np.all(np.isfinite(values)):
            raise SystemExit(
                f"rrea_reduced.csv exact current-moment column {key} "
                "contains a missing, malformed, or non-finite value"
            )
        out[key] = values
    # sigma|Ez|-weighted conduction-current moments, and the fluid moment's
    # electron share (pocket captures only; NaN otherwise).
    for key in ("fluid_current_rms_r_m", "fluid_current_rms_z_m",
                "global_jz_fluid_electron_A_m"):
        out[key] = np.array([as_float(r, key) for r in ordered])
    return out


def load_source_geometry(path: Path, min_macros: int) -> dict:
    """Energetic-source dimensions at the peak-weight frame."""
    rows = read_csv_rows(path)
    peak = {"w": -1.0, "rms_r": math.nan, "rms_z": math.nan, "span_z": math.nan}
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
    }


def load_current_profile(path: Path) -> dict:
    """Read the optional dM/dz side-car (rrea_video/current_profile.csv).

    Returns z-bin centers and per-component bin-integral series [A*m]: the
    bins of one row sum to the corresponding global_jz_* value, so the
    finite-source retarded integral can treat each bin as a vertical current
    element at its bin-center altitude.  Rows a restart re-appended are
    deduplicated by step, keeping the last.  fluid_face_overlap says how the
    fluid bins were made (fluid_profile_face_weights).
    """
    ordered = dedup_reduced_rows_by_step(read_csv_rows(path), source=path)
    first = ordered[0]
    nbins = int(float(first["nbins"]))
    z_lo, z_hi = float(first["z_lo_m"]), float(first["z_hi_m"])
    out = {
        "time_s": np.array([as_float(r, "time_s") for r in ordered]),
        "z_centers_m": z_lo + (np.arange(nbins) + 0.5) * (z_hi - z_lo) / nbins,
        "slab_m": (z_hi - z_lo) / nbins,
        "fluid_face_overlap": "fluid_face_overlap" in first,
    }
    for comp in PROFILE_SPECIES:
        cols = [f"{comp}_b{b}" for b in range(nbins)]
        values = np.array([[as_float(r, c) for c in cols] for r in ordered])
        if not np.all(np.isfinite(values)):
            raise SystemExit(
                f"current_profile.csv component {comp} has a missing or "
                "non-finite value")
        out[comp] = values
    return out


def fluid_profile_face_weights(nz: int, nbins: int, face_overlap: bool) -> np.ndarray:
    """(nz+1, nbins) share of Ez face j's moment in each fluid profile bin.

    Mirrors MaxwellJzMomentProfile (RreaMaxwellTMRZ.H): face j at z = j dz
    owns [j-1/2, j+1/2] dz clipped to the domain. Profiles with the
    fluid_face_overlap column share it by overlap, so every bin is an exact
    slab; older engines gave it whole to bin j*nbins//nz, so with nz = 1440
    and 128 bins the slabs held 12/11/11/11 faces. Weights times the face
    heights give each fluid bin's real height.
    """
    j = np.arange(nz + 1)
    if not face_overlap:
        weights = np.zeros((nz + 1, nbins))
        weights[j, np.minimum(j * nbins // nz, nbins - 1)] = 1.0
        return weights
    lo = np.maximum(j - 0.5, 0.0) * nbins / nz
    hi = np.minimum(j + 0.5, nz) * nbins / nz
    edges = np.arange(nbins + 1)
    overlap = np.minimum(hi[:, None], edges[1:]) - np.maximum(lo[:, None], edges[:-1])
    return np.clip(overlap, 0.0, None) / (hi - lo)[:, None]


def load_capture_extents(path: Path) -> dict:
    """Domain extents from rrea_video/video_capture_metadata.json.

    Surface-field and span checks both use this resolved geometry.
    """
    if not path.exists():
        raise SystemExit(f"missing capture metadata: {path}")
    try:
        meta = json.loads(path.read_text(encoding="utf-8"))
    except ValueError as exc:
        raise SystemExit(f"unreadable capture metadata {path}: {exc}") from exc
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
    """Return the recorded vertical current moment on a uniform time grid [A*m]."""
    reduced = load_reduced(capture_dir / "rrea_reduced.csv")
    geometry = None
    try:
        geometry = load_source_geometry(
            capture_dir / "rrea_video" / "particle_moments.csv", min_frame_macros
        )
    except SystemExit as exc:
        print(f"note: particle moments unavailable ({exc}); dipole-error estimate skipped")
    extents = None
    try:
        extents = load_capture_extents(
            capture_dir / "rrea_video" / "video_capture_metadata.json"
        )
    except SystemExit as exc:
        print(f"note: capture metadata unavailable ({exc}); span-saturation check skipped")

    keys = ("maxwell_jz_moment_A_m", *JZ_COMPONENTS.values())
    t_u, (moment, *parts), dt = regrid_uniform(reduced["time_s"], [reduced[k] for k in keys])
    return {
        "t_s": t_u, "dt_s": dt, "m_moment": moment,
        "components": dict(zip(JZ_COMPONENTS, parts, strict=True)),
        "reduced": reduced,
        "source_geometry": geometry,
        "capture_extents": extents,
    }


def boxcar_kernel_taps(dt: float, window_s: float, n_samples: int) -> int:
    """Odd tap count boxcar will REALLY use (0 when it smooths nothing).

    The realized window is not the requested one: rounding to samples and then
    forcing an odd length can drop a sample, so a 0.5 us request at 125 ns
    cadence realizes as 3 taps = 0.375 us. Labels use the realized window.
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


def rc_highpass(x: np.ndarray, tau_s: float, dt_s: float) -> np.ndarray:
    """Single-pole RC field-change response (decay constant tau).

    y[0] = 0 takes the first sample as the pre-record baseline: any static
    offset or initialization step already present at t = 0 is deliberately
    suppressed. This instrument-model convention is independent of the selected
    source model.
    Single owner for every instrument high-pass (the multiband EFCM panels);
    do not reimplement the recursion.
    """
    alpha = tau_s / (tau_s + dt_s)
    y = np.empty_like(x)
    y[0] = 0.0
    for i in range(1, len(x)):
        y[i] = alpha * (y[i - 1] + x[i] - x[i - 1])
    return y


def butterworth_filter(
    x: np.ndarray, dt: float, f_lo: float, f_hi: float, order: int = 4
) -> np.ndarray:
    """Analog Butterworth band-pass (f_lo = 0: low-pass), as a receiver
    responds: low-pass prod_k 1/(s/w_hi - p_k), left half-plane poles
    p_k = exp(i pi (2k + N + 1) / (2N)); high-pass is its s -> w_lo^2/s image.
    |H| = 1/sqrt(1 + (f/f_c)^2N) at each edge.  Causal only for f_hi well
    below the sample Nyquist (5 MHz on 125 ns samples leaks a 14% precursor).
    Applied by FFT on a record edge-padded by 40/w of the slowest edge (the
    least damped pole decays as exp(-0.38 w t)), so the circular wrap decays
    below 1e-6 inside the pad.
    """
    f_slow = f_lo if f_lo > 0.0 else f_hi
    n_pad = int(math.ceil(40.0 / (2.0 * math.pi * f_slow * dt)))
    x_pad = np.concatenate([np.full(n_pad, x[0]), x, np.full(n_pad, x[-1])])
    s = 2j * math.pi * np.fft.rfftfreq(len(x_pad), dt)
    poles = np.exp(1j * math.pi * (2 * np.arange(order) + order + 1) / (2 * order))
    h = 1.0 / np.prod(s[:, None] / (2.0 * math.pi * f_hi) - poles, axis=1)
    if f_lo > 0.0:
        h *= np.prod(s[:, None] / (2.0 * math.pi * f_lo - poles * s[:, None]), axis=1)
    y = np.fft.irfft(np.fft.rfft(x_pad) * h, n=len(x_pad))
    return y[n_pad:n_pad + len(x)]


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
    constant static offset per element. The RC high-pass hides it on EFCM panels;
    the field-mill and static panels wear it.

    The retarded Hertzian-dipole field of a compact vertical current element
    (the standard result, e.g. Jackson, Classical Electrodynamics sec. 9.2;
    Dwyer & Cummer's eq 12 is the companion B, induction + radiation only,
    with no electrostatic term), with p(t) = integral M dt:

        E_theta = sin(theta)/(4 pi eps0) [p/R^3 + M/(c R^2)] + radiation
        E_r     = 2 cos(theta)/(4 pi eps0) [p/R^3 + M/(c R^2)]

    The bracket is common to both components; E_r has no radiation term.
    `vertical_horizontal` projects them onto the observer's axes.
    image_factor = 2
    is the far-field ground-image approximation (their section 8), not an
    explicit image source with its own distance and retarded time.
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
        # The full components; the terms above are the decomposition.
        "e_theta": sin_theta * (static + induction + radiation),
        "e_r": 2.0 * cos_theta * (static + induction),
    }


def vertical_horizontal(e_r, e_theta, zenith_rad: float):
    """Spherical (E_r, E_theta) at zenith angle theta from +z, as the vertical
    E_z = E_r cos(theta) - E_theta sin(theta) and the away-from-axis horizontal
    E_h = E_r sin(theta) + E_theta cos(theta).

    Overhead (theta = 0) E_z = E_r, the LIP field-mill case with no radiation
    term, and E_h is exactly zero for a vertical dipole: the EFCM plate null.
    Broadside (theta = 90 deg) E_z = -E_theta.
    """
    sin_t, cos_t = math.sin(zenith_rad), math.cos(zenith_rad)
    return e_r * cos_t - e_theta * sin_t, e_r * sin_t + e_theta * cos_t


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
    symmetry axis. That is the binding approximation: source_context derives
    its unresolved radial smearing from each run's recorded moments. Resolving
    it requires an (r,z) current diagnostic, which the capture does not record.

    Within that approximation the axial treatment is the edge-charge model
    (lambda = -int dI/dz dt): adjacent bins' implicit edge charges telescope,
    and the residual per-bin multipole error is O((dz/R_b)^2), so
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
    bin. The common ref/c stays unapplied so
    every consumer keeps the repo's source-time axis convention.
    """
    m_bins = sum(profile[name] for name in PROFILE_SPECIES)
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
        # masks (see valid_interval_s); nothing inside the supported
        # window reads them, because p(t) depends on the current at t' <= t.
        m_b = np.interp(t_bin, t_prof, m_src, left=0.0, right=m_src[-1])
        p_b = np.interp(t_bin, t_prof, p_src, left=0.0, right=p_src[-1])
        dm_b = np.interp(t_bin, t_prof, dm_src, left=0.0, right=0.0)
        terms = dipole_field_terms(
            m_b, dt, r_b, theta_b, p_moment=p_b, dm_dt=dm_b)
        bin_z, bin_h = vertical_horizontal(terms["e_r"], terms["e_theta"], theta_b)
        e_z += bin_z
        e_h += bin_h
        e_z_static += vertical_horizontal(
            terms["e_r_static"], terms["e_theta_static"], theta_b)[0]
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


def source_context(
    series: dict,
    distance_m: float,
    zenith_rad: float,
) -> dict:
    """Measured validity limits and TGF normalization from the recorded run.

    * the point-dipole size parameter (L/R)^2 at the plotted standoff, span- and
      rms-based, for the energetic beam and the sigma|Ez|-weighted fluid;
    * the radial corner c/(2 pi rms_r sin theta) of the fluid current, above
      which the axis-collapsed dipole misses the broadside phase spread;
    * sampled occupancy and the axial path proxy over the recorded interval.
    """
    m_moment = series["m_moment"]
    i_peak = int(np.argmax(np.abs(m_moment)))
    red = series["reduced"]
    # D&C eq. 36. Counter-moving particles cancel inside the net axial moment.
    # Integrate on the actual diagnostic times, without inventing t=0 current.
    omega_m = float(np.trapezoid(np.abs(red[JZ_COMPONENTS["kinetic_e_ge_1MeV"]]),
                                 red["time_s"]) / ELEMENTARY_CHARGE_C)
    n_peak = np.max(red["n_ge1MeV"])
    omega_ratio = omega_m / DC_OMEGA_M
    normalization = (
        (f"peak in flight ≥1 MeV {n_peak:.3g}" if np.isfinite(n_peak)
         else "peak in flight unavailable")
        + f", recorded net axial path proxy {omega_m:.3g} m "
        f"({omega_ratio:.3g}× the D&C 13 km path reference, "
        "opposing currents cancel)")
    context = {
        "m_peak_A_m": float(m_moment[i_peak]),
        "t_peak_s": float(series["t_s"][i_peak]),
        "fluid_fraction": float(
            series["components"]["fluid"][i_peak] / m_moment[i_peak]
        )
        if m_moment[i_peak] != 0.0
        else math.nan,
        "n_peak": float(n_peak),
        "normalization": normalization,
        "dipole_error": math.nan,
        "dipole_error_rms": math.nan,
        "omega_m": omega_m,
        "omega_ratio": omega_ratio,
    }
    geometry = series["source_geometry"]
    if geometry is not None:
        context.update(
            dipole_error=(geometry["peak_span_z_m"] / distance_m) ** 2,
            # The span is an extremal statistic that can saturate at the mesh,
            # so also quote the rms-based convention.
            dipole_error_rms=(2.0 * geometry["peak_rms_z_m"] / distance_m) ** 2,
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
        f"M at peak magnitude {context['m_peak_A_m']:.3e} A*m "
        f"({context['m_peak_A_m'] / 1e6:.0f} kA*km, fluid conduction "
        f"{context['fluid_fraction'] * 100.0:.0f}% of it) at "
        f"t = {context['t_peak_s'] * 1e6:.1f} us, {normalization}.\n"
        f"  at R = {distance_m / 1e3:.1f} km, theta = "
        f"{math.degrees(zenith_rad):.1f} deg, dipole geometry scale "
        f"(L/R)^2 = {context['dipole_error']:.3g} (span-based), "
        f"(2*rms_z/R)^2 = {context['dipole_error_rms']:.3g}"
    )
    # Use the sigma|Ez|-weighted fluid-current moments when available.
    fluid_z = red.get("fluid_current_rms_z_m")
    if fluid_z is not None and np.any(np.isfinite(fluid_z)):
        j = int(np.argmin(np.abs(red["time_s"] - context["t_peak_s"])))
        if np.isfinite(fluid_z[j]) and fluid_z[j] > 0.0:
            context["fluid_rms_z_m"] = float(fluid_z[j])
            context["fluid_rms_r_m"] = float(red["fluid_current_rms_r_m"][j])
            context["dipole_error_fluid"] = (
                2.0 * context["fluid_rms_z_m"] / distance_m) ** 2
            # Beam and conduction-current extents can differ, so the component
            # dominating a run's recorded M must supply its own smearing scale.
            # The fluid current is assigned no advancing-front compression: it
            # flows in the ionized channel rather than with the runaway front.
            context["summary"] += (
                f"; FLUID-current rms_z = {context['fluid_rms_z_m'] / 1e3:.2f} km "
                f"(rms_r {context['fluid_rms_r_m'] / 1e3:.2f} km) at the |M| "
                f"peak -> (2*rms_z/R)^2 = {context['dipole_error_fluid']:.3g}"
            )
            # Collapsed onto the axis the current loses its broadside phase
            # spread k rms_r sin(theta); the compact source overestimates above.
            # At nadir (sin theta = 0) there is no spread, hence no corner.
            spread_m = context["fluid_rms_r_m"] * abs(math.sin(zenith_rad))
            if spread_m > 0.0:
                context["radial_corner_hz"] = C_LIGHT / (2.0 * math.pi * spread_m)
                context["summary"] += (
                    f"; radial corner c/(2 pi rms_r sin theta) = "
                    f"{context['radial_corner_hz'] / 1e3:.0f} kHz, above which "
                    "the collapsed dipole overestimates the radiation")
    return context


def record_truncation(e_field: np.ndarray) -> float:
    """|E_end - E_start| / peak, the step the periodic extension adds.

    ``radio_spectrum`` is the transient's spectrum only when this is
    small.  A record that stops mid-pulse (a stopped or still-running capture)
    carries a ~1/f step artifact instead; measured on a run ending at its peak
    it was 1.3x at 30-300 kHz and 5-30x at 0.3-1 MHz.
    """
    peak = float(np.max(np.abs(e_field)))
    return abs(float(e_field[-1] - e_field[0])) / peak if peak > 0.0 else 0.0


def radio_spectrum(e_theta: np.ndarray, dt: float, b_phi: np.ndarray | None = None):
    """Frequency, |E(f)| and signed radial AC fluence density [J/(Hz m²)].

    Parseval on (E × B).R_hat / mu0 in the observer plane. For E-only
    records assume a plane wave (Dwyer & Cummer 2013, eqs. 30–32).
    """
    def transform(field):
        return dt * np.fft.rfft(field - np.mean(field))

    e = transform(e_theta)
    amplitude = np.abs(e)
    density = (C_LIGHT * EPS0 * amplitude**2 if b_phi is None
               else (e * np.conj(transform(b_phi))).real / MU0)
    density[1:(len(e_theta) + 1) // 2] *= 2  # paired frequencies only
    return np.fft.rfftfreq(len(e_theta), dt), amplitude, density


def spectral_energy_density(e_field, dt, b_phi=None):
    """One-sided spectral fluence for callers that need only the energy."""
    frequency, _, density = radio_spectrum(e_field, dt, b_phi)
    return frequency, density


def receiver_window(t_s, moment, observer_s, f_low, edge_jump):
    """Estimate additional recording time [s] for the known source and receiver.

    Flag activity above 5% of peak |M| or |dM/dt|. Allow the slowest fourth-
    order Butterworth pole to decay to 5% after that last activity. The
    supplied observer times already include the geometry-dependent loss.
    A quiet end cannot rule out future pulses or unobserved source structure.
    """
    active = np.zeros(len(t_s), dtype=bool)
    for signal in (np.abs(moment), np.abs(np.gradient(moment, t_s))):
        active |= signal > 0.05 * signal.max()
    end = observer_s[-1]
    span = end - observer_s[0]
    reasons = []
    if edge_jump > 0.05:
        reasons.append("endpoint jump >5%")
    extra = 2 / f_low - span
    if extra > 0:
        reasons.append("under two periods")
    if active.any():
        last = t_s[active][-1]
        settling = -math.log(0.05) / (2 * math.pi * f_low * math.sin(math.pi / 8))
        extra = max(extra, last + settling - end)
        if last > end:
            reasons.append("source active beyond window")
        elif last + settling > end:
            reasons.append("receiver tail at risk")
    return reasons, max(0., extra)
