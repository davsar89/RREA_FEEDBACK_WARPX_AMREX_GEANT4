"""Far-field radio (sferic) waveform from a profiled-video capture directory.

Method (Dwyer & Cummer, JGR 118, 3769, 2013, doi:10.1002/jgra.50188; repo
copy tgf_radio_dwyer_cummer.pdf): for the azimuthally symmetric RZ source
only the vertical current moment M(t) = integral Jz dV [A*m] radiates, and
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
    return out


def load_source_geometry(path: Path, min_macros: int) -> dict:
    """Read only the energetic-source dimensions needed for smearing."""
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
    }


def boxcar(y: np.ndarray, dt: float, window_s: float) -> np.ndarray:
    n = int(round(window_s / dt))
    # np.convolve(..., "same") returns the KERNEL length when the kernel is
    # longer than the signal -- clamp (odd, <= len(y)) so short captures
    # keep their length.
    n = min(n, len(y))
    if n % 2 == 0:
        n -= 1
    if n < 3:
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


def dipole_field_terms(
    m_moment: np.ndarray,
    dt: float,
    distance_m: float,
    zenith_rad: float,
    image_factor: float = 1.0,
) -> dict[str, np.ndarray]:
    """Retarded vertical-dipole field terms [V/m] for one observer geometry.

    Jefimenko's equation for a compact vertical current element (Dwyer &
    Cummer eq 12) expanded into the standard dipole terms, with the charge
    moment p(t) = integral M dt:

        E_theta = sin(theta)/(4 pi eps0) [p/R^3 + M/(c R^2)] + radiation
        E_r     = 2 cos(theta)/(4 pi eps0) [p/R^3 + M/(c R^2)]

    The bracket is common to both components; E_r has no radiation term.
    Callers take the vertical component with

        e_z = e_r cos(theta) - e_theta sin(theta),

    which degenerates to E_r for an observer directly overhead (the EFCM
    case, where the radiation term is exactly zero) and to -E_theta for a
    receiver on the ground at theta = 90 deg.  image_factor = 2 adds the
    co-directed perfectly conducting ground image (their section 8).
    """
    near = image_factor / (4.0 * math.pi * EPS0)
    p_moment = np.concatenate(
        [[0.0], np.cumsum(0.5 * (m_moment[1:] + m_moment[:-1]) * dt)]
    )
    static = near * p_moment / distance_m**3
    induction = near * m_moment / (C_LIGHT * distance_m**2)
    radiation = (
        image_factor * MU0 * np.gradient(m_moment, dt) / (4.0 * math.pi * distance_m)
    )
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
    * the fluid share of |M| at peak, which is >= 90 percent in practice
      (their section 5.1) -- the smearing above comes from the ENERGETIC-beam
      moments, so it bounds the true corner from ABOVE;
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
        "dipole_error": math.nan,
        "omega_m": math.nan,
        "omega_ratio": math.nan,
    }
    geometry = series["source_geometry"]
    if geometry is not None:
        cos_theta, sin_theta = abs(math.cos(zenith_rad)), math.sin(zenith_rad)
        smear_s = (
            geometry["peak_span_z_m"] * cos_theta
            * (1.0 - BETA_AVALANCHE * cos_theta)
            + 2.0 * geometry["peak_rms_r_m"] * sin_theta
        ) / C_LIGHT
        omega_m = math.sqrt(2.0 * math.pi) * geometry["peak_rms_z_m"] * n_re
        context.update(
            smear_s=smear_s,
            corner_hz=1.0 / (2.0 * math.pi * smear_s) if smear_s > 0.0 else math.inf,
            dipole_error=(geometry["peak_span_z_m"] / distance_m) ** 2,
            omega_m=omega_m,
            omega_ratio=omega_m / DC_OMEGA_M,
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
        f"{context['corner_hz'] / 1e3:.1f} kHz, an upper bound: taken from the "
        "energetic beam, not the dominant fluid current), point-dipole error "
        f"(L/R)^2 = {context['dipole_error']:.3g}"
    )
    return context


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


def main() -> None:
    parser = figure_argument_parser(
        __doc__.splitlines()[0], smooth_us_default=0.5
    )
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
    if math.isfinite(context["corner_hz"]):
        ax.axvline(context["corner_hz"], color="#d62728", ls="--", lw=0.8)
        ax.text(context["corner_hz"], ax.get_ylim()[0], " source-size corner",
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
        f"corner {context['corner_hz'] / 1e3:.0f} kHz; point-dipole error "
        f"(L/R)^2 = {context['dipole_error']:.3g})"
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
        "doi:10.1002/jgra.50188."
    )
    fig.text(0.01, 0.005, caveats, fontsize=6.5, va="bottom")
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(args.output)
    plt.close(fig)
    print(f"Wrote {args.output}")
    print(f"Wrote {csv_path}")


if __name__ == "__main__":
    main()
