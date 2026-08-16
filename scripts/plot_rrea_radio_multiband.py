#!/usr/bin/env python3
"""Multi-band view of the RREA radio waveform from one capture directory.

Panels, in order: the electron thin-slab source lightcurve (linear, then
log), the photon thin-slab lightcurve, the 337.1 / 777.4 nm optical source
rates and ER-2 irradiance (standing rule), the two ALOFT EFCM channels at
the aircraft (along-heading plate component, source 5 km ahead by default),
the LIP field-mill panel (vertical field at nadir and the quasi-static step
a 50 S/s mill records), the ground-receiver LF (30-300 kHz, the Dwyer &
Cummer analysis band) and VLF (3-30 kHz, WWLLN-like) waveforms, and the
amplitude plus radiated-energy spectra -- all on one source-time axis. Row
indices come from the PANEL_* block below; never hand-count axes[n].

The three slab lightcurves need scripts/extract_rrea_band_series.py to have
run ON the capture host first (the frame stream never leaves it); the video
renderer's top strip draws the SAME CSVs, so the two products cannot
disagree. Slab altitudes belong to that script's BAND_SPECIES.

The instrument models (EFCM flat plate along heading with its exact nadir
null, per Kochkin et al. 2021; LIP field mills), the projections, the
per-run validity limits printed on the figure (point-dipole error, smearing
corner, seed normalization), and the ALOFT instrument constants below are
specified once in docs/RREA_WARPX_AMREX_ARCHITECTURE_GUIDE.tex, section
"Radio-emission waveforms"; they are not restated here. The two rules for reading a slab
curve (population not flux; a leading zero run is an occupancy floor, not an
empty slab) ARE printed on the figure, because a reader of the PNG has only
the PNG -- that copy is deliberate, and the guide is where the reasoning
lives.

Usage:
  python3 scripts/plot_rrea_radio_multiband.py CAPTURE_DIR --output out.png
"""

from __future__ import annotations

import argparse
import math
import textwrap
from pathlib import Path

import numpy as np

from rrea_cloud_scattering import OBSERVER_ALTITUDE_M_MSL
from extract_rrea_band_series import load_band_series, slab_label
from compute_rrea_optical_emissions import (
    E_PHOTON_337_J,
    E_PHOTON_777_J,
    capture_altitude_z0_m,
    observer_geometry,
    optical_series,
    scattered_irradiance,
)
from compute_rrea_radio_waveform import (
    add_cloud_arguments,
    figure_argument_parser,
    C_LIGHT,
    EPS0,
    amplitude_spectrum,
    boxcar,
    boxcar_corner_hz,
    boxcar_kernel_taps,
    butterworth_band_mask,
    current_moment_series,
    add_qe_scope_arguments,
    apply_scope_watermark,
    dipole_field_terms,
    finite_source_fields,
    format_qe_scope,
    load_current_profile,
    preferred_corner,
    qe_scope_for_product,
    scope_caption_note,
    source_context,
    spectral_energy_density,
)

BANDS = [
    ("LF 30-300 kHz", 3e4, 3e5, "#2ca02c"),
    ("VLF 3-30 kHz", 3e3, 3e4, "#1f77b4"),
]
EFCM_TAU_SLOW_S = 0.150   # ALOFT EFCM slow channel decay constant (nominal)
EFCM_TAU_FAST_S = 100e-6  # ALOFT EFCM fast channel decay constant (nominal)
EFCM_FNY_SLOW_HZ = 0.5e6  # slow channel digitizer Nyquist (1 MHz sampling)
EFCM_FNY_FAST_HZ = 5.0e6  # fast channel digitizer Nyquist (10 MHz sampling)
# (name, RC decay constant, digitizer Nyquist).  Kochkin et al. 2021 states
# the EFCM bandwidth "is not sufficiently understood beyond fast and slow";
# these values are the nominal ALOFT instrument-page figures.
EFCM_CHANNELS = (
    ("slow", EFCM_TAU_SLOW_S, EFCM_FNY_SLOW_HZ),
    ("fast", EFCM_TAU_FAST_S, EFCM_FNY_FAST_HZ),
)
# The dM/dz side-car's per-species bin columns, in the order the field model
# sums them.  Named once so the per-species decomposition below cannot drift
# from what finite_source_fields actually adds up.
PROFILE_SPECIES = ("jz_fluid_A_m", "jz_kinetic_e_A_m", "jz_positron_A_m")
LIP_SAMPLE_HZ = 50.0      # LIP rotating-vane field mills, samples per second
# Row order of the frozen layout, named once.  Inserting a panel used to mean
# hand-bumping four literal `axes[n]` offsets and the subplot count in five
# places; deriving all of them from this block makes a miscount impossible.
(
    PANEL_LIGHTCURVE,
    PANEL_LIGHTCURVE_LOG,
    PANEL_PHOTON_BAND,
    PANEL_OPTICAL_RATES,
    PANEL_OPTICAL_IRRADIANCE,
    PANEL_EFCM_FIRST,
) = range(6)
PANEL_LIP = PANEL_EFCM_FIRST + len(EFCM_CHANNELS)
PANEL_RADIO_FIRST = PANEL_LIP + 1
PANEL_SPECTRA = PANEL_RADIO_FIRST + len(BANDS)
PANEL_COUNT = PANEL_SPECTRA + 1


def mask_unauthenticated(
    y: np.ndarray, t_s: np.ndarray, interval: tuple[float, float] | None
) -> np.ndarray:
    """NaN outside the observer window every source bin can answer.

    Applied AFTER filtering, never before: rc_highpass is a recursion, so a
    leading NaN would poison the whole trace instead of blanking an edge.
    Outside this window the per-bin retardation would be reading source the
    capture never recorded, and the old behaviour -- holding the last current
    -- ramps the charge moment linearly for as long as you let it.
    """
    if interval is None:
        return y
    lo, hi = interval
    out = np.array(y, dtype=float, copy=True)
    out[(t_s < lo) | (t_s > hi)] = np.nan
    return out


def last_authenticated_index(
    t_s: np.ndarray, interval: tuple[float, float] | None
) -> int:
    """Index of the last sample inside the authenticated window.

    A headline read off ``[-1]`` lands on the most extrapolated sample in the
    record, which is exactly where the model is least defensible.
    """
    if interval is None:
        return len(t_s) - 1
    inside = np.flatnonzero(t_s <= interval[1])
    return int(inside[-1]) if inside.size else len(t_s) - 1


def rc_highpass(x: np.ndarray, tau_s: float, dt_s: float) -> np.ndarray:
    """Single-pole RC field-change response (decay constant tau).

    y[0] = 0 takes the first sample as the pre-record baseline: any step
    already present at t = 0 is deliberately suppressed. For standard
    captures that step is the artificial seed-injection impulse
    (M ~ N_seed e beta c ~ 1e-6 of the peak current moment), not signal.
    """
    alpha = tau_s / (tau_s + dt_s)
    y = np.empty_like(x)
    y[0] = 0.0
    for i in range(1, len(x)):
        y[i] = alpha * (y[i - 1] + x[i] - x[i - 1])
    return y


def butterworth_lowpass_mask(freq: np.ndarray, f_ny: float, order: int = 4) -> np.ndarray:
    """Zero-phase low-pass magnitude mask with h(0) = 1.

    compute_rrea_radio_waveform.butterworth_band_mask zeroes the DC bin
    (harmless for its band-pass callers, wrong for a low-pass: it would
    subtract the slow channel's mean), hence this dedicated mask.
    """
    return 1.0 / np.sqrt(1.0 + (freq / f_ny) ** (2 * order))


def apply_lowpass(x: np.ndarray, f_ny: float, dt_s: float) -> np.ndarray:
    """Zero-phase Butterworth low-pass at f_ny, edge-padded.

    FFT filtering is circular; the EFCM slow trace ends far from where it
    starts, so an unpadded filter smears the wrap discontinuity into spikes
    at both record edges. Constant edge padding of a few filter time
    constants keeps the ringing inside the cropped pads.
    """
    n_pad = max(int(round(4.0 / (f_ny * dt_s))), 8)
    x_pad = np.concatenate(
        [np.full(n_pad, x[0]), x, np.full(n_pad, x[-1])]
    )
    freq = np.fft.rfftfreq(len(x_pad), dt_s)
    y_pad = np.fft.irfft(
        np.fft.rfft(x_pad) * butterworth_lowpass_mask(freq, f_ny), n=len(x_pad)
    )
    return y_pad[n_pad:n_pad + len(x)]


def lip_vertical_field(
    m_moment: np.ndarray,
    dt: float,
    distance_m: float,
    zenith_rad: float,
) -> np.ndarray:
    """Vertical field E_z at the aircraft, all three retarded dipole terms.

    The LIP field mills read this component; +z up, so the negative moment
    of a downward-TGF charge transfer gives a negative step.
    """
    terms = dipole_field_terms(m_moment, dt, distance_m, zenith_rad)
    e_r = terms["e_r_static"] + terms["e_r_induction"]
    e_theta = (
        terms["e_theta_static"]
        + terms["e_theta_induction"]
        + terms["e_theta_radiation"]
    )
    return e_r * math.cos(zenith_rad) - e_theta * math.sin(zenith_rad)


def efcm_plate_field(
    m_moment: np.ndarray,
    dt: float,
    distance_m: float,
    zenith_rad: float,
) -> np.ndarray:
    """Field along the EFCM plate normal: horizontal, along heading.

    The EFCM "is a flat-plate antenna which is pointed straight ahead"
    (Kochkin et al. 2021, JGR 126, e2020JD033467), so it reads the
    horizontal in-plane component -- sin(theta)cos(theta)(3N + S), with an
    EXACT null for a vertical dipole at nadir (azimuthal symmetry, not a
    point-dipole artifact) and another at theta = 90 deg, maximal at 45.
    Sign: the source sits AHEAD of the aircraft, so the plate normal points
    toward the source azimuth = MINUS the away-from-axis direction;
    positive output = field pointing forward along heading.
    """
    terms = dipole_field_terms(m_moment, dt, distance_m, zenith_rad)
    e_r = terms["e_r_static"] + terms["e_r_induction"]
    e_theta = (
        terms["e_theta_static"]
        + terms["e_theta_induction"]
        + terms["e_theta_radiation"]
    )
    return -(e_r * math.sin(zenith_rad) + e_theta * math.cos(zenith_rad))


def run_label(capture_dir: Path) -> str:
    """Name the run a capture directory belongs to, in either layout.

    On the cluster the run name is one level up (``<run>/capture``); locally
    ``olivia.py pull-capture`` flattens that to ``<run>/``, so the parent is
    the cache directory.  Taking the parent unconditionally titled every
    figure drawn from a pulled capture "olivia_captures".
    """
    return (capture_dir.parent
            if capture_dir.name == "capture" else capture_dir).name


def draw_slab_panel(
    ax, band: dict | None, *, noun: str, color: str, log: bool
) -> None:
    """One thin-slab source lightcurve.

    `band` is None for a capture that has not been reduced (frames stay on the
    cluster): the row is KEPT and labelled rather than dropped, so the frozen
    layout never silently loses a panel.
    """
    if band is None:
        print(f"WARN: no {noun} slab series; run "
              "scripts/extract_rrea_band_series.py on the capture host")
        ax.set_title(f"{noun} slab lightcurve: not extracted for this capture",
                     loc="left")
        ax.text(0.5, 0.5, "run scripts/extract_rrea_band_series.py\n"
                          "on the capture to fill this panel",
                transform=ax.transAxes, ha="center", va="center",
                fontsize=9, color="0.45")
        ax.set_yticks([])
        return
    t_band_us = band["time_s"] * 1e6
    n_band = band["n_ge1MeV_real"]
    # A log panel needs a PEAK-RELATIVE floor, not an absolute one.  Clipping
    # at 1 particle spans ~15 decades on real slab data and pins most of the
    # curve on the floor line; the whole-domain electron panel this replaced
    # used peak/1e10, and dropping that was a visible regression.
    if log:
        peak = float(np.max(n_band)) if n_band.size else 0.0
        floor = peak / 1.0e10 if peak > 0.0 else 1.0
        ax.plot(t_band_us, np.clip(n_band, floor, None), lw=1.1, color=color)
        ax.set_ylim(bottom=floor)
    else:
        ax.plot(t_band_us, n_band, lw=1.1, color=color)
    i_pk = int(np.argmax(n_band))
    ax.axvline(t_band_us[i_pk], color=color, ls=":", lw=0.8)
    # A leading run of exactly-zero frames is a MACROPARTICLE OCCUPANCY floor,
    # not an empty slab: the grid holds the density of the SAMPLED population,
    # so the outermost nonzero cell sits wherever a macroparticle happened to
    # reach, and a slab stays empty while it is in the far tail.  Reading the
    # turn-on as a physical arrival would be wrong -- 1 MeV photons cross the
    # domain ballistically in tens of ns -- so shade it and say so.
    # Titles stay one line: the population-not-flux caveat and the occupancy
    # explanation are stated ONCE in the figure caption instead of three times
    # here, where they overran the canvas and were clipped.
    note = ""
    filled = np.flatnonzero(n_band > 0.0)
    if filled.size and filled[0] > 0:
        ax.axvspan(t_band_us[0], t_band_us[filled[0]], color="0.6", alpha=0.18)
        note = f"; shaded {int(filled[0])}/{n_band.size} frames empty"
    if log:
        ax.set_yscale("log")
    title, y_label = slab_label(band, "photon" if noun == "photons" else "electron")
    ax.set_title(
        title
        + (", log" if log else "")
        + f"; peak {n_band[i_pk]:.2e} at t = {t_band_us[i_pk]:.1f} us"
        f"{note})",
        loc="left",
    )
    ax.set_ylabel(y_label)


def draw_lip_panel(
    ax,
    t_us: np.ndarray,
    e_z: np.ndarray,
    e_z_static: np.ndarray,
    note: str,
    reference: np.ndarray | None = None,
) -> None:
    """The LIP field-mill panel: vertical field at nadir, raw and static.

    A rotating-vane mill reads the ABSOLUTE field including DC, so nothing
    here passes through rc_highpass (whose y[0] = 0 deliberately kills
    steps) or any low-pass: the event is far shorter than one 20 ms sample,
    so what the 50 S/s record shows is the quasi-static step between the
    samples bracketing it -- the final static level, drawn as the dotted
    line.  The raw curve is the summed incident field the mill cannot
    resolve.  Sign is the physics convention (+z up): a negative moment
    steps the field down.  `reference`, when given, is the point-dipole
    E_z overlaid so the finite-source geometry correction is visible.
    """
    ax.plot(t_us, e_z, lw=1.0, color="#17becf", label="E$_z$ (raw)")
    ax.plot(t_us, e_z_static, lw=0.8, ls="--", color="#1f77b4",
            label="static term")
    if reference is not None:
        ax.plot(t_us, reference, lw=0.8, ls="--", color="0.55",
                label="point dipole")
    # Read the step at the last AUTHENTICATED sample, not [-1]: with masking
    # the tail is NaN, and before masking it was the most extrapolated sample
    # in the record -- the least defensible place to take a headline number.
    finite = np.flatnonzero(np.isfinite(e_z_static))
    step = float(e_z_static[finite[-1]]) if finite.size else float("nan")
    ax.axhline(step, ls=":", lw=1.0, color="#d62728")
    ax.set_ylabel("E$_z$ (V/m)")
    ax.legend(loc="upper left", fontsize=8, ncols=3)
    ax.set_title(
        f"LIP field mills, vertical E$_z$ at nadir: raw peak "
        f"{np.nanmax(np.abs(e_z)):.2g} V/m; quasi-static step {step:.2g} V/m "
        f"= what a {LIP_SAMPLE_HZ:.0f} S/s mill records (event << one "
        f"sample){note}",
        loc="left",
    )


def main() -> None:
    parser = figure_argument_parser(__doc__, smooth_us_default=0.5)
    parser.add_argument("--title", default=None)
    parser.add_argument("--layout", choices=("tall", "print"), default="tall",
                        help="'tall' (default) is the one-column deliverable "
                             "shape; 'print' folds the same panels into two "
                             "columns so the figure fits a page without "
                             "shrinking the titles into illegibility")
    parser.add_argument("--distance-km", type=float, default=100.0,
                        help="HORIZONTAL distance along the ground to the "
                             "LF/VLF receiver (slant range and zenith angle "
                             "are derived from the source altitude)")
    parser.add_argument("--observer-altitude-km-msl", type=float,
                        default=OBSERVER_ALTITUDE_M_MSL / 1e3,
                        help="observer MSL altitude for the EFCM and optical "
                             "panels (default %(default)g km: the ER-2 "
                             "aircraft)")
    parser.add_argument("--efcm-offset-km", type=float, default=5.0,
                        help="HORIZONTAL distance the source sits AHEAD of "
                             "the aircraft along heading (default "
                             "%(default)g km, the illustrative geometry). "
                             "The EFCM plate normal points along heading "
                             "(Kochkin et al. 2021), so the instrument has "
                             "an EXACT null for a vertical dipole at nadir "
                             "-- 0 shows that null, not a prediction")
    parser.add_argument("--optical-distance-km", type=float, default=None,
                        help="observer distance for the optical irradiance "
                             "panel ONLY; by default it uses the nadir/LIP "
                             "geometry (ER-2 directly overhead)")
    add_cloud_arguments(parser)
    add_qe_scope_arguments(parser)
    args = parser.parse_args()

    series = current_moment_series(args.capture_dir, args.min_frame_macros)
    # Gate BEFORE the expensive optical transport: a fail-closed scope error
    # should cost seconds, not a cloudscat Monte Carlo run.
    qe, qe_watermark = qe_scope_for_product(
        series,
        window_us=args.qe_window_us,
        allow_outside_scope=args.allow_outside_qe_scope,
        sidecar_path=args.output.with_name(
            args.output.stem + "_field_model_scope.json"
        ),
    )
    print(format_qe_scope(qe, qe_watermark))
    t_s, dt = series["t_s"], series["dt_s"]
    m_smooth = boxcar(series["m_moment"], dt, args.smooth_us * 1e-6)
    t_us = t_s * 1e6
    optical = optical_series(args.capture_dir, min_frame_macros=args.min_frame_macros)
    scattered = (
        scattered_irradiance(
            optical,
            observer_alt_m=args.observer_altitude_km_msl * 1e3,
            n_photons=args.cloud_photons,
            cloud_top_m=args.cloud_top_km * 1e3)
        if args.cloud_scattering else None)

    # One emission-weighted source altitude sets all three geometries: the
    # EFCM (aircraft, source ahead along heading), the LIP + optical panels
    # (aircraft at nadir -- LIP reads the vertical field there and FEGS is
    # nadir-viewing), and the ground receiver's slant path.
    src_alt_m, efcm_r_m, efcm_zenith, efcm_label = observer_geometry(
        optical["alt_m"], optical["r337_lo"],
        args.observer_altitude_km_msl * 1e3, args.efcm_offset_km * 1e3,
    )
    _, lip_r_m, lip_zenith, lip_label = observer_geometry(
        optical["alt_m"], optical["r337_lo"],
        args.observer_altitude_km_msl * 1e3, 0.0,
    )
    _, ground_r_m, ground_zenith, _ = observer_geometry(
        optical["alt_m"], optical["r337_lo"], 0.0, args.distance_km * 1e3,
    )
    efcm_label = f"ER-2 {efcm_label}"
    lip_label = f"ER-2 {lip_label}"
    e_raw = dipole_field_terms(
        m_smooth, dt, ground_r_m, ground_zenith, 2.0
    )["e_theta_radiation"]
    spec_f, spec_a = amplitude_spectrum(e_raw, dt, "hann")
    _, spec_phi = spectral_energy_density(e_raw, dt, "hann")
    freq = np.fft.rfftfreq(len(e_raw), dt)

    ground = source_context(series, ground_r_m, ground_zenith)
    aircraft = source_context(series, efcm_r_m, efcm_zenith)
    print(ground["summary"])
    air_corner_hz, air_smear_s, air_corner_from = preferred_corner(aircraft)
    gnd_corner_hz, gnd_smear_s, gnd_corner_from = preferred_corner(ground)
    print(f"  at the aircraft ({efcm_label}): smearing "
          f"{air_smear_s * 1e6:.2f} us (corner "
          f"{air_corner_hz / 1e3:.1f} kHz, {air_corner_from}), "
          f"point-dipole error "
          f"(L/R)^2 = {aircraft['dipole_error']:.3g}")

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # One column is the deliverable shape and stays the default.  The `print`
    # layout folds the SAME panels into two columns for a page-sized figure:
    # the tall figure has to be scaled to ~25% to fit a portrait page, which
    # renders the panel titles -- where the validity block lives -- at about
    # 2 pt.  The split is at PANEL_EFCM_FIRST, so the source and optical
    # panels sit in one column and the instrument panels in the other; the
    # PANEL_* block still owns which panels exist and how many.
    # Panel titles carry the validity block, so they are long: at 9 pt they
    # overrun a half-width panel and collide with the next column.  One knob,
    # not eight literals -- the titles inherit it.
    plt.rcParams["axes.titlesize"] = 5.4 if args.layout == "print" else 9.0
    if args.layout == "print":
        rows = max(PANEL_EFCM_FIRST, PANEL_COUNT - PANEL_EFCM_FIRST)
        fig, grid = plt.subplots(rows, 2, figsize=(16.0, 1.7 * rows),
                                 constrained_layout=True)
        axes = list(grid[:PANEL_EFCM_FIRST, 0]) + list(grid[:, 1])
        for spare in grid[PANEL_EFCM_FIRST:, 0]:
            spare.set_axis_off()
        # The odd panel count leaves one cell empty; the footnote goes THERE
        # rather than under the figure, where two columns leave it no room and
        # it lands on the bottom panel's axis labels.
        caption_ax = grid[PANEL_EFCM_FIRST, 0]
    else:
        caption_ax = None
        fig, axes = plt.subplots(
            PANEL_COUNT, 1, figsize=(11.5, 2.6 * PANEL_COUNT),
            constrained_layout=True,
        )
    fig.suptitle(
        (args.title or run_label(args.capture_dir))
        + f"\nEFCM source {args.efcm_offset_km:.0f} km ahead; LIP + optical "
        f"at the {lip_label}; LF/VLF at ground, "
        f"{args.distance_km:.0f} km horizontal; source time throughout",
        fontsize=11,
    )

    # All three source lightcurves are THIN SLABS (user 2026-08-02), read from
    # the same CSVs the video's strip draws, so figure and video cannot show
    # different quantities under the same name.  Each is a POPULATION inside
    # the slab, never a flux through it: the frame stream stores densities with
    # no direction, so a crossing rate is not recoverable from it.
    electron_band = load_band_series(args.capture_dir, "electron")
    photon_band = load_band_series(args.capture_dir, "photon")
    draw_slab_panel(axes[PANEL_LIGHTCURVE], electron_band,
                    noun="electrons", color="#ff7f0e", log=False)
    draw_slab_panel(axes[PANEL_LIGHTCURVE_LOG], electron_band,
                    noun="electrons", color="#ff7f0e", log=True)
    draw_slab_panel(axes[PANEL_PHOTON_BAND], photon_band,
                    noun="photons", color="#2ca02c", log=True)

    ax = axes[PANEL_OPTICAL_RATES]
    t_opt_us = optical["t_s"] * 1e6
    ax.fill_between(t_opt_us, np.clip(optical["r337_lo"], 1.0, None),
                    np.clip(optical["r337_hi"], 1.0, None),
                    color="#1f77b4", alpha=0.35)
    ax.plot(t_opt_us, optical["r337_lo"], lw=1.0, color="#1f77b4",
            label="337.1 nm N$_2$ 2P(0,0)")
    ax.fill_between(t_opt_us, np.clip(optical["r777_lo"], 1.0, None),
                    np.clip(optical["r777_hi"], 1.0, None),
                    color="#d62728", alpha=0.25)
    ax.plot(t_opt_us, optical["r777_mid"], lw=1.0, color="#d62728",
            label="777.4 nm OI (x/3)")
    ax.set_yscale("log")
    lo_floor = max(np.max(optical["r337_hi"]) / 1e8, 1.0)
    ax.set_ylim(bottom=lo_floor)
    ax.set_ylabel("ph/s")
    ax.legend(loc="lower right", fontsize=8, ncols=2)
    i_opt = int(np.argmax(optical["r337_lo"]))
    ax.set_title(
        f"optical source rates (ASIM/MMIA bands; peak 337 = "
        f"{optical['r337_lo'][i_opt]:.2g} ph/s at {t_opt_us[i_opt]:.1f} us, "
        f"337/777 ~ {optical['r337_lo'][i_opt]/max(optical['r777_mid'][i_opt],1.0):.0f}; "
        "degradation term + Xu-2015 field-enhancement estimate)",
        loc="left",
    )

    ax = axes[PANEL_OPTICAL_IRRADIANCE]
    if args.optical_distance_km is not None:
        dist_m = args.optical_distance_km * 1e3
        dist_label = f"{args.optical_distance_km:.0f} km"
    else:
        # Nadir, NOT the EFCM's ahead-of-source geometry: FEGS looks straight
        # down, and coupling this to --efcm-offset-km would dim the panel
        # ~30% as a side effect of the EFCM's own default.
        dist_m, dist_label = lip_r_m, lip_label
    irr_337 = E_PHOTON_337_J / (4.0 * math.pi * dist_m**2) * 1e6  # uW/m^2 per ph/s
    irr_777 = E_PHOTON_777_J / (4.0 * math.pi * dist_m**2) * 1e6
    ax.fill_between(t_opt_us, np.clip(optical["r337_lo"] * irr_337, 1e-6, None),
                    np.clip(optical["r337_hi"] * irr_337, 1e-6, None),
                    color="#1f77b4", alpha=0.35, label="337.1 nm")
    ax.fill_between(t_opt_us, np.clip(optical["r777_lo"] * irr_777, 1e-6, None),
                    np.clip(optical["r777_hi"] * irr_777, 1e-6, None),
                    color="#d62728", alpha=0.25, label="777.4 nm")
    if scattered is not None:
        ax.fill_between(t_opt_us, np.clip(scattered["irr337_lo"], 1e-6, None),
                        np.clip(scattered["irr337_hi"], 1e-6, None),
                        color="#0d366b", alpha=0.55, label="337.1 nm scattered")
        ax.plot(t_opt_us, scattered["irr337_lo"], lw=1.0, color="#0d366b")
        ax.plot(t_opt_us, scattered["irr777"], lw=1.0, color="#7c1a19",
                label="777.4 nm scattered")
    ax.set_ylim(bottom=0.0)
    ax.set_ylabel("uW/m$^2$")
    ax.legend(loc="lower right", fontsize=8, ncols=2)
    ax.set_title(
        f"optical irradiance at {dist_label}, isotropic source, "
        "no atmosphere/scattering"
        if scattered is None else
        f"optical irradiance at {dist_label}, SOURCE time (light travel removed): "
        "free space (light) vs cloudscat cloud transport (dark)",
        loc="left",
    )

    # Aircraft fields.  When the z-resolved dM/dz side-car exists, sum the
    # finite source bin by bin -- removing the (L_z/R)^2 point-dipole
    # geometry error that is of order unity at the aircraft standoff -- and
    # gate on charge conservation: the bins must reproduce the reduced-CSV
    # moment, or the figure refuses rather than drawing an unauthenticated
    # source model.  Pre-B3 captures have no side-car and fall back to the
    # point dipole with its error quoted.
    profile_path = args.capture_dir / "rrea_video" / "current_profile.csv"
    z0_m = capture_altitude_z0_m(args.capture_dir, None)
    if profile_path.is_file():
        profile = load_current_profile(profile_path)
        fs_kwargs = dict(
            t_s=t_s, dt=dt, z0_alt_msl_m=z0_m,
            observer_alt_msl_m=args.observer_altitude_km_msl * 1e3,
            smooth_window_s=args.smooth_us * 1e-6,
        )
        fs_efcm = finite_source_fields(
            profile, offset_m=args.efcm_offset_km * 1e3,
            retard_ref_m=efcm_r_m, **fs_kwargs)
        fs_lip = finite_source_fields(
            profile, offset_m=0.0, retard_ref_m=lip_r_m, **fs_kwargs)
        m_err = float(np.max(np.abs(fs_lip["m_check"] - series["m_moment"])))
        m_ref = float(np.max(np.abs(series["m_moment"])))
        # 1%, not tighter: the profile and the reduced CSV sit on different
        # cadences, so interpolation error is legitimate -- a broken bin sum
        # is not.
        if m_ref > 0.0 and m_err > 0.01 * m_ref:
            raise SystemExit(
                "current_profile.csv bins do not reproduce the reduced-CSV "
                f"moment (max error {m_err:.3g} vs peak {m_ref:.3g} A*m); "
                "refusing the finite-source model")
        # Each species' own plate field, through the SAME geometry: which
        # current dominates a channel is then a measurement rather than an
        # assertion, and it is band-resolved because a channel IS a band.
        efcm_species = {}
        for name in PROFILE_SPECIES:
            solo = dict(profile)
            for other in PROFILE_SPECIES:
                if other != name:
                    solo[other] = np.zeros_like(profile[other])
            efcm_species[name.split("_")[1]] = -finite_source_fields(
                solo, offset_m=args.efcm_offset_km * 1e3,
                retard_ref_m=efcm_r_m, **fs_kwargs)["e_h"]
        e_efcm = -fs_efcm["e_h"]  # plate normal along heading, source ahead
        e_lip, e_lip_static = fs_lip["e_z"], fs_lip["e_z_static"]
        lip_reference = lip_vertical_field(m_smooth, dt, lip_r_m, lip_zenith)
        model_note = "z-resolved line dipole"
        efcm_valid = fs_efcm["valid_interval_s"]
        lip_valid = fs_lip["valid_interval_s"]
        smooth_taps = fs_efcm["smooth_taps"]
        smooth_corner_hz = fs_efcm["smooth_corner_hz"]
        smooth_window_s = fs_efcm["smooth_window_s"]
    else:
        e_efcm = efcm_plate_field(m_smooth, dt, efcm_r_m, efcm_zenith)
        terms = dipole_field_terms(m_smooth, dt, lip_r_m, lip_zenith)
        e_lip = lip_vertical_field(m_smooth, dt, lip_r_m, lip_zenith)
        e_lip_static = (
            terms["e_r_static"] * math.cos(lip_zenith)
            - terms["e_theta_static"] * math.sin(lip_zenith)
        )
        lip_reference = None
        model_note = "point dipole"
        efcm_species = {}
        # No per-bin retardation, so every sample is answerable from the
        # record and there is nothing to mask.
        efcm_valid = lip_valid = None
        smooth_taps = boxcar_kernel_taps(dt, args.smooth_us * 1e-6, len(t_s))
        smooth_corner_hz = boxcar_corner_hz(dt, smooth_taps)
        smooth_window_s = smooth_taps * dt

    lip_last = last_authenticated_index(t_s, lip_valid)
    print(
        f"aircraft field model: {model_note}; EFCM theta = "
        f"{math.degrees(efcm_zenith):.1f} deg, plate factor sin*cos = "
        f"{math.sin(efcm_zenith) * math.cos(efcm_zenith):.2f} (max 0.5 at "
        f"45 deg); LIP nadir R = {lip_r_m / 1e3:.1f} km, quasi-static step = "
        f"{float(e_lip_static[lip_last]):.3g} V/m at t = "
        f"{t_s[lip_last] * 1e6:.1f} us"
        + ("" if efcm_valid is None else
           f"; retardation-authenticated window "
           f"{efcm_valid[0] * 1e6:.1f}-{efcm_valid[1] * 1e6:.1f} us (EFCM), "
           f"{lip_valid[0] * 1e6:.1f}-{lip_valid[1] * 1e6:.1f} us (LIP)")
    )

    # EFCM (ALOFT field-change meter): the ALONG-HEADING plate component at
    # the aircraft through each channel's RC response and digitizer-Nyquist
    # low-pass, then differentiated -- the instrument records the derivative
    # of the field impulse. The t = 0 baseline (p = 0, rc_highpass y[0] = 0)
    # deliberately drops the artificial seed-injection step (~1e-6 of peak M).
    on_axis = args.efcm_offset_km == 0.0
    record_floor_hz = 1.0 / (t_s[-1] - t_s[0])
    for i_ax, (chan, tau, f_ny) in enumerate(EFCM_CHANNELS):
        ax = axes[PANEL_EFCM_FIRST + i_ax]
        # Y is the field-change response the instrument physically produces:
        # a flat plate reads the field, and the RC leaks its baseline away.
        # dY/dt is a derived view of it, NOT the incident dE/dt -- recovering
        # that needs dE/dt = dY/dt + Y/tau, and neither is a hardware voltage
        # because gain G = 1 here (uncalibrated, field-equivalent units).
        y_chan = apply_lowpass(rc_highpass(e_efcm, tau, dt), f_ny, dt)
        dydt_chan = np.gradient(y_chan, dt)
        y_plot = mask_unauthenticated(y_chan, t_s, efcm_valid)
        dydt_plot = mask_unauthenticated(dydt_chan, t_s, efcm_valid)
        color = "#8c564b" if chan == "slow" else "#e377c2"
        ax.plot(t_us, y_plot, lw=0.9, color=color)
        ax.set_ylabel("Y$_\\parallel$ (V/m, G=1)")
        twin = ax.twinx()
        twin.plot(t_us, dydt_plot, lw=0.7, ls="--", color="0.45")
        twin.set_ylabel("dY$_\\parallel$/dt (V/m/s)", fontsize=8, color="0.45")
        twin.tick_params(labelsize=7, colors="0.45")
        f_hp = 1.0 / (2.0 * math.pi * tau)
        # Four different things get called "the top of the band"; name the one
        # that actually governs.  The spatial corner usually wins, and it is
        # the honest limit: above it the radially collapsed source model stops
        # supporting structure no matter how fast the digitizer runs.
        top_name, f_top = min(
            (
                ("digitizer Nyquist", f_ny),
                ("diagnostic cadence", 0.5 / dt),
                (f"{smooth_taps}-tap smoothing", smooth_corner_hz),
                (f"source size, {air_corner_from}", air_corner_hz),
            ),
            key=lambda limit: limit[1],
        )
        if efcm_species:
            # Inside the authenticated window only, and as an rms share: a
            # peak-time share answers a different question, because the peak
            # of a 150 us record is a low-frequency feature whichever channel
            # carries it.  Shares need not sum to 100% -- the components
            # partly cancel, which is itself worth seeing.
            inside = np.isfinite(y_plot)

            def share(signal: np.ndarray, total: np.ndarray) -> float:
                ref = float(np.sqrt(np.mean(total[inside] ** 2)))
                if ref <= 0.0:
                    return float("nan")
                return 100.0 * float(np.sqrt(np.mean(signal[inside] ** 2))) / ref

            parts = []
            for sp, e_sp in efcm_species.items():
                y_sp = apply_lowpass(rc_highpass(e_sp, tau, dt), f_ny, dt)
                parts.append(
                    f"{sp} {share(y_sp, y_chan):.0f}%/"
                    f"{share(np.gradient(y_sp, dt), dydt_chan):.0f}%")
            print(f"  EFCM {chan} channel, per-species rms share of "
                  f"Y/(dY/dt): " + ", ".join(parts))
        tau_label = (f"{tau * 1e6:.4g} us" if tau < 1e-3
                     else f"{tau * 1e3:.4g} ms")
        # Two lines, deliberately: one long line clipped mid-word at the
        # canvas edge, silently dropping the model attribution.
        ax.set_title(
            f"EFCM {chan} channel: field-change response Y, plate along "
            f"heading (dY/dt dashed; G = 1, uncalibrated)\n"
            f"nominal RC tau {tau_label} ({f_hp:.3g} Hz) | record floor "
            f"{record_floor_hz / 1e3:.1f} kHz | usable to "
            f"{f_top / 1e3:.0f} kHz ({top_name}) | peak "
            f"{np.nanmax(np.abs(y_plot)):.2g} V/m, "
            f"{np.nanmax(np.abs(dydt_plot)):.2g} V/m/s | "
            + ("plate component identically 0 at nadir (model null)"
               if on_axis else
               f"theta {math.degrees(efcm_zenith):.0f} deg, {model_note}"),
            fontsize=8, loc="left",
        )
    draw_lip_panel(
        axes[PANEL_LIP], t_us,
        mask_unauthenticated(e_lip, t_s, lip_valid),
        mask_unauthenticated(e_lip_static, t_s, lip_valid),
        note=f"; {model_note}", reference=lip_reference,
    )
    for i_band, (label, f_lo, f_hi, color) in enumerate(BANDS):
        e_band = np.fft.irfft(
            np.fft.rfft(e_raw) * butterworth_band_mask(freq, f_lo, f_hi), n=len(e_raw)
        )
        ax = axes[PANEL_RADIO_FIRST + i_band]
        ax.plot(t_us, e_band, lw=0.9, color=color)
        note = ""
        if (t_s[-1] - t_s[0]) < 2.0 / f_lo:
            note += "  [record < 2 periods of band floor]"
        # Compare the log-axis mid-band: a band whose bulk sits above the
        # source-size corner is dominated by content the point-source model
        # cannot support.  Use the corner of the current that actually carries
        # the moment -- the beam-derived one sits BELOW it (v14: 9.4 vs
        # 10.8 kHz at ground), so flagging against the beam over-warns.
        corner_hz, _c_smear, corner_from = preferred_corner(ground)
        if math.isfinite(corner_hz) and math.sqrt(f_lo * f_hi) > corner_hz:
            note += (f"  [mostly above the source-size corner "
                     f"{corner_hz/1e3:.0f} kHz ({corner_from}): point source "
                     "overestimates]")
        ax.set_title(
            f"{label} at ground, slant R = {ground_r_m/1e3:.1f} km, image x2 "
            f"(|E|_peak = {np.max(np.abs(e_band)):.2g} V/m){note}",
            loc="left",
        )
        ax.set_ylabel("E (V/m)")
    for ax in axes[:-1]:
        ax.grid(alpha=0.25)
    axes[-2].set_xlabel("source time (us)")

    ax = axes[PANEL_SPECTRA]
    valid = spec_f > 0
    ax.loglog(spec_f[valid], spec_a[valid], lw=0.9, color="#444444",
              label="|E(f)| (left)")
    ax.set_ylabel("|E(f)| (V/m/Hz)")
    twin = ax.twinx()
    twin.loglog(spec_f[valid], np.maximum(spec_phi[valid], 1e-30), lw=1.1,
                ls="--", color="#8c564b",
                label="$\\Phi$ = 2 c $\\epsilon_0$ |E(f)|$^2$ (right)")
    # Dwyer & Cummer Figs 4-5: their model curves span 1e-19..1e-15 J/Hz/m^2
    # at 500 km, which is what makes Phi the model discriminator. Phi ~ 1/R^2,
    # so scale their decades to this receiver range to make the band readable
    # against our curve.
    dc_scale = (500e3 / ground_r_m) ** 2
    twin.axhspan(1e-19 * dc_scale, 1e-15 * dc_scale, color="#8c564b", alpha=0.10)
    twin.set_ylabel("$\\Phi$(f) (J/Hz/m$^2$)", color="#8c564b")
    twin.tick_params(colors="#8c564b")
    for _label, f_lo, f_hi, color in BANDS:
        ax.axvspan(f_lo, f_hi, color=color, alpha=0.12)
    spec_corner_hz, _spec_smear, spec_corner_from = preferred_corner(ground)
    if math.isfinite(spec_corner_hz):
        ax.axvline(spec_corner_hz, color="#d62728", ls="--", lw=0.8)
        ax.text(
            spec_corner_hz * 1.15, 0.6,
            f"source-size smearing corner ({spec_corner_from})",
            transform=ax.get_xaxis_transform(), fontsize=8, color="#d62728",
        )
    ax.set_xlim(spec_f[valid][0], min(4e6, 0.5 / dt))
    ax.set_xlabel("frequency (Hz)")
    handles = ax.get_legend_handles_labels()
    twin_handles = twin.get_legend_handles_labels()
    ax.legend(handles[0] + twin_handles[0], handles[1] + twin_handles[1],
              loc="lower left", fontsize=8)
    ax.set_title(
        "spectra of the ground E_theta: amplitude (Hann) and radiated energy "
        "density; shaded band = the D&C Figs 4/5 model decades, scaled "
        f"1/R$^2$ to {ground_r_m/1e3:.0f} km",
        loc="left",
    )
    ax.grid(alpha=0.25, which="both")

    # constrained_layout does not know about fig.text or, once a rect is set,
    # about the suptitle: reserve both strips explicitly.
    fig.get_layout_engine().set(rect=(0.0, 0.022, 1.0, 0.982))
    # The field-model scope belongs on the figure for the same reason the
    # point-dipole and R/c corners already do: it bounds when M(t) itself is
    # trustworthy, not merely how it maps onto a receiver.  The ONE scope
    # object gated at startup backs this caption, the terminal report, and
    # the sidecar -- never recompute a second status here.
    qe_note = scope_caption_note(qe, qe_watermark)
    slab_note = (
        " Slab lightcurves are the POPULATION inside the slab, never a flux "
        "through it: the frame stream stores densities with no direction. A "
        "shaded leading run is a macroparticle OCCUPANCY floor, not an empty "
        "slab -- the outermost nonzero cell sits wherever a macroparticle "
        "reached, so a slab reads exactly zero until the population grows into "
        "it, and is shot-noise dominated just after. Each panel title carries "
        "its own slab altitude and row count. The photon slab sits at the "
        "domain TOP, so it is one-sided -- fewer rows than its +/- half-width "
        "implies -- and sits against the outflow boundary."
    )
    caption = (
        "M(t) from exact recorded currents (kinetic e- incl. sub-MeV, "
        f"positrons, fluid conduction: {ground['fluid_fraction']*100:.0f}% of "
        "the peak). EFCM is a flat plate pointed along heading (Kochkin et "
        "al. 2021, doi:10.1029/2020JD033467): it reads the along-heading "
        "horizontal component (+ = forward, source ahead), with an EXACT "
        "null for a vertical dipole at nadir -- the vertical-at-nadir "
        "prediction is the LIP panel, and its nominal RC constants carry "
        "Kochkin's caveat that the bandwidth is not understood beyond "
        f"fast/slow. Aircraft field model: {model_note}"
        + (", which removes the (L_z/R)^2 point-dipole geometry error; the "
           "radial collapse to the axis "
           f"((2*rms_r/R)^2 = "
           f"{(2.0 * series['source_geometry']['peak_rms_r_m'] / lip_r_m) ** 2:.2g}"
           ") remains"
           if model_note == "dM/dz finite source" else
           f": (L/R)^2 = {aircraft['dipole_error']:.2g} (span; (2*rms_z/R)^2 "
           f"= {aircraft['dipole_error_rms']:.2g}) at the aircraft vs "
           f"{ground['dipole_error']:.2g} at the ground receiver -- near 1 "
           "means an order-unity geometry error on the aircraft panels")
        + ". Source-size smearing "
        f"{air_smear_s*1e6:.1f} / {gnd_smear_s*1e6:.1f} us "
        f"(corner {air_corner_hz/1e3:.0f} / {gnd_corner_hz/1e3:.0f} kHz, from "
        f"the {air_corner_from} / {gnd_corner_from} current) -- and since the "
        "field model resolves z only, the radial extent inside that spread is "
        "unresolved, so this is where the model stops supporting structure "
        "rather than a bound in a known direction. Retardation is NOT applied: add R/c = "
        f"{efcm_r_m/C_LIGHT*1e6:.0f} us (aircraft) or "
        f"{ground_r_m/C_LIGHT*1e6:.0f} us (ground); the finite-source model "
        "applies the per-bin DIFFERENTIAL delay only. Amplitudes scale with "
        f"this run's seed normalization: implied N_re = {ground['n_re']:.2e} "
        f"= {ground['n_re_ratio']:.0f}x an average TGF. EFCM constants: ALOFT "
        "instrument page; method: Dwyer & Cummer, JGR 2013, "
        "doi:10.1002/jgra.50188."
        if series["source_geometry"] is not None else
        "M(t) from exact recorded currents; source geometry unavailable, so "
        "the point-dipole and smearing limits are not quantified here."
    )
    if args.layout == "print":
        # A half-width panel cannot hold the longest validity lines on one
        # line.  Re-wrap here, once, rather than at the eight title sites --
        # and per existing line, so the deliberate breaks survive.
        for ax in axes:
            title = ax.get_title(loc="left")
            if title:
                ax.set_title("\n".join(textwrap.fill(line, 140)
                                       for line in title.split("\n")),
                             loc="left")
    if caption_ax is not None:
        # wrap=True wraps to the FIGURE width, which in two columns runs the
        # text under the other column and squeezes the panels; wrap to the
        # cell explicitly instead.
        caption_ax.text(0.0, 1.0,
                        textwrap.fill(caption + qe_note + slab_note, 155),
                        transform=caption_ax.transAxes, fontsize=5.5,
                        va="top", ha="left", linespacing=1.35)
    else:
        fig.text(
            0.005, 0.001, caption + qe_note + slab_note,
            fontsize=6.5, va="bottom", wrap=True,
        )
    apply_scope_watermark(fig, qe_watermark)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=180)
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
