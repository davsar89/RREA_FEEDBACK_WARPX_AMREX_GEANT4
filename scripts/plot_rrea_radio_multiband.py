#!/usr/bin/env python3
"""Multi-band view of the RREA radio waveform from one capture directory.

Panels, in order: the electron source lightcurve (linear, then log) and the
photon lightcurve, both everything above 12 km MSL, the 337.1 / 777.4 nm optical source
rates and aircraft irradiance, the two ALOFT EFCM channels, the LIP
field-mill panel, the ground-receiver LF and VLF waveforms, and the
amplitude plus radiated-energy spectra. Time panels use source time; spectra
use frequency. Row indices come from the PANEL_* constants below.

The two population series come from scripts/extract_rrea_band_series.py;
the video strip reads the same CSVs. That script's BAND_SPECIES owns the bands.

Instrument assumptions and interpretation limits live in
docs/RREA_WARPX_AMREX_ARCHITECTURE_GUIDE.tex. The figure also labels population
versus flux and the finite-sampling interpretation of zero-valued bins.

Usage:
  python3 scripts/plot_rrea_radio_multiband.py CAPTURE_DIR --output out.png
"""

from __future__ import annotations

import argparse
import math
import textwrap
from pathlib import Path

import numpy as np

from extract_rrea_band_series import band_label, load_band_series
from compute_rrea_em_radio import OBSERVERS, load_observer_series
from compute_rrea_optical_emissions import (
    E_PHOTON_337_J,
    E_PHOTON_777_J,
    capture_altitude_z0_m,
    free_space_arrival_irradiance,
    observer_geometry,
    optical_series,
    scattered_irradiance,
)
from compute_rrea_radio_waveform import (
    C_LIGHT, PROFILE_SPECIES,
    radio_spectrum,
    boxcar,
    boxcar_corner_hz,
    boxcar_kernel_taps,
    butterworth_filter,
    current_moment_series,
    dipole_field_terms,
    finite_source_fields,
    load_current_profile,
    rc_highpass,
    record_truncation,
    source_context,
    receiver_window,
    spectral_energy_density,
    vertical_horizontal,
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
LIP_SAMPLE_HZ = 50.0      # LIP rotating-vane field mills, samples per second
HUYGENS_NOTE = "Huygens/Love surface integral"
# Derive every panel offset and the subplot count from this row order.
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


def shared_source_time_limits_us(*time_arrays: np.ndarray) -> tuple[float, float]:
    """Union of finite source-time records: every time-domain panel of the
    radio figure shares it."""
    finite = [
        np.asarray(values, dtype=float)[np.isfinite(values)]
        for values in time_arrays
        if values is not None
    ]
    finite = [values for values in finite if values.size]
    if not finite:
        raise ValueError("shared source-time limits require finite samples")
    lo = min(float(np.min(values)) for values in finite)
    hi = max(float(np.max(values)) for values in finite)
    if not hi > lo:
        raise ValueError("shared source-time limits require a positive span")
    return lo, hi


def mask_unsupported(
    y: np.ndarray, t_s: np.ndarray, interval: tuple[float, float] | None
) -> np.ndarray:
    """NaN outside the observer window every source bin can answer.

    Applied AFTER filtering, never before: rc_highpass is a recursion, so a
    leading NaN would poison the whole trace instead of blanking an edge.
    Outside this window the per-bin retardation would be reading source the
    capture never recorded.
    """
    if interval is None:
        return y
    lo, hi = interval
    out = np.array(y, dtype=float, copy=True)
    out[(t_s < lo) | (t_s > hi)] = np.nan
    return out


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
    return vertical_horizontal(terms["e_r"], terms["e_theta"], zenith_rad)[0]


def draw_scattered_overlay(
    ax,
    scattered: dict,
    window_us: tuple[float, float],
    geometric_delay_us: float,
) -> tuple[float, float]:
    """Draw the CloudScat curves on the shared source-time axis.

    CloudScat output is ABSOLUTE observer-arrival time on its own grid
    (pinned by test_optical_physics.py, and generally not the reduced
    timeline's length).  Only the constant geometric delay d/c is removed
    here, so the curves land on this figure's shared source-time axis while
    the in-cloud excess delay -- the physical scattering lag -- stays
    visible.  Returns the fraction of the recorded 337 nm fluence inside the shared
    window_us and the source time by which 90% of that fluence has arrived, so this
    panel alone can run past the shared axis instead of clipping the tail.
    """
    t_us = scattered["t_s"] * 1e6 - geometric_delay_us
    # The series is uW/m^2 (scattered_irradiance); this panel reads mW/m^2.
    ax.plot(t_us, scattered["irr337"] * 1e-3, lw=1.0, color="#0d366b",
            label="337.1 nm scattered")
    ax.plot(t_us, scattered["irr777"] * 1e-3, lw=1.0, color="#7c1a19",
            label="777.4 nm scattered")
    flux = np.clip(scattered["irr337"], 0.0, None)
    total = float(np.trapezoid(flux, t_us))
    if total <= 0.0:
        return 1.0, window_us[1]
    inside = (t_us >= window_us[0]) & (t_us <= window_us[1])
    fraction = float(np.trapezoid(np.where(inside, flux, 0.0), t_us)) / total
    cumulative = np.concatenate(
        [[0.0], np.cumsum(0.5 * (flux[1:] + flux[:-1]) * np.diff(t_us))])
    # 90%, not 99%: the diffusion tail is quasi-exponential, so the last
    # decade of fluence would squeeze the peak into a sliver.
    t90_us = float(t_us[np.searchsorted(cumulative, 0.90 * total)])
    if fraction < 0.9:
        print(f"WARN: only {fraction * 100.0:.0f}% of the recorded cloud-scattered "
              "337 nm fluence arrives inside the shared source-time window; "
              f"the irradiance panel runs to {t90_us:.0f} us (90% of recorded fluence)")
    return fraction, max(t90_us, window_us[1])


def run_label(capture_dir: Path) -> str:
    """Name the run a capture directory belongs to, in either layout.

    On the cluster the run name is one level up (``<run>/capture``); locally
    ``olivia.py pull-capture`` flattens that to ``<run>/``.
    """
    return (capture_dir.parent
            if capture_dir.name == "capture" else capture_dir).name


def draw_band_panel(
    ax, band: dict | None, *, noun: str, color: str, log: bool
) -> None:
    """One band source lightcurve.

    `band` is None for a capture that has not been reduced (frames stay on the
    cluster): the fixed layout keeps and labels the row.
    """
    if band is None:
        print(f"WARN: no {noun} band series; run "
              "scripts/extract_rrea_band_series.py on the capture host")
        ax.set_title(f"{noun} band lightcurve: not extracted for this capture",
                     loc="left")
        ax.text(0.5, 0.5, "run scripts/extract_rrea_band_series.py\n"
                          "on the capture to fill this panel",
                transform=ax.transAxes, ha="center", va="center",
                fontsize=9, color="0.45")
        ax.set_yticks([])
        return
    t_band_us = band["time_s"] * 1e6
    n_band = band["n_ge1MeV_real"]
    # A peak-relative floor preserves a log panel's useful dynamic range.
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
    # not an empty band: the grid holds the density of the SAMPLED population,
    # so the outermost nonzero cell sits wherever a macroparticle happened to
    # reach, and a band stays empty while it is in the far tail.  Reading the
    # turn-on as a physical arrival would be wrong -- 1 MeV photons cross the
    # 10 km domain ballistically in 33 us -- so shade it and say so.
    note = ""
    filled = np.flatnonzero(n_band > 0.0)
    if filled.size and filled[0] > 0:
        ax.axvspan(t_band_us[0], t_band_us[filled[0]], color="0.6", alpha=0.18)
        note = f"; shaded {int(filled[0])}/{n_band.size} frames empty"
    if log:
        ax.set_yscale("log")
    title, y_label = band_label(band, "photon" if noun == "photons" else "electron")
    ax.set_title(
        title
        + (", log" if log else "")
        + f"; peak {n_band[i_pk]:.2e} at t = {t_band_us[i_pk]:.1f} us"
        f"{note})",
        loc="left",
    )
    ax.set_ylabel(y_label)


def ground_theta_field(series: dict, zenith_rad: float) -> np.ndarray:
    """E_theta at the observer from the reduced Cartesian field.

    theta_hat = (cos, 0, -sin) with theta from +z and the observer on +x, the
    same angle convention dipole_field_terms uses, so the exact and
    compact-source ground curves are the SAME component of the same field.
    """
    return (series["ex_v_per_m"] * math.cos(zenith_rad)
            - series["ez_v_per_m"] * math.sin(zenith_rad))


def draw_lip_panel(
    ax,
    t_us: np.ndarray,
    e_z: np.ndarray,
    e_z_static: np.ndarray,
    note: str,
    reference: np.ndarray,
    static_label: str = "static term",
) -> None:
    """The LIP field-mill panel: vertical field at nadir, raw and static.

    A rotating-vane mill reads the ABSOLUTE field including DC, so nothing
    here passes through rc_highpass (whose y[0] = 0 deliberately kills
    steps) or any low-pass.  A 50 S/s mill reads the SETTLED level; the
    dotted line is the record-end level and the title its change over the
    last tenth of the record, since conduction can outlast the burst.  The
    raw curve is the summed incident field the mill cannot resolve.  Sign is
    the physics convention (+z up): a negative moment steps the field down.
    `reference` is the point-dipole E_z overlaid so the finite-source
    geometry correction is visible.
    """
    ax.plot(t_us, e_z, lw=1.0, color="#17becf", label="E$_z$ (raw)")
    ax.plot(t_us, e_z_static, lw=0.8, ls="--", color="#1f77b4",
            label=static_label)
    ax.plot(t_us, np.where(np.isfinite(e_z), reference, np.nan), lw=0.8, ls="--", color="0.55",
            label="point dipole")
    # Read the level at the last finite supported sample; the masked tail is NaN.
    finite = np.flatnonzero(np.isfinite(e_z))
    if not finite.size:
        ax.set_title("Nadir, no jointly supported samples", loc="left")
        return
    end, tail = finite[-1], finite[-1 - finite.size // 10]
    level = float(e_z[end])
    ax.hlines(level, t_us[finite[0]], t_us[end], ls=":", lw=1.0, color="#d62728")
    ax.set_ylabel("E$_z$ (V/m)")
    ax.legend(loc="upper left", fontsize=8, ncols=3)
    title = (
        f"LIP at nadir, vertical E$_z$, window-limited peak "
        f"{np.nanmax(np.abs(e_z)):.2g} V/m; record-end level {level:.2g} V/m, "
        f"{level - float(e_z[tail]):+.2g} V/m over the last "
        f"{t_us[end] - t_us[tail]:.0f} us ({LIP_SAMPLE_HZ:.0f} S/s, settling uncertain){note}")
    print(title)
    ax.set_title(title, loc="left")


def draw_ground_spectrum(ax, spec_f, spec_a, spec_phi, has_b, ground_r_m, f_ground,
                         ground_note, warnings):
    """Preserve the sign of the radial cross spectrum on a logarithmic scale."""
    valid = (spec_f > 0) & (spec_f <= min(4e6, f_ground or spec_f[-1]))
    if f_ground is None:
        warnings.add("grid limit unknown")
    if valid.sum() < 2 or not spec_a[valid].any():
        reason = "Too few resolved frequencies" if valid.sum() < 2 else "No AC signal in the window"
        ax.set_title("Window-limited ground spectrum", loc="left")
        ax.text(.5, .5, reason, ha="center", va="center", transform=ax.transAxes)
        ax.set_axis_off()
        return
    ax.loglog(spec_f[valid], spec_a[valid], lw=0.9, color="#444444",
              label="|E(f)| (left)")
    ax.set_ylabel("|E(f)| (V/m/Hz)")
    twin = ax.twinx()
    kind = "radial AC fluence (E × B)" if has_b else "plane-wave AC estimate (E only)"
    twin.loglog(spec_f[valid], np.ma.masked_less_equal(spec_phi[valid], 0), lw=1.1,
                ls="--", color="#8c564b", label="positive Φ (right)")
    negative = valid & (spec_phi < 0)
    if negative.any():
        twin.loglog(spec_f[negative], -spec_phi[negative], "x", ms=3,
                    color="#80247a", label="negative Φ (magnitude)")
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
    ax.set_xlim(spec_f[valid][0], spec_f[valid][-1])
    ax.set_xlabel("frequency (Hz)")
    handles = ax.get_legend_handles_labels()
    twin_handles = twin.get_legend_handles_labels()
    ax.legend(handles[0] + twin_handles[0], handles[1] + twin_handles[1],
              loc="lower left", fontsize=8)
    ax.set_title(
        f"Window-limited ground E_theta and {kind}, {ground_note}. "
        "Shading shows D&C model range scaled by inverse distance squared."
        + ("\n" + ", ".join(sorted(warnings)) if warnings else ""), loc="left")
    ax.grid(alpha=0.25, which="both")

def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture_dir", type=Path)
    parser.add_argument("--output", type=Path, required=True, help="output PNG")
    parser.add_argument("--smooth-us", type=float, default=0.5)
    parser.add_argument("--min-frame-macros", type=int, default=10)
    parser.add_argument("--title", default=None)
    parser.add_argument(
        "--no-cloud-scattering", dest="cloud_scattering", action="store_false",
        help="skip the cloudscat transport and show only the free-space curves")
    parser.add_argument(
        "--cloud-top-km", type=float, default=16.0,
        help="cloud top MSL for the transport (default 16; cloudscat ships "
             "12, which can leave a high-altitude source outside the cloud)")
    parser.add_argument(
        "--cloud-photons", type=int, default=200_000,
        help="Monte Carlo photons per band (default 2e5; results are cached per case)")
    args = parser.parse_args()
    # The standard observers the reduction ran at; the EFCM plate faces along
    # heading with the source ahead (Kochkin et al. 2021).
    ground_offset_m = OBSERVERS["ground"][1]
    aircraft_alt_m, efcm_offset_m = OBSERVERS["aircraft"]
    nadir_alt_m = OBSERVERS["nadir"][0]

    series = current_moment_series(args.capture_dir, args.min_frame_macros)
    t_s, dt = series["t_s"], series["dt_s"]
    m_smooth = boxcar(series["m_moment"], dt, args.smooth_us * 1e-6)
    t_us = t_s * 1e6
    optical = optical_series(args.capture_dir)
    scattered = (
        scattered_irradiance(
            optical,
            observer_alt_m=nadir_alt_m,
            n_photons=args.cloud_photons,
            cloud_top_m=args.cloud_top_km * 1e3)
        if args.cloud_scattering else None)

    # One emission-weighted source altitude sets all three geometries: the
    # EFCM (aircraft, source ahead along heading), the LIP + optical panels
    # (aircraft at nadir -- LIP reads the vertical field there and FEGS is
    # nadir-viewing), and the ground receiver's slant path.
    src_alt_m, efcm_r_m, efcm_zenith, efcm_label = observer_geometry(
        optical["alt_m"], optical["r337"], aircraft_alt_m, efcm_offset_m)
    _, lip_r_m, lip_zenith, lip_label = observer_geometry(
        optical["alt_m"], optical["r337"], *OBSERVERS["nadir"])
    _, ground_r_m, ground_zenith, _ = observer_geometry(
        optical["alt_m"], optical["r337"], *OBSERVERS["ground"])
    efcm_label = f"ER-2 {efcm_label}"
    lip_label = f"ER-2 {lip_label}"
    # Waveforms and spectra come from the Huygens/Love surface integral: the
    # exact retarded field of the finite source, with no compact-source
    # assumption. The point dipole stays as the dashed reference on bands
    # below the radial corner, and carries the ground panels outright for a
    # capture whose host-side reduction has not been run; titles name which.
    observers = {tag: load_observer_series(args.capture_dir, tag, reference_m)
                 for tag, reference_m in (("ground", ground_r_m),
                                          ("aircraft", efcm_r_m), ("nadir", lip_r_m))}
    e_dipole = dipole_field_terms(
        m_smooth, dt, ground_r_m, ground_zenith, 1.0
    )["e_theta"]
    ground_obs = observers["ground"]
    if ground_obs is None:
        t_ground_us, dt_ground, e_raw = t_us, dt, e_dipole
        ground_note = "point dipole"
    else:
        t_ground_us = ground_obs["t_source_s"] * 1e6
        dt_ground = ground_obs["dt_s"]
        e_raw = ground_theta_field(ground_obs, ground_zenith)
        ground_note = "Huygens/Love surface integral"
    by = ground_obs.get("by_T") if ground_obs is not None else None
    spec_f, spec_a, spec_phi = radio_spectrum(e_raw, dt_ground, by)
    truncation = max(record_truncation(e_raw), record_truncation(by) if by is not None else 0)
    f_ground = (ground_obs["resolved_hz"] if ground_obs is not None else
                min(0.5 / dt, boxcar_corner_hz(dt, boxcar_kernel_taps(
                    dt, args.smooth_us * 1e-6, len(t_s)))))
    ground = source_context(series, ground_r_m, ground_zenith)
    print(ground["summary"])

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # Panel titles carry the validity block, so they are long: at 9 pt they
    # overrun a half-width panel and collide with the next column.  One knob,
    # not eight literals -- the titles inherit it.
    plt.rcParams["axes.titlesize"] = 5.4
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
    fig.suptitle(
        (args.title or run_label(args.capture_dir))
        + f"\nEFCM source {efcm_offset_m / 1e3:.0f} km ahead; LIP + optical "
        f"at the {lip_label}; LF/VLF at ground, "
        f"{ground_offset_m / 1e3:.0f} km horizontal; source time throughout",
        fontsize=11,
    )

    electron_band = load_band_series(args.capture_dir, "electron")
    photon_band = load_band_series(args.capture_dir, "photon")
    t_opt_us = optical["t_s"] * 1e6
    shared_time_xlim_us = shared_source_time_limits_us(
        t_us, t_opt_us, *(obs["t_source_s"] * 1e6 for obs in observers.values() if obs),
        None if electron_band is None else electron_band["time_s"] * 1e6,
        None if photon_band is None else photon_band["time_s"] * 1e6,
    )
    draw_band_panel(axes[PANEL_LIGHTCURVE], electron_band,
                    noun="electrons", color="#ff7f0e", log=False)
    draw_band_panel(axes[PANEL_LIGHTCURVE_LOG], electron_band,
                    noun="electrons", color="#ff7f0e", log=True)
    draw_band_panel(axes[PANEL_PHOTON_BAND], photon_band,
                    noun="photons", color="#2ca02c", log=True)

    ax = axes[PANEL_OPTICAL_RATES]
    ax.plot(t_opt_us, optical["r337"], lw=1.0, color="#1f77b4",
            label="337.1 nm N$_2$ 2P(0,0), deposition")
    if np.any(np.isfinite(optical["swarm"]["upper_ph_s"])):
        ax.plot(t_opt_us, optical["swarm"]["upper_ph_s"], "--", color="0.4", lw=.7,
                label="omitted swarm: model envelope")
    ax.fill_between(t_opt_us, np.clip(optical["r777_lo"], 1.0, None),
                    np.clip(optical["r777_hi"], 1.0, None),
                    color="#d62728", alpha=0.25)
    ax.plot(t_opt_us, optical["r777_mid"], lw=1.0, color="#d62728",
            label="777.4 nm OI (x/3)")
    ax.set_yscale("log")
    lo_floor = max(np.max(optical["r337"]) / 1e8, 1.0)
    ax.set_ylim(lo_floor, 2*np.nanmax([optical["r337"], optical["r777_hi"],
                                     optical["swarm"]["upper_ph_s"]]))
    ax.set_ylabel("ph/s")
    ax.legend(loc="lower right", fontsize=8, ncols=2)
    i_opt = int(np.argmax(optical["r337"]))
    ax.set_title(
        f"optical source rates (ASIM/MMIA bands; peak 337 = "
        f"{optical['r337'][i_opt]:.2g} ph/s at {t_opt_us[i_opt]:.1f} us, "
        f"337/777 ~ {optical['r337'][i_opt]/max(optical['r777_mid'][i_opt],1.0):.0f}; "
        f"deposition; {optical['swarm']['note']})",
        loc="left",
    )

    ax = axes[PANEL_OPTICAL_IRRADIANCE]
    # Nadir, NOT the EFCM's ahead-of-source geometry: FEGS looks straight
    # down. Each sample keeps its own centroid distance; the arrival axis
    # loses the same lip_r_m/c as the scattered overlay.
    dist_label = lip_label
    nadir_d_m = nadir_alt_m - optical["alt_m"]
    (t_arr_s, irr_337), (_, irr_777_lo), (_, irr_777_hi) = (
        free_space_arrival_irradiance(optical["t_s"], optical[key], nadir_d_m, energy)
        for key, energy in (("r337", E_PHOTON_337_J), ("r777_lo", E_PHOTON_777_J),
                            ("r777_hi", E_PHOTON_777_J)))
    t_arr_us = (t_arr_s - lip_r_m / C_LIGHT) * 1e6
    ax.plot(t_arr_us, irr_337 * 1e-3, color="#1f77b4", label="337.1 nm")  # uW -> mW
    ax.fill_between(t_arr_us, np.clip(irr_777_lo * 1e-3, 1e-9, None),
                    np.clip(irr_777_hi * 1e-3, 1e-9, None),
                    color="#d62728", alpha=0.25, label="777.4 nm")
    if scattered is not None:
        # The transport observer is the same nadir aircraft geometry, so the
        # constant delay removed is lip_r_m/c.
        captured_fraction, irradiance_end_us = draw_scattered_overlay(
            ax, scattered, shared_time_xlim_us,
            lip_r_m / C_LIGHT * 1e6)
    ax.set_ylim(bottom=0.0)
    ax.set_ylabel("mW/m$^2$")
    ax.legend(loc="upper right", fontsize=7, ncols=2)  # over the low tail only
    ax.set_title(
        f"optical irradiance at {dist_label}, isotropic source, "
        "no atmosphere/scattering"
        if scattered is None else
        f"optical irradiance at {dist_label}: free space (light) vs cloudscat "
        f"transport (dark); arrival minus d/c = "
        f"{lip_r_m / C_LIGHT * 1e6:.0f} us, scattering lag kept; "
        f"{captured_fraction * 100.0:.0f}% of recorded scattered fluence within "
        f"{shared_time_xlim_us[1]:.0f} us; axis runs to {irradiance_end_us:.0f} us "
        "(90% of recorded fluence) -- this panel's time axis is longer than the others",
        loc="left",
    )

    # Aircraft fields: sum the finite source in the z-resolved dM/dz side-car
    # (always written by the engine) bin by bin -- removing the (L_z/R)^2
    # point-dipole geometry error that is of order unity at the aircraft
    # standoff -- and bound its source approximation against the reduced-CSV
    # Maxwell moment. This is not a charge-conservation identity: kinetic bins
    # sample survivor velocities, whereas Maxwell uses step-averaged net chords.
    z0_m = capture_altitude_z0_m(args.capture_dir, None)
    profile = load_current_profile(args.capture_dir / "rrea_video" / "current_profile.csv")
    fs_kwargs = dict(
        t_s=t_s, dt=dt, z0_alt_msl_m=z0_m,
        observer_alt_msl_m=aircraft_alt_m,
        smooth_window_s=args.smooth_us * 1e-6,
    )
    fs_efcm = finite_source_fields(
        profile, offset_m=efcm_offset_m,
        retard_ref_m=efcm_r_m, **fs_kwargs)
    fs_lip = finite_source_fields(
        profile, offset_m=0.0, retard_ref_m=lip_r_m, **fs_kwargs)
    m_err = float(np.max(np.abs(fs_lip["m_check"] - series["m_moment"])))
    m_ref = float(np.max(np.abs(series["m_moment"])))
    # 1%, not tighter: the fluid bins are the same face current as M(t),
    # but the kinetic bins sample particle velocities at the diagnostic
    # instant while M(t) averages the net chord over the step, and the
    # grids are interpolated -- a broken bin sum is not legitimate.
    if m_ref > 0.0 and m_err > 0.01 * m_ref:
        raise SystemExit(
            "current_profile.csv approximation differs from the Maxwell "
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
            solo, offset_m=efcm_offset_m,
            retard_ref_m=efcm_r_m, **fs_kwargs)["e_h"]
    e_efcm = -fs_efcm["e_h"]  # plate normal along heading, source ahead
    e_lip, e_lip_static = fs_lip["e_z"], fs_lip["e_z_static"]
    lip_reference = lip_vertical_field(m_smooth, dt, lip_r_m, lip_zenith)
    model_note = "z-resolved line dipole"
    efcm_valid = fs_efcm["valid_interval_s"]
    lip_valid = fs_lip["valid_interval_s"]
    smooth_taps = fs_efcm["smooth_taps"]
    smooth_corner_hz = fs_efcm["smooth_corner_hz"]

    # The line-dipole model keeps ONE job here: the per-species decomposition.
    # The Huygens surface carries only the TOTAL field, so which current drives
    # a channel is a question only a modelled source can answer.
    e_efcm_dipole, dipole_valid, dt_dipole = e_efcm, efcm_valid, dt
    efcm_t_s, dt_efcm, lip_t_s = t_s, dt, t_s
    efcm_note = lip_note = model_note
    lip_static_label, lip_relaxation = "static term", None
    aircraft_obs = observers["aircraft"]
    if aircraft_obs is not None:
        efcm_t_s, dt_efcm = aircraft_obs["t_source_s"], aircraft_obs["dt_s"]
        # Plate normal along heading, source ahead: the CSV column is the
        # horizontal field at plate azimuth 0, and the panel sign convention is
        # the negative of it, as the line-dipole path also takes.
        e_efcm = -aircraft_obs["ex_v_per_m"]
        # Already truncated to the window every surface element can answer.
        efcm_valid = None
        efcm_note = HUYGENS_NOTE
    if observers["nadir"] is not None:
        nadir_obs = observers["nadir"]
        lip_t_s = nadir_obs["t_source_s"]
        e_lip = nadir_obs["ez_on_axis_total_v_per_m"]
        e_lip_static = nadir_obs["ez_undifferentiated_kernel_v_per_m"]
        lip_valid = None
        lip_note = HUYGENS_NOTE
        lip_static_label = "1/R$^2$ kernel"
        lip_relaxation = nadir_obs["ez_retarded_derivative_kernel_v_per_m"]
        lip_reference = np.interp(lip_t_s, t_s, lip_reference, left=np.nan, right=np.nan)

    def shade(ax, times, support):
        lo, hi = times[0], times[-1]
        if support is not None:
            lo, hi = max(lo, support[0]), min(hi, support[1])
        for a, b in ((shared_time_xlim_us[0], lo * 1e6), (hi * 1e6, shared_time_xlim_us[1])):
            if b > a:
                ax.axvspan(a, b, color="0.85", zorder=-1)

    record_floor_hz = 1.0 / (efcm_t_s[-1] - efcm_t_s[0])
    for i_ax, (chan, tau, f_ny) in enumerate(EFCM_CHANNELS):
        ax = axes[PANEL_EFCM_FIRST + i_ax]
        # Y is the field-change response the instrument physically produces:
        # a flat plate reads the field, and the RC leaks its baseline away.
        # dY/dt is a derived view of it, NOT the incident dE/dt -- recovering
        # that needs dE/dt = dY/dt + Y/tau, and neither is a hardware voltage
        # because gain G = 1 here (uncalibrated, field-equivalent units).
        # A Butterworth corner still transmits a high-frequency tail.
        limits = [("digitizer Nyquist", f_ny),
                  ("diagnostic cadence", 0.5 / dt_efcm)]
        if aircraft_obs is None:
            # The boxcar lives on M(t); the surface integral never saw it.
            limits.append((f"{smooth_taps}-tap smoothing", smooth_corner_hz))
        elif aircraft_obs["resolved_hz"] is not None:
            limits.append(("grid / sampling", aircraft_obs["resolved_hz"]))
        top_name, f_top = min(limits, key=lambda limit: limit[1])
        y_chan = butterworth_filter(
            rc_highpass(e_efcm, tau, dt_efcm), dt_efcm, 0.0, f_top)
        dydt_chan = np.gradient(y_chan, dt_efcm)
        y_plot = mask_unsupported(y_chan, efcm_t_s, efcm_valid)
        dydt_plot = mask_unsupported(dydt_chan, efcm_t_s, efcm_valid)
        color = "#8c564b" if chan == "slow" else "#e377c2"
        shade(ax, efcm_t_s, efcm_valid)
        if not np.isfinite(y_plot).any():
            ax.set_title(f"EFCM {chan}, no jointly supported samples", loc="left")
            continue
        leakage = ""
        if aircraft_obs is not None:
            cap = aircraft_obs["resolved_hz"]
            leakage = "grid limit unknown"
            if cap is not None:
                f, power = spectral_energy_density(dydt_chan, dt_efcm)
                share_above = power[f > cap].sum() / power.sum() if power.sum() else 0.
                leakage = f"{share_above:.2%} of AC dY/dt power above {cap/1e3:.0f} kHz"
            leakage += " | "
        ax.plot(efcm_t_s * 1e6, y_plot, lw=0.9, color=color)
        ax.set_ylabel("Y$_\\parallel$ (V/m, G=1)")
        twin = ax.twinx()
        twin.plot(efcm_t_s * 1e6, dydt_plot, lw=0.7, ls="--", color="0.45")
        twin.set_ylabel("dY$_\\parallel$/dt (V/m/s)", fontsize=8, color="0.45")
        twin.tick_params(labelsize=7, colors="0.45")
        f_hp = 1.0 / (2.0 * math.pi * tau)
        # Inside the supported observer window only, and as an rms share: a
        # peak-time share answers a different question, because the peak
        # of a 150 us record is a low-frequency feature whichever channel
        # carries it.  Shares need not sum to 100% -- the components
        # partly cancel, which is itself worth seeing.
        y_ref = butterworth_filter(
            rc_highpass(e_efcm_dipole, tau, dt_dipole), dt_dipole, 0.0, f_top)
        inside = np.isfinite(mask_unsupported(y_ref, t_s, dipole_valid))

        def share(signal, total, inside=inside):
            ref = np.linalg.norm(total[inside])
            return f"{np.linalg.norm(signal[inside])/ref:.0%}" if ref else "unavailable"

        parts = []
        for sp, e_sp in efcm_species.items():
            y_sp = butterworth_filter(
                rc_highpass(e_sp, tau, dt_dipole), dt_dipole, 0.0, f_top)
            parts.append(
                f"{sp} {share(y_sp, y_ref)}/"
                f"{share(np.gradient(y_sp, dt_dipole), np.gradient(y_ref, dt_dipole))}")
        print(f"  EFCM {chan} channel, per-species rms share of "
              f"Y/(dY/dt), line-dipole model: " + ", ".join(parts))
        tau_label = (f"{tau * 1e6:.4g} us" if tau < 1e-3
                     else f"{tau * 1e3:.4g} ms")
        ax.set_title(
            f"EFCM {chan} channel: field-change response Y, plate along "
            f"heading (dY/dt dashed; G = 1, uncalibrated)\n"
            f"nominal RC tau {tau_label} ({f_hp:.3g} Hz) | record floor "
            f"{record_floor_hz / 1e3:.1f} kHz | low-pass corner "
            f"{f_top / 1e3:.0f} kHz ({top_name}) | {leakage}window-limited peak "
            f"{np.nanmax(np.abs(y_plot)):.2g} V/m, "
            f"{np.nanmax(np.abs(dydt_plot)):.2g} V/m/s | "
            + f"theta {math.degrees(efcm_zenith):.0f} deg, {efcm_note}",
            fontsize=8, loc="left",
        )
    shade(axes[PANEL_LIP], lip_t_s, lip_valid)
    draw_lip_panel(
        axes[PANEL_LIP], lip_t_s * 1e6,
        mask_unsupported(e_lip, lip_t_s, lip_valid),
        mask_unsupported(e_lip_static, lip_t_s, lip_valid),
        note=f", {lip_note}" + ("" if lip_relaxation is None else
             f", derivative contribution {lip_relaxation[-1]:+.2g} V/m at end"),
        reference=lip_reference,
        static_label=lip_static_label,
    )
    corner_hz = ground.get("radial_corner_hz", math.inf)
    warnings = set()
    ground_s = t_ground_us * 1e-6
    for i_band, (label, f_lo, f_hi, color) in enumerate(BANDS):
        ax = axes[PANEL_RADIO_FIRST + i_band]
        shade(ax, ground_s, None)
        notes, extra = receiver_window(t_s, series["m_moment"], ground_s, f_lo, truncation)
        warnings.update(notes)
        if f_ground is None:
            notes.append("grid limit unknown")
        elif f_hi > f_ground:
            notes.append(f"band exceeds {f_ground/1e3:.0f} kHz limit")
        if extra > 0:
            notes.append(f"estimated extra capture {extra*1e6:.0f} us")
        e_band = butterworth_filter(e_raw, dt_ground, f_lo, f_hi)
        peak = np.max(np.abs(e_band))
        ax.plot(t_ground_us, e_band, lw=0.9, color=color)
        if ground_obs is not None and f_lo < corner_hz:
            e_ref = butterworth_filter(e_dipole, dt, f_lo, f_hi)
            overlap = (t_s >= ground_s[0]) & (t_s <= ground_s[-1])
            if overlap.any():
                ax.plot(t_us[overlap], e_ref[overlap], lw=0.7, ls="--", color="0.45",
                        label=f"dipole, shared window peak {np.max(np.abs(e_ref[overlap])):.2g} V/m")
                ax.legend(loc="upper right", fontsize=7)
        if t_ground_us[-1] < 0:
            notes.append("only pre-trigger samples")
        title = (f"{label} free space at ground, R = {ground_r_m/1e3:.1f} km, {ground_note}, "
                 f"window-limited peak {peak:.4g} V/m through {t_ground_us[-1]:.1f} us")
        if notes:
            title += "\n" + ", ".join(notes)
        print(title)
        ax.set_title(title, loc="left")
        ax.set_ylabel("E (V/m)")
    for ax in axes[:-1]:
        ax.set_xlim(*shared_time_xlim_us)
        ax.grid(alpha=0.25)
    if scattered is not None:  # the scattering lag outlives the source
        axes[PANEL_OPTICAL_IRRADIANCE].set_xlim(right=irradiance_end_us)
    axes[-2].set_xlabel("source time (us)")

    draw_ground_spectrum(axes[PANEL_SPECTRA], spec_f, spec_a, spec_phi, by is not None,
                         ground_r_m, f_ground, ground_note, warnings)

    # constrained_layout does not know about fig.text or, once a rect is set,
    # about the suptitle: reserve both strips explicitly.
    fig.get_layout_engine().set(rect=(0.0, 0.022, 1.0, 0.982))
    band_note = (
        " Lightcurves show instantaneous populations above 12 km MSL over the full radius. "
        "The frames lack direction for a flux measurement. Shading before the first "
        "populated frame marks a sampling limit. A zero count can miss rare particles."
    )
    caption = (
        f"Maxwell current moment, fluid share at peak {ground['fluid_fraction']:.1%}. "
        f"{ground['normalization']}. Dwyer & Cummer (2013), eq. 36. "
        "Grey regions on receiver traces fall outside the supported time window. "
        "Extra duration estimates use recorded current activity and receiver decay. "
        "Future pulses remain unknown. Time is arrival minus geometric delay "
        f"({efcm_r_m/C_LIGHT*1e6:.1f} us aircraft, {ground_r_m/C_LIGHT*1e6:.1f} us ground). "
        "The EFCM plate faces along heading, positive forward (Kochkin et al. 2021). "
        "Responses use nominal settings. Nadir measures longitudinal field change. "
        "Free-space reconstruction covers enclosed sources and omits ground and ionosphere. "
        "The dipole reference collapses the radial extent."
    )
    # A half-width panel cannot hold the longest validity lines on one
    # line.  Re-wrap here, once, rather than at the eight title sites --
    # and per existing line, so the deliberate breaks survive.
    for ax in axes:
        title = ax.get_title(loc="left")
        if title:
            ax.set_title("\n".join(textwrap.fill(line, 140)
                                   for line in title.split("\n")),
                         loc="left")
    # wrap=True wraps to the FIGURE width, which in two columns runs the
    # text under the other column and squeezes the panels; wrap to the
    # cell explicitly instead.
    caption_ax.text(0.0, 1.0,
                    textwrap.fill(caption + band_note, 155),
                    transform=caption_ax.transAxes, fontsize=5.5,
                    va="top", ha="left", linespacing=1.35)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=180)
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
