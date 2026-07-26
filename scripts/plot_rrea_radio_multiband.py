#!/usr/bin/env python3
"""Multi-band view of the RREA radio waveform from one capture directory.

Panels: the N(>=1 MeV) source lightcurve, the 337.1 / 777.4 nm optical
source rates and ER-2 irradiance (standing rule), the two ALOFT EFCM
channels at the aircraft, the ground-receiver VLF (3-30 kHz, WWLLN-like)
and LF (30-300 kHz, the Dwyer & Cummer analysis band) waveforms, and the
amplitude plus radiated-energy spectra -- all on one source-time axis.

The EFCM model, the E_z projection, the per-run validity limits printed on
the figure (point-dipole error, smearing corner, seed normalization), and
the ALOFT instrument constants below are specified once in
docs/RREA_WARPX_AMREX_ARCHITECTURE_GUIDE.tex, section "Radio-emission
waveforms"; they are not restated here.

Usage:
  python3 scripts/plot_rrea_radio_multiband.py CAPTURE_DIR --output out.png
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np

from compute_rrea_optical_emissions import (
    E_PHOTON_337_J,
    E_PHOTON_777_J,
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
    butterworth_band_mask,
    current_moment_series,
    dipole_field_terms,
    source_context,
    spectral_energy_density,
)

BANDS = [
    ("LF 30-300 kHz", 3e4, 3e5, "#2ca02c"),
    ("VLF 3-30 kHz", 3e3, 3e4, "#1f77b4"),
]
EFCM_TAU_SLOW_S = 0.150   # ALOFT EFCM slow channel decay constant
EFCM_TAU_FAST_S = 100e-6  # ALOFT EFCM fast channel decay constant
EFCM_FNY_SLOW_HZ = 0.5e6  # slow channel digitizer Nyquist (1 MHz sampling)
EFCM_FNY_FAST_HZ = 5.0e6  # fast channel digitizer Nyquist (10 MHz sampling)
BOXCAR_CORNER = 0.443     # -3 dB corner of a moving average, in 1/window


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


def efcm_vertical_field(
    m_moment: np.ndarray,
    dt: float,
    distance_m: float,
    zenith_rad: float,
) -> np.ndarray:
    """Vertical field E_z at the aircraft, all three retarded dipole terms."""
    terms = dipole_field_terms(m_moment, dt, distance_m, zenith_rad)
    e_r = terms["e_r_static"] + terms["e_r_induction"]
    e_theta = (
        terms["e_theta_static"]
        + terms["e_theta_induction"]
        + terms["e_theta_radiation"]
    )
    return e_r * math.cos(zenith_rad) - e_theta * math.sin(zenith_rad)


def main() -> None:
    parser = figure_argument_parser(__doc__, smooth_us_default=0.5)
    parser.add_argument("--title", default=None)
    parser.add_argument("--distance-km", type=float, default=100.0,
                        help="HORIZONTAL distance along the ground to the "
                             "LF/VLF receiver (slant range and zenith angle "
                             "are derived from the source altitude)")
    parser.add_argument("--observer-altitude-km-msl", type=float, default=20.0,
                        help="observer MSL altitude for the EFCM and optical "
                             "panels (default 20 km: the ER-2 aircraft)")
    parser.add_argument("--efcm-offset-km", type=float, default=0.0,
                        help="HORIZONTAL offset of the aircraft from the "
                             "source axis (default 0: directly overhead, "
                             "where the radiation term vanishes; a few km "
                             "restores the radiative component the real fast "
                             "channel targets)")
    parser.add_argument("--optical-distance-km", type=float, default=None,
                        help="observer distance for the optical irradiance "
                             "panel ONLY; by default it follows the same "
                             "aircraft geometry as the EFCM panels")
    add_cloud_arguments(parser)
    args = parser.parse_args()

    series = current_moment_series(args.capture_dir, args.min_frame_macros)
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

    # One emission-weighted source altitude sets both the aircraft geometry
    # (optical irradiance + EFCM) and the ground receiver's slant geometry.
    src_alt_m, efcm_r_m, efcm_zenith, efcm_label = observer_geometry(
        optical["alt_m"], optical["r337_lo"],
        args.observer_altitude_km_msl * 1e3, args.efcm_offset_km * 1e3,
    )
    _, ground_r_m, ground_zenith, _ = observer_geometry(
        optical["alt_m"], optical["r337_lo"], 0.0, args.distance_km * 1e3,
    )
    efcm_label = f"ER-2 {efcm_label}"
    e_raw = dipole_field_terms(
        m_smooth, dt, ground_r_m, ground_zenith, 2.0
    )["e_theta_radiation"]
    spec_f, spec_a = amplitude_spectrum(e_raw, dt, "hann")
    _, spec_phi = spectral_energy_density(e_raw, dt, "hann")
    freq = np.fft.rfftfreq(len(e_raw), dt)

    ground = source_context(series, ground_r_m, ground_zenith)
    aircraft = source_context(series, efcm_r_m, efcm_zenith)
    print(ground["summary"])
    print(f"  at the aircraft ({efcm_label}): smearing "
          f"{aircraft['smear_s'] * 1e6:.2f} us (corner "
          f"{aircraft['corner_hz'] / 1e3:.1f} kHz), point-dipole error "
          f"(L/R)^2 = {aircraft['dipole_error']:.3g}")

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(
        len(BANDS) + 7, 1, figsize=(11.5, 23.5), constrained_layout=True
    )
    fig.suptitle(
        (args.title or args.capture_dir.parent.name)
        + f"\nEFCM + optical at the {efcm_label}; LF/VLF at ground, "
        f"{args.distance_km:.0f} km horizontal; source time throughout",
        fontsize=11,
    )

    ax = axes[0]
    n1 = series["n_ge1MeV"]
    ax.plot(t_us, n1, lw=1.1, color="#ff7f0e")
    i_pk = int(np.argmax(n1))
    ax.axvline(t_us[i_pk], color="#ff7f0e", ls=":", lw=0.8)
    ax.set_title(
        f"source lightcurve: N(E >= 1 MeV) electrons"
        f"  (peak {n1[i_pk]:.2e} at t = {t_us[i_pk]:.1f} us)",
        fontsize=9, loc="left",
    )
    ax.set_ylabel("N >= 1 MeV")

    ax = axes[1]
    n1_pos = np.clip(n1, np.max(n1) / 1e10 if np.max(n1) > 0 else 1.0, None)
    ax.plot(t_us, n1_pos, lw=1.1, color="#ff7f0e")
    ax.axvline(t_us[i_pk], color="#ff7f0e", ls=":", lw=0.8)
    ax.set_yscale("log")
    ax.set_title(
        "source lightcurve: N(E >= 1 MeV) electrons (log scale)",
        fontsize=9, loc="left",
    )
    ax.set_ylabel("N >= 1 MeV")

    ax = axes[2]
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
        fontsize=9, loc="left",
    )

    ax = axes[3]
    if args.optical_distance_km is not None:
        dist_m = args.optical_distance_km * 1e3
        dist_label = f"{args.optical_distance_km:.0f} km"
    else:
        dist_m, dist_label = efcm_r_m, efcm_label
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
        fontsize=9, loc="left",
    )

    # EFCM (ALOFT field-change meter): the vertical dipole field at the
    # aircraft through each channel's RC response and digitizer-Nyquist
    # low-pass, then differentiated -- the instrument records the derivative
    # of the field impulse. The t = 0 baseline (p = 0, rc_highpass y[0] = 0)
    # deliberately drops the artificial seed-injection step (~1e-6 of peak M).
    e_efcm = efcm_vertical_field(m_smooth, dt, efcm_r_m, efcm_zenith)
    overhead = args.efcm_offset_km == 0.0
    for i_ax, (chan, tau, f_ny) in enumerate((
        ("slow", EFCM_TAU_SLOW_S, EFCM_FNY_SLOW_HZ),
        ("fast", EFCM_TAU_FAST_S, EFCM_FNY_FAST_HZ),
    )):
        ax = axes[4 + i_ax]
        e_chan = apply_lowpass(rc_highpass(e_efcm, tau, dt), f_ny, dt)
        dedt_chan = np.gradient(e_chan, dt)
        color = "#8c564b" if chan == "slow" else "#e377c2"
        ax.plot(t_us, dedt_chan, lw=0.9, color=color)
        ax.set_ylabel("dE$_z$/dt (V/m/s)")
        twin = ax.twinx()
        twin.plot(t_us, e_chan, lw=0.7, ls="--", color="0.45")
        twin.set_ylabel("$\\Delta$E$_z$ (V/m)", fontsize=8, color="0.45")
        twin.tick_params(labelsize=7, colors="0.45")
        f_hp = 1.0 / (2.0 * math.pi * tau)
        # The advertised digitizer Nyquist is rarely what governs: name the
        # limit that actually does.
        top_name, f_top = min(
            (
                ("digitizer Nyquist", f_ny),
                ("diagnostic cadence", 0.5 / dt),
                ("source smoothing", BOXCAR_CORNER / max(args.smooth_us * 1e-6, dt)),
            ),
            key=lambda limit: limit[1],
        )
        tau_label = "150 ms" if chan == "slow" else "100 us"
        ax.set_title(
            f"EFCM {chan} channel dE$_z$/dt: RC tau {tau_label} "
            f"({f_hp:.3g} Hz) to {f_top/1e3:.0f} kHz ({top_name}); peak "
            f"{np.max(np.abs(dedt_chan)):.2g} V/m/s, "
            f"{np.max(np.abs(e_chan)):.2g} V/m; "
            + ("radiation exactly 0 overhead"
               if overhead else
               f"theta {math.degrees(efcm_zenith):.0f} deg, radiation included"),
            fontsize=9, loc="left",
        )
    for i_band, (label, f_lo, f_hi, color) in enumerate(BANDS):
        e_band = np.fft.irfft(
            np.fft.rfft(e_raw) * butterworth_band_mask(freq, f_lo, f_hi), n=len(e_raw)
        )
        ax = axes[6 + i_band]
        ax.plot(t_us, e_band, lw=0.9, color=color)
        note = ""
        if (t_s[-1] - t_s[0]) < 2.0 / f_lo:
            note += "  [record < 2 periods of band floor]"
        # Compare the log-axis mid-band: a band whose bulk sits above the
        # source-size corner is dominated by content the point-source model
        # cannot support.
        if math.sqrt(f_lo * f_hi) > ground["corner_hz"]:
            note += ("  [mostly above the source-size corner "
                     f"{ground['corner_hz']/1e3:.0f} kHz: point source "
                     "overestimates]")
        ax.set_title(
            f"{label} at ground, slant R = {ground_r_m/1e3:.1f} km, image x2 "
            f"(|E|_peak = {np.max(np.abs(e_band)):.2g} V/m){note}",
            fontsize=9, loc="left",
        )
        ax.set_ylabel("E (V/m)")
    for ax in axes[:-1]:
        ax.grid(alpha=0.25)
    axes[-2].set_xlabel("source time (us)")

    ax = axes[-1]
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
    if math.isfinite(ground["corner_hz"]):
        ax.axvline(ground["corner_hz"], color="#d62728", ls="--", lw=0.8)
        ax.text(
            ground["corner_hz"] * 1.15, 0.6, "source-size smearing corner",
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
        fontsize=9, loc="left",
    )
    ax.grid(alpha=0.25, which="both")

    # constrained_layout does not know about fig.text or, once a rect is set,
    # about the suptitle: reserve both strips explicitly.
    fig.get_layout_engine().set(rect=(0.0, 0.022, 1.0, 0.982))
    fig.text(
        0.005, 0.001,
        "M(t) from exact recorded currents (kinetic e- incl. sub-MeV, "
        f"positrons, fluid conduction: {ground['fluid_fraction']*100:.0f}% of "
        f"the peak). Point dipole: (L/R)^2 = {aircraft['dipole_error']:.2g} at "
        f"the aircraft vs {ground['dipole_error']:.2g} at the ground receiver "
        f"-- the {series['source_geometry']['peak_span_z_m']/1e3:.1f} km source "
        f"span against a {efcm_r_m/1e3:.1f} km standoff, so an (L/R)^2 near 1 "
        "means an order-unity geometry error on the aircraft panels. "
        "Source-size smearing "
        f"{aircraft['smear_s']*1e6:.1f} / {ground['smear_s']*1e6:.1f} us "
        f"(corner {aircraft['corner_hz']/1e3:.0f} / "
        f"{ground['corner_hz']/1e3:.0f} kHz), from the energetic beam and so "
        "an upper bound on the corner. Retardation is NOT applied: add R/c = "
        f"{efcm_r_m/C_LIGHT*1e6:.0f} us (aircraft) or "
        f"{ground_r_m/C_LIGHT*1e6:.0f} us (ground). Amplitudes scale with this "
        f"run's seed normalization: implied N_re = {ground['n_re']:.2e} = "
        f"{ground['n_re_ratio']:.0f}x an average TGF. EFCM constants: ALOFT "
        "instrument page; method: Dwyer & Cummer, JGR 2013, "
        "doi:10.1002/jgra.50188."
        if series["source_geometry"] is not None else
        "M(t) from exact recorded currents; source geometry unavailable, so "
        "the point-dipole and smearing limits are not quantified here.",
        fontsize=6.5, va="bottom", wrap=True,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=180)
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
