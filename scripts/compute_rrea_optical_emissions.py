"""Optical emissions (337.1 nm N2 2P and 777.4 nm OI) from a profiled-video capture.

Physics (Xu, Celestin & Pasko, JGR 120, 1355, 2015, doi:10.1002/2014JA020425;
repo copy docs/papers/optical_emissions_Xu.pdf): TGF-scale electron avalanches excite air
molecules mainly through the huge population of low-energy secondary
electrons.  Two source terms:

* DEGRADATION term (dominant in this simulation's regime): every ionizing
  collision cascade converts a fixed fraction of the deposited energy into
  fluorescence, independent of the ambient field.  This is exactly the
  air-fluorescence yield measured for cosmic-ray showers: for the 337.1 nm
  band (N2 C3Pi_u -> B3Pi_g, 2P(0,0)) the world average is
  7.04 +/- 0.24 photons/MeV at 800 hPa, 293 K, dry air (Rosado et al.,
  arXiv:1103.2022; AIRFLY absolute measurement 7.9 +/- 2.0, arXiv:0812.3649),
  with collisional quenching FY(P,T) = Y0 / (1 + P/P'(T)), P'(293 K) =
  15.9 hPa and P'(T) ~ T^0.86 (AIRFLY; see fy337_ph_per_mev).  Water-vapour
  quenching is strong (P'_H2O = 1.28 hPa) but negligible above ~5 km and is
  not modeled.  The engine's reduced CSV records the cumulative
  ion-pair count (N_cumulative_e_created) every diag interval; deposited
  energy = pairs * W_air (33.97 eV/pair) -- verified against the engine's own
  transport_energy_loss_eV ledger (~39 eV/pair incl. bremsstrahlung; the
  script prints the ratio and warns if it drifts).

* FIELD-DRIVEN term: fluid electrons re-accelerated by the local field excite
  N2(C3Pi_u) directly (threshold 11.03 eV).  Xu et al. quantify the total
  (field + degradation) yield per runaway electron per meter at ground
  pressure: 6.2, 10.7, 38.3 photons/m (300-430 nm) at E/N = 16, 46.5, 70 Td.
  Dividing by the pure degradation floor (dE/dx = 0.22 MeV/m at STP times the
  quenched 300-430 nm yield) gives an enhancement factor f(E/N) that this
  script interpolates and applies as a field-enhancement ESTIMATE for the
  337 nm band, with E/N built from the capture's recorded ambient peak field
  (profile_e0_peak_v_per_m in the reduced CSV) times the ne_low-weighted
  screened-field fraction.

  r337_lo/r337_hi are SCENARIOS, not rigorous bounds, and the error runs BOTH
  ways.  Xu integrates local EEDF-dependent excitation and quenched
  excited-state populations in space; this script multiplies the global
  transient pair-deposition rate by the steady homogeneous-RREA yield ratio
  at ONE mean E/N and ONE mean altitude.
    - UNDER: f is convex, so evaluating at the mean field understates the
      mean of f over a field mixture (Jensen): a 50/50 mix of 0 and 69.9 Td
      has mean enhancement 6.0 while f(34.95 Td) = 2.5.
    - OVER: the 0 Td anchor is our normalization convenience, NOT a Xu
      calculation.  Xu's lowest RREA point is 16 Td while production E/N
      sits near 12-15 Td, so essentially ALL of the applied enhancement
      comes from log-linear interpolation across the unconstrained 0-16 Td
      segment.  The runaway threshold is 10.4 Td (Xu's 2.8 kV/cm at ground
      density); a steep turn-on near it would make log-linear overstate f.
  E/N also mixes two spatial reductions: the field fraction is ne_low-weighted
  over the whole profile_active z-band, while n_m3 is a point value at the
  beam mean altitude.  If the capture lacks the ne_low-weighted field-fraction
  diagnostic the enhancement is NOT applied (f = 1, r337_hi = r337_lo) rather
  than assuming an unscreened field.

* 777.4 nm (OI 3p5P -> 3s5S, the second ASIM/MMIA photometer band) is NOT a
  nitrogen fluorescence band and is NOT covered by Xu et al. -- this is an
  independent order-of-magnitude model: in cold (leaderless) discharges the
  band comes from dissociative excitation of O2, sigma = 4.23e-18 cm^2 at
  100 eV (Erdman & Zipf, JGR 92, 1987).  Excitations per ion pair ~ x_O2 *
  sigma_777 / sigma_ion_air ~ 3.5e-3, heavily quenched (A = 3.69e7 1/s vs
  collisional quenching at ~5.9e-10 / 9.4e-10 cm^3/s by N2/O2 -- O(3p3P)
  TALIF proxies from Niemi et al. 2005, standing in for the target O(3p5P)
  state).  The displayed x/3 band is a NOMINAL spread: the single-energy
  (100 eV) cross-section ratio applied to the broad degradation spectrum and
  the proxy quenching coefficients carry uncertainty that may exceed it.
  A weak 777.4 nm output relative to 337 nm is still the expected physics:
  MMIA sees strong 777.4 only from hot leader channels, which this RREA
  simulation does not contain (Heumesser et al., GRL 48, 2021).

Emission altitude: quenching/density/E-over-N are evaluated at the mean z of
the ENERGETIC electrons (the video diagnostic's energy threshold), while the
337 nm emitters follow the low-energy ionization volume (Xu Fig. 5: half of
N2(C) production is by electrons below ~13 eV).  The two are cross-checked at
runtime against the instantaneous ionization-weighted altitude derived from the
recorded positive-ion center of mass (positive ions sit where ionization
happened).  A warning is printed if the offset exceeds 300 m.

Radiative transfer to the observer IS modelled, by default: the source rates
are handed to cloudscat (scripts/rrea_cloud_scattering.py) for Mie + Rayleigh
transport through the ALOFT thundercloud, and the irradiance panel shows that
beside the free-space source/(4 pi d^2) reference.  This is where the model
departs from Xu et al., who stop at the source (their section 2.2).

How much it matters depends steeply on where the source sits relative to
cloud top, which is therefore a flag (--cloud-top-km) and is printed on the
figure.  E125 emits at 12.0-12.4 km.  Against cloudscat's shipped 12 km top
the source is essentially OUTSIDE the cloud, the direct beam survives, and
the effect is small (+3 to +7 us delay, FWHM 25 -> 30 us).  The default here
is a 16 km top, ordinary for the deep convection ALOFT flew over, which puts
the source ~4 km inside: the Mie mean free path is ~16 m, so that is a few
hundred optical depths, the direct beam is extinguished and the observed
pulse becomes a diffusion tail.  Neither is "the" answer -- state the top.

Both irradiance curves are plotted on SOURCE time: the geometric light travel
(25 us at the ER-2, four times the scattering delay) is removed from the
transported curve so it is comparable to the free-space one and to the radio
panels, and any residual lag is genuinely scattering.
--no-cloud-scattering restores the free-space-only panel.  Sub-eV and
quenching caveats are unchanged.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

from rrea_cloud_scattering import (
    OBSERVER_ALTITUDE_M_MSL,
    emission_weighted_altitude,
)
from compute_rrea_radio_waveform import (
    add_cloud_arguments,
    as_float,
    boxcar,
    figure_argument_parser,
    read_csv_rows,
)
from rrea_video_contract import dedup_reduced_rows_by_step

# ---------------------------------------------------------------------------
# Constants (provenance in the module docstring)
W_AIR_EV = 33.97  # eV per ion pair in air (ICRU 31)
K_BOLTZ = 1.380649e-23  # J/K
X_N2 = 0.7809
X_O2 = 0.2095

# 337.1 nm band (N2 2P(0,0))
FY337_REF_PH_PER_MEV = 7.04  # at 800 hPa, 293 K, dry air
FY337_REF_P_HPA = 800.0
FY337_REF_T_K = 293.0
P_PRIME_337_HPA = 15.9  # AIRFLY quenching reference pressure at 293 K
E_PHOTON_337_J = 5.894e-19  # h*c / 337.1 nm
# 337.1 nm share of the 2P+1N 300-430 nm band complex (Nagano et al. 2004,
# 850 keV column of Xu et al. Table 1) -- used only for the Xu-anchor
# enhancement factor below.
FRACTION_337_OF_300_430 = 0.353
# Minimum-ionizing dynamic friction force in air at STP.
DEDX_STP_MEV_PER_M = 0.220

# Xu et al. (2015) section 4.1: total fluorescence photons (300-430 nm,
# quenched, ground pressure) per runaway electron per meter in steady RREA at
# E/N = 16, 46.5, 70 Td.  The 0 Td anchor is the field-free degradation floor
# dE/dx(STP) * FY_300-430(1013 hPa), derived from this script's own 337 nm
# yield model below so the two cannot drift apart (~3.48 ph/m).
XU_EN_TD = np.array([0.0, 16.0, 46.5, 69.9])

# 777.4 nm OI multiplet
SIGMA_777_CM2 = 4.23e-18  # e + O2 -> O(3p5P), 100 eV (Erdman & Zipf 1987)
SIGMA_ION_AIR_CM2 = 2.5e-16  # air ionization cross section at 100 eV
EXC_PER_PAIR_777 = X_O2 * SIGMA_777_CM2 / SIGMA_ION_AIR_CM2  # ~3.5e-3
UNCERTAINTY_FACTOR_777 = 3.0
A_777_PER_S = 3.69e7  # radiative rate of the OI 3p5P multiplet (tau ~ 27 ns)
KQ_N2_777_M3_S = 5.9e-16  # O(3p3P) proxies (Niemi et al. 2005)
KQ_O2_777_M3_S = 9.4e-16
E_PHOTON_777_J = 2.556e-19  # h*c / 777.4 nm


def load_reduced(path: Path) -> dict:
    ordered = dedup_reduced_rows_by_step(read_csv_rows(path), source=path)
    time_s = np.array([as_float(r, "time_s") for r in ordered])

    def col(key: str) -> np.ndarray:
        return np.nan_to_num(np.array([as_float(r, key, 0.0) for r in ordered]))

    out = {
        "time_s": time_s,
        "n_pairs_cum": col("N_cumulative_e_created"),
        "n_ge1MeV": col("N_kinetic_e_ge_1MeV_real"),
        "energy_loss_eV_cum": col("transport_energy_loss_eV"),
        "photon_absorbed_eV_cum": col("photon_absorbed_energy_eV"),
        "positron_loss_eV_cum": col("positron_transport_energy_loss_eV"),
        "soft_brems_eV_cum": col("photon_continuous_soft_brems_energy_eV"),
    }
    # The pair counter drives every yield here, and restart legs stitch CSVs:
    # a counter reset would be silently clipped to a zero rate downstream, so
    # fail closed instead.
    if np.any(np.diff(out["n_pairs_cum"]) < 0.0):
        raise SystemExit(
            "N_cumulative_e_created decreases (restart-leg stitch or counter "
            "reset); the ion-pair rate would be silently clipped to zero")
    # ne_low-weighted |E|/E0_peak: prefer the largest recorded channel radius.
    # Missing column -> None: the caller must NOT assume an unscreened field.
    frac_key = None
    for key in ordered[0]:
        if key.startswith("profile_active_abs_e_over_e0_peak_ne_low_weighted_r"):
            radius = float(key.rsplit("_r", 1)[1].rstrip("m"))
            if frac_key is None or radius > frac_key[1]:
                frac_key = (key, radius)
    out["field_fraction"] = col(frac_key[0]) if frac_key else None
    out["field_fraction_column"] = (
        frac_key[0] if frac_key
        else "(missing; field screening unknown, Xu enhancement NOT applied)")
    # Ambient peak field as the engine recorded it (0/absent -> None).
    e0 = as_float(ordered[-1], "profile_e0_peak_v_per_m", 0.0)
    out["e0_peak_v_per_m"] = e0 if e0 > 0.0 else None
    # Ionization-weighted altitude cross-check inputs (may be absent).
    out["positive_ion_center_z_m"] = (
        col("positive_ion_center_z_m")
        if "positive_ion_center_z_m" in ordered[0] else None)
    return out


def load_beam_altitude(path: Path, min_macros: int) -> tuple[np.ndarray, np.ndarray]:
    """Return (t_s, mean_z_m) for frames with a valid energetic population."""
    rows = read_csv_rows(path)
    t, mean_z = [], []
    for row in rows:
        w = as_float(row, "energetic_weight", 0.0)
        macros = as_float(row, "energetic_macro_count", 0.0)
        if not (w > 0.0) or macros < min_macros:
            continue
        t.append(as_float(row, "time_s"))
        mean_z.append(as_float(row, "mean_z_m"))
    if len(t) < 1:
        raise SystemExit(f"{path}: no frames pass the min-macros filter")
    return np.array(t), np.array(mean_z)


def load_profile(path: Path) -> dict:
    rows = read_csv_rows(path)
    alt_m = np.array([as_float(r, "altitude_km_MSL") * 1000.0 for r in rows])
    n_m3 = np.array([as_float(r, "neutral_number_density_cm3") * 1e6 for r in rows])
    temp_k = np.array([as_float(r, "temperature_K") for r in rows])
    if not np.all(np.diff(alt_m) > 0):
        raise SystemExit(f"{path}: altitudes not strictly increasing")
    return {"alt_m": alt_m, "n_m3": n_m3, "temp_k": temp_k}


def capture_altitude_z0_m(capture_dir: Path, override: float | None) -> float:
    if override is not None:
        return override
    meta = capture_dir / "rrea_video" / "video_capture_metadata.json"
    if meta.exists():
        return float(json.loads(meta.read_text())["altitude_msl_at_z0_m"])
    print("WARN: no --z0-altitude-m and no video_capture_metadata.json; assuming 9000 m")
    return 9000.0


def fy337_ph_per_mev(p_hpa: np.ndarray, temp_k: np.ndarray) -> np.ndarray:
    """Quenched 337.1 nm yield: FY = Y0 / (1 + P/P'(T)).

    Quenching rate ~ N sigma v ~ P sigma(T) T^-0.5, so P'(T) ~ T^(0.5 - alpha)
    for sigma ~ T^alpha.  AIRFLY measured alpha_337.1 = -0.36 +/- 0.08 (Ave et
    al., NIM A 597, 50, 2008, Table 1), giving P' ~ T^0.86.  The sqrt(T) this
    replaced was the alpha = 0 assumption that paper refutes, and it
    overestimated the yield at altitude (their Fig. 4).
    """
    y0 = FY337_REF_PH_PER_MEV * (1.0 + FY337_REF_P_HPA / P_PRIME_337_HPA)
    p_prime = P_PRIME_337_HPA * (temp_k / FY337_REF_T_K) ** 0.86
    return y0 / (1.0 + p_hpa / p_prime)


# Field-free degradation floor and the 0 Td anchor, derived from the yield
# model above so a change there cannot silently desynchronize the enhancement.
XU_FLOOR_PH_PER_M = float(
    DEDX_STP_MEV_PER_M
    * fy337_ph_per_mev(np.array([1013.25]), np.array([FY337_REF_T_K]))[0]
    / FRACTION_337_OF_300_430)
XU_YIELD_PH_PER_M = np.array([XU_FLOOR_PH_PER_M, 6.2, 10.7, 38.3])


def quench_factor_777(n_m3: np.ndarray) -> np.ndarray:
    quench = KQ_N2_777_M3_S * X_N2 * n_m3 + KQ_O2_777_M3_S * X_O2 * n_m3
    return A_777_PER_S / (A_777_PER_S + quench)


def enhancement_337(en_td: np.ndarray) -> np.ndarray:
    """Field-driven/degradation total-yield ratio, log-interpolated from the
    Xu et al. anchors; clamped at the last anchor (we never exceed ~70 Td)."""
    ratio = XU_YIELD_PH_PER_M / XU_FLOOR_PH_PER_M
    en = np.clip(en_td, 0.0, XU_EN_TD[-1])
    return np.exp(np.interp(en, XU_EN_TD, np.log(ratio)))


def deposition_weighted_enhancement(
    n_ion_m3: np.ndarray,
    abs_e_kvpm: np.ndarray,
    t_frames_s: np.ndarray,
    cell_volume_m3: np.ndarray,
    n_z_m3: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, dict]:
    """Pure core of the frame-local Xu enhancement (closed-form testable).

    Per frame interval: deposition = clip(delta n_positive_ion, >= 0) * cell
    volume (ion drift/recombination makes raw deltas negative, which would
    unbound the ratio), local E/N from |E| and the row air density, and
    f_local = sum(dep * f(E/N)) / sum(dep).  Returns (interval midpoints,
    f_local series, stats) where stats carries the two deposition-weighted
    summaries whose difference IS the spatial Jensen gap:
    f_of_mean_en = f(<E/N>) vs f_local_mean = <f(E/N)>.
    """
    t_mid: list[float] = []
    f_local: list[float] = []
    dep_sum = f_num = en_num = 0.0
    for k in range(1, n_ion_m3.shape[0]):
        dep = (np.clip(np.asarray(n_ion_m3[k], dtype=float)
                       - np.asarray(n_ion_m3[k - 1], dtype=float), 0.0, None)
               * cell_volume_m3[None, :])
        total = float(np.sum(dep))
        if total <= 0.0:
            continue
        en_td = (np.asarray(abs_e_kvpm[k], dtype=float) * 1e3
                 / n_z_m3[:, None] / 1e-21)
        f_cell = enhancement_337(en_td)
        t_mid.append(0.5 * float(t_frames_s[k - 1] + t_frames_s[k]))
        f_local.append(float(np.sum(dep * f_cell)) / total)
        dep_sum += total
        f_num += float(np.sum(dep * f_cell))
        en_num += float(np.sum(dep * en_td))
    if not t_mid:
        return np.array([]), np.array([]), {}
    stats = {
        "f_local_mean": f_num / dep_sum,
        "f_of_mean_en": float(enhancement_337(np.array([en_num / dep_sum]))[0]),
    }
    return np.array(t_mid), np.array(f_local), stats


def frame_local_enhancement(
    capture_dir: Path,
    profile: dict,
    verbose: bool = True,
) -> tuple[np.ndarray, np.ndarray, dict] | None:
    """Frame-derived local enhancement, or None without a frame stream.

    Import is function-local in BOTH directions: the renderer imports this
    module the same way, so a module-level import here would be a cycle.
    """
    try:
        from render_rrea_profiled_video import (
            frame_array_indices,
            load_frames,
        )
    except ImportError as exc:  # pragma: no cover - environment-dependent
        if verbose:
            print(f"note: frame reader unavailable ({exc}); "
                  "scalar enhancement kept")
        return None
    try:
        frames, frame_meta, capture_meta, _ = load_frames(capture_dir)
    except SystemExit as exc:
        if verbose:
            print(f"note: no frame stream ({exc}); scalar enhancement kept")
        return None
    idx = frame_array_indices(capture_meta, frames)
    if idx["positive_ion"] is None:
        if verbose:
            print("note: frames lack n_positive_ion_m3; "
                  "scalar enhancement kept")
        return None
    nz, nr = frames.shape[2], frames.shape[3]
    r_min = float(capture_meta["r_min_m"])
    dr = (float(capture_meta["r_max_m"]) - r_min) / nr
    z_min = float(capture_meta["z_min_m"])
    dz = (float(capture_meta["z_max_m"]) - z_min) / nz
    r_centers = r_min + (np.arange(nr) + 0.5) * dr
    vol = 2.0 * math.pi * r_centers * dr * dz
    alt = (float(capture_meta["altitude_msl_at_z0_m"]) + z_min
           + (np.arange(nz) + 0.5) * dz)
    n_z = np.interp(alt, profile["alt_m"], profile["n_m3"])
    t_frames = np.array([float(m["time_s"]) for m in frame_meta])
    return deposition_weighted_enhancement(
        frames[:, idx["positive_ion"]], frames[:, idx["field"]],
        t_frames, vol, n_z)


def optical_series(
    capture_dir: Path,
    *,
    profile_csv: Path | None = None,
    z0_altitude_m: float | None = None,
    e0_peak_kv_per_m: float | None = None,
    smooth_us: float = 1.0,
    min_frame_macros: float = 10.0,
    verbose: bool = True,
) -> dict:
    """Compute the 337.1 / 777.4 nm source-rate series for one capture.

    e0_peak_kv_per_m=None (the default) uses the ambient peak field the
    capture itself recorded (profile_e0_peak_v_per_m in rrea_reduced.csv);
    an explicit value overrides it (a WARN is printed if they disagree).

    Returns a dict with t_s, pairs_rate, dep_mev_s, n_ge1MeV, alt_m, n_m3,
    p_hpa, fy337, q777, en_td, f_enh, r337_lo/hi, r777_lo/mid/hi and the
    field-fraction column name.  Importable by the multiband/video plot
    scripts so optical panels share this single implementation.
    """
    if profile_csv is None:
        profile_csv = (Path(__file__).resolve().parent.parent
                       / "EFIELD_profile" / "rrea_threshold_NRLMSISE00_gulf_284kVpm.csv")
    profile = load_profile(profile_csv)
    z0_m = capture_altitude_z0_m(capture_dir, z0_altitude_m)

    reduced = load_reduced(capture_dir / "rrea_reduced.csv")
    frame_t, frame_mean_z = load_beam_altitude(
        capture_dir / "rrea_video" / "particle_moments.csv", min_frame_macros)

    t = reduced["time_s"]
    dt = float(np.median(np.diff(t)))

    # Ion-pair rate (the fluorescence driver) from the cumulative counter.
    pairs_cum = boxcar(reduced["n_pairs_cum"], dt, smooth_us * 1e-6)
    pairs_rate = np.clip(np.gradient(pairs_cum, t), 0.0, None)
    dep_mev_s = pairs_rate * W_AIR_EV * 1e-6

    # Ledger cross-check: engine energy-loss counter vs pairs * W.
    ev_per_pair = (reduced["energy_loss_eV_cum"][-1]
                   / max(reduced["n_pairs_cum"][-1], 1.0))
    if verbose:
        print(f"ledger check: transport_energy_loss / N_cumulative_e_created = "
              f"{ev_per_pair:.2f} eV/pair (physical W = {W_AIR_EV}; "
              f"excess ~ bremsstrahlung share)")
    if not (25.0 < ev_per_pair < 60.0):
        print("WARN: eV/pair outside 25-60 -- pair counting or energy ledger "
              "changed; yields may be biased")
    # Absorbed photons are already folded into the pair count; brems below the
    # manifest cut is continuous drag, never re-deposited, so it is the one channel
    # genuinely MISSING from the fluorescence driver.
    total_loss_eV = max(reduced["energy_loss_eV_cum"][-1], 1.0)
    photon_share = reduced["photon_absorbed_eV_cum"][-1] / total_loss_eV
    soft_brems_share = reduced["soft_brems_eV_cum"][-1] / total_loss_eV
    if verbose:
        print(f"photon-deposited share of energy: {photon_share:.2e} "
              f"(folded into pairs); soft-brems drag share: "
              f"{soft_brems_share:.2e} (radiated, never re-deposited -- "
              f"yields are low by at most this much)")

    # Emission altitude: beam mean z (energetic electrons trace the cascade).
    alt_m = z0_m + np.interp(t, frame_t, frame_mean_z,
                             left=frame_mean_z[0], right=frame_mean_z[-1])
    n_m3 = np.interp(alt_m, profile["alt_m"], profile["n_m3"])
    temp_k = np.interp(alt_m, profile["alt_m"], profile["temp_k"])
    p_hpa = n_m3 * K_BOLTZ * temp_k / 100.0

    # Cross-check: the 337 nm emitters follow the low-energy ionization
    # volume, not the energetic beam.  Positive ions sit where ionization
    # happened, so d(N*zbar_ion)/dt / dN/dt is the instantaneous
    # ionization-weighted z; compare it (deposition-weighted) to alt_m.
    zi = reduced["positive_ion_center_z_m"]
    if zi is not None and np.max(reduced["n_pairs_cum"]) > 0.0:
        d_num = np.gradient(boxcar(reduced["n_pairs_cum"] * zi, dt, 5e-6), t)
        d_den = np.gradient(boxcar(reduced["n_pairs_cum"], dt, 5e-6), t)
        valid = d_den > 0.01 * np.max(d_den)
        if np.any(valid):
            z_ion = z0_m + d_num[valid] / d_den[valid]
            offs = np.abs(z_ion - alt_m[valid])
            w_dep = dep_mev_s[valid]
            off_m = (float(np.average(offs, weights=w_dep))
                     if float(np.sum(w_dep)) > 0.0 else float(np.mean(offs)))
            if verbose:
                print(f"emission-altitude cross-check: ionization-weighted z "
                      f"vs energetic mean z offset = {off_m:.0f} m "
                      f"(deposition-weighted)")
            if off_m > 300.0:
                print(f"WARN: ionization volume trails the energetic beam by "
                      f"{off_m:.0f} m (>300 m ~ 4% density) -- quenching/E-over-N "
                      f"altitude proxy is getting inaccurate")

    fy337 = fy337_ph_per_mev(p_hpa, temp_k)
    q777 = quench_factor_777(n_m3)

    # Ambient peak field: explicit argument > capture-recorded value.
    e0_csv_kv = (reduced["e0_peak_v_per_m"] / 1e3
                 if reduced["e0_peak_v_per_m"] is not None else None)
    if e0_peak_kv_per_m is None:
        if e0_csv_kv is not None:
            e0_kv = e0_csv_kv
            e0_origin = "from capture profile_e0_peak_v_per_m"
        else:
            raise ValueError(
                "capture does not record profile_e0_peak_v_per_m; pass "
                "e0_peak_kv_per_m explicitly instead of inventing a case field"
            )
    else:
        e0_kv = e0_peak_kv_per_m
        e0_origin = "explicit argument"
        if e0_csv_kv is not None and abs(e0_kv - e0_csv_kv) > 0.01 * e0_csv_kv:
            print(f"WARN: explicit E0 = {e0_kv:g} kV/m disagrees with the "
                  f"capture's recorded {e0_csv_kv:g} kV/m -- E/N and the Xu "
                  f"enhancement follow the explicit value")
    if verbose:
        print(f"ambient peak field E0 = {e0_kv:g} kV/m ({e0_origin})")

    if reduced["field_fraction"] is not None:
        en_td = e0_kv * 1e3 * reduced["field_fraction"] / n_m3 / 1e-21
        f_enh = enhancement_337(en_td)
    else:
        # No screening diagnostic: do NOT fabricate an unscreened field.
        print("WARN: no ne_low-weighted field-fraction column in "
              "rrea_reduced.csv -- field screening unknown, Xu enhancement "
              "NOT applied (r337_hi = r337_lo)")
        en_td = np.zeros_like(t)
        f_enh = np.ones_like(t)

    # Frame-local enhancement replaces the single-mean-E/N scalar whenever
    # the capture still carries its frame stream: the deposition-weighted
    # integral of f(E/N(r,z)) is exactly the quantity the scalar path
    # approximates with one number (the spatial mixture was the review's
    # unmeasured gap; Jensen bounds it inside f's [1.0, 1.8] range).
    f_enh_source = "scalar " + reduced["field_fraction_column"]
    local = frame_local_enhancement(capture_dir, profile, verbose=verbose)
    if local is not None:
        t_mid, f_series, stats = local
        if t_mid.size:
            w_dep = np.clip(dep_mev_s, 0.0, None)
            f_scalar = (float(np.average(f_enh, weights=w_dep))
                        if float(np.sum(w_dep)) > 0.0 else float(np.mean(f_enh)))
            f_enh = np.interp(t, t_mid, f_series,
                              left=f_series[0], right=f_series[-1])
            f_enh_source = "frame-local deposition-weighted f(E/N)"
            if verbose:
                print(f"337 enhancement: scalar-column f = {f_scalar:.3f}, "
                      f"frame f(<E/N>) = {stats['f_of_mean_en']:.3f}, "
                      f"frame-local <f> = {stats['f_local_mean']:.3f} "
                      "(2nd vs 3rd isolates the spatial Jensen gap)")

    r337_lo = dep_mev_s * fy337  # degradation term only
    r337_hi = r337_lo * f_enh  # x Xu field-enhancement estimate (not a bound)
    r777_mid = pairs_rate * EXC_PER_PAIR_777 * q777

    return {
        "t_s": t,
        "dt_s": dt,
        "pairs_rate": pairs_rate,
        "dep_mev_s": dep_mev_s,
        "n_ge1MeV": reduced["n_ge1MeV"],
        "alt_m": alt_m,
        "n_m3": n_m3,
        "p_hpa": p_hpa,
        "fy337": fy337,
        "q777": q777,
        "en_td": en_td,
        "f_enh": f_enh,
        "r337_lo": r337_lo,
        "r337_hi": r337_hi,
        "r777_lo": r777_mid / UNCERTAINTY_FACTOR_777,
        "r777_mid": r777_mid,
        "r777_hi": r777_mid * UNCERTAINTY_FACTOR_777,
        "ev_per_pair": ev_per_pair,
        "field_fraction_column": reduced["field_fraction_column"],
        "f_enh_source": f_enh_source,
        "e0_peak_kv_per_m_used": e0_kv,
        "e0_origin": e0_origin,
    }


def scattered_irradiance(
    series: dict,
    *,
    observer_alt_m: float = OBSERVER_ALTITUDE_M_MSL,
    n_photons: int = 200_000,
    seed: int = 20200,
    cloud: dict | None = None,
    cloud_top_m: float | None = None,
    verbose: bool = True,
) -> dict | None:
    """Observed irradiance [uW/m^2] at the observer through cloud transport.

    Hands the source rates to scripts/rrea_cloud_scattering.py (cloudscat) and
    returns {irr337_lo, irr337_hi, irr777, captured, label} on the series' own
    time axis, or None when cloudscat is unavailable -- callers then fall back
    to the geometric 1/(4 pi d^2) panel rather than failing.

    This REPLACES the geometric curve rather than correcting it: cloudscat's
    next-event estimator already carries the direct term through exp(-tau).

    Two Monte Carlo runs, not three: the 337 upper edge is the lower edge times
    a slowly varying f_enh(t) ~ 1.5-1.7, and the cloud smears everything over
    O(100 us), so transporting it separately would cost a third of the runtime
    to resolve a difference the smearing erases.  It is scaled by the
    emission-weighted mean enhancement instead -- consistent with r337_hi being
    a declared scenario rather than a bound.
    """
    try:
        from rrea_cloud_scattering import ALOFT_CLOUD, scattered_flux
    except ImportError as exc:  # pragma: no cover - environment-dependent
        print(f"cloud scattering unavailable ({exc}); geometric panel only")
        return None
    if cloud_top_m is not None:
        cloud = {**(cloud or {}), "top_m": float(cloud_top_m)}
    t, alt_m = series["t_s"], series["alt_m"]
    out = {}
    captured = 1.0
    try:
        for key, rate, band, photon_j in (
            ("irr337_lo", series["r337_lo"], "337", E_PHOTON_337_J),
            ("irr777", series["r777_mid"], "777", E_PHOTON_777_J),
        ):
            _, flux, frac = scattered_flux(
                t, rate, alt_m, band=band, observer_alt_m=observer_alt_m,
                n_photons=n_photons, seed=seed, cloud=cloud)
            out[key] = flux * photon_j * 1e6  # ph m^-2 s^-1 -> uW/m^2
            captured = min(captured, frac)
    except SystemExit as exc:
        # Default-on must degrade to the geometric panel, not kill the figure.
        print(f"cloud scattering skipped: {exc}")
        return None
    weight = np.clip(series["r337_lo"], 0.0, None)
    mean_enh = (float(np.average(series["f_enh"], weights=weight))
                if float(np.sum(weight)) > 0.0 else 1.0)
    out["irr337_hi"] = out["irr337_lo"] * mean_enh
    out["captured"] = captured
    # The cloud delays light past the end of the source window, so the shared
    # timeline shows only part of the scattered signal.  Say so on the panel:
    # a curve carrying a fraction of its fluence must not look complete.
    top_km = (cloud or {}).get("top_m", ALOFT_CLOUD["top_m"]) / 1e3
    out["label"] = (
        f"{observer_alt_m/1e3:.0f} km MSL, cloudscat transport, cloud top "
        f"{top_km:.0f} km ({n_photons:,} photons"
        + (f"; only {captured:.0%} of the scattered fluence fits this window"
           if captured < 0.9 else "") + ")")
    if verbose:
        i = int(np.argmax(out["irr337_lo"]))
        j = int(np.argmax(series["r337_lo"]))

        def fwhm_us(y):
            y = np.asarray(y, dtype=float)
            idx = np.flatnonzero(y >= y.max() / 2.0)
            return float(t[idx[-1]] - t[idx[0]]) * 1e6 if idx.size else 0.0

        print(f"cloud-scattered 337 nm peak: {out['irr337_lo'][i]:.3e} uW/m^2 "
              f"at {t[i]*1e6:.1f} us source time "
              f"(scattering delay {(t[i]-t[j])*1e6:+.1f} us, FWHM "
              f"{fwhm_us(series['r337_lo']):.1f} -> {fwhm_us(out['irr337_lo']):.1f} us; "
              f"light travel already removed)")
    return out


def observer_geometry(
    alt_m: np.ndarray,
    weights: np.ndarray,
    observer_alt_m: float,
    offset_m: float = 0.0,
) -> tuple[float, float, float, str]:
    """Emission-weighted source altitude and the geometry seen by an observer.

    Returns (source altitude MSL, slant range, polar angle from +z, label).
    The angle is atan2(offset, observer - source), so it is correct on both
    sides of the source: an observer overhead gets theta -> 0 (cos > 0), one
    on the ground below gets theta > 90 deg (cos < 0), and the vertical field
    component is e_r cos(theta) - e_theta sin(theta) in either case.

    Shared by the optical irradiance panel, the EFCM panels, and the LF/VLF
    ground receiver of plot_rrea_radio_multiband.py so one definition of "how
    far away is the source" serves them all.
    """
    src_alt_m = emission_weighted_altitude(alt_m, weights)
    vertical_m = observer_alt_m - src_alt_m
    r_m = math.hypot(offset_m, vertical_m)
    if r_m <= 0.0:
        raise SystemExit(
            "observer coincides with the emission-weighted source altitude "
            f"({src_alt_m:.0f} m MSL); give a distance or offset"
        )
    if offset_m == 0.0 and vertical_m < 0.0:
        print(
            f"WARN: emission-weighted source ({src_alt_m/1e3:.1f} km MSL) is "
            f"ABOVE the observer ({observer_alt_m/1e3:.1f} km MSL); the "
            "observer is inside or below the emitting column and the point "
            "dipole is meaningless there"
        )
    label = (
        f"{observer_alt_m/1e3:.0f} km MSL, overhead, d = {r_m/1e3:.1f} km"
        if offset_m == 0.0
        else (
            f"{observer_alt_m/1e3:.0f} km MSL, {offset_m/1e3:.0f} km "
            f"horizontal, R = {r_m/1e3:.1f} km, "
            f"theta = {math.degrees(math.atan2(offset_m, vertical_m)):.0f} deg"
        )
    )
    return src_alt_m, r_m, math.atan2(offset_m, vertical_m), label


def main() -> int:
    parser = figure_argument_parser(
        __doc__.splitlines()[0], smooth_us_default=1.0, min_frame_macros_type=float
    )
    parser.add_argument("--title", default=None)
    parser.add_argument("--profile-csv", type=Path, default=None,
                        help="NRLMSISE profile CSV (default: repo EFIELD_profile/"
                             "rrea_threshold_NRLMSISE00_gulf_284kVpm.csv)")
    parser.add_argument("--z0-altitude-m", type=float, default=None,
                        help="MSL altitude of z=0 (default: capture metadata JSON)")
    parser.add_argument("--e0-peak-kv-per-m", type=float, default=None,
                        help="ambient peak field (default: the capture's "
                             "recorded profile_e0_peak_v_per_m; explicit "
                             "values override it with a WARN on mismatch)")
    parser.add_argument("--observer-altitude-km-msl", type=float,
                        default=OBSERVER_ALTITUDE_M_MSL / 1e3,
                        help="observer MSL altitude for the irradiance panel "
                             "(default %(default)g km: the ER-2 aircraft "
                             "overhead; distance = observer altitude - mean "
                             "emission altitude)")
    parser.add_argument("--distance-km", type=float, default=None,
                        help="explicit observer distance; overrides "
                             "--observer-altitude-km-msl when given")
    add_cloud_arguments(parser)
    args = parser.parse_args()

    series = optical_series(
        args.capture_dir,
        profile_csv=args.profile_csv,
        z0_altitude_m=args.z0_altitude_m,
        e0_peak_kv_per_m=args.e0_peak_kv_per_m,
        smooth_us=args.smooth_us,
        min_frame_macros=args.min_frame_macros,
    )
    t, dt = series["t_s"], series["dt_s"]
    pairs_rate, dep_mev_s = series["pairs_rate"], series["dep_mev_s"]
    alt_m, n_m3, p_hpa = series["alt_m"], series["n_m3"], series["p_hpa"]
    fy337, q777 = series["fy337"], series["q777"]
    en_td, f_enh = series["en_td"], series["f_enh"]
    r337_lo, r337_hi = series["r337_lo"], series["r337_hi"]
    r777_lo, r777_mid, r777_hi = (
        series["r777_lo"], series["r777_mid"], series["r777_hi"])

    if args.distance_km is not None:
        dist_m = args.distance_km * 1e3
        dist_label = f"{args.distance_km:.0f} km"
    else:
        # ER-2 geometry: observer directly overhead at the given MSL altitude.
        _, dist_m, _, label = observer_geometry(
            alt_m, r337_lo, args.observer_altitude_km_msl * 1e3
        )
        dist_label = f"ER-2 {label}"
    to_irradiance_337 = E_PHOTON_337_J / (4.0 * math.pi * dist_m**2) * 1e6  # uW/m^2
    to_irradiance_777 = E_PHOTON_777_J / (4.0 * math.pi * dist_m**2) * 1e6

    i_peak = int(np.argmax(r337_lo))
    total_337_lo = float(np.trapezoid(r337_lo, t))
    total_337_hi = float(np.trapezoid(r337_hi, t))
    total_777 = float(np.trapezoid(r777_mid, t))
    print(f"emission altitude at peak: {alt_m[i_peak]/1e3:.2f} km MSL, "
          f"P = {p_hpa[i_peak]:.0f} hPa, FY337 = {fy337[i_peak]:.1f} ph/MeV, "
          f"q777 = {q777[i_peak]:.2e}")
    print(f"E/N (ne_low-weighted, {series['field_fraction_column']}): "
          f"{en_td[i_peak]:.1f} Td at peak -> 337 enhancement x{f_enh[i_peak]:.2f}")
    print(f"peak 337.1 nm source rate: {r337_lo[i_peak]:.3e} - {r337_hi[i_peak]:.3e} ph/s "
          f"({r337_lo[i_peak]*E_PHOTON_337_J:.3e} - {r337_hi[i_peak]*E_PHOTON_337_J:.3e} W)")
    print(f"peak 777.4 nm source rate: {r777_mid[i_peak]:.3e} ph/s "
          f"(x/{UNCERTAINTY_FACTOR_777:.0f} band)")
    print(f"totals so far: 337 nm {total_337_lo:.3e}-{total_337_hi:.3e} ph, "
          f"777 nm {total_777:.3e} ph; 337/777 ratio ~ "
          f"{total_337_lo/max(total_777,1.0):.0f}")

    scattered = (
        scattered_irradiance(
            series,
            observer_alt_m=args.observer_altitude_km_msl * 1e3,
            n_photons=args.cloud_photons,
            cloud_top_m=args.cloud_top_km * 1e3)
        if args.cloud_scattering else None)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    t_us = t * 1e6
    fig, axes = plt.subplots(3, 1, figsize=(11, 11), sharex=True,
                             constrained_layout=True)
    title = args.title or f"RREA optical emissions: {args.capture_dir}"
    fig.suptitle(title, fontsize=13)

    ax = axes[0]
    ax.plot(t_us, series["n_ge1MeV"], color="tab:orange", lw=1.4,
            label="N(electrons > 1 MeV)")
    ax.plot(t_us, pairs_rate * dt, color="0.5", lw=1.0,
            label=f"ion pairs per {dt*1e9:.0f} ns")
    ax.set_yscale("log")
    ax.set_ylabel("count")
    ax.axvline(t_us[i_peak], color="0.7", ls=":", lw=1)
    ax.legend(loc="lower right", fontsize=9)
    ax.set_title("Lightcurve and ionization driver", fontsize=10)

    ax = axes[1]
    ax.fill_between(t_us, np.clip(r337_lo, 1e10, None), np.clip(r337_hi, 1e10, None),
                    color="tab:blue", alpha=0.35,
                    label="337.1 nm N$_2$ 2P(0,0) [degradation .. x Xu field-enhancement estimate]")
    ax.plot(t_us, r337_lo, color="tab:blue", lw=1.2)
    ax.fill_between(t_us, np.clip(r777_lo, 1e10, None), np.clip(r777_hi, 1e10, None),
                    color="tab:red", alpha=0.30,
                    label=f"777.4 nm OI [x/{UNCERTAINTY_FACTOR_777:.0f} nominal; order-of-magnitude model]")
    ax.plot(t_us, r777_mid, color="tab:red", lw=1.2)
    ax.set_yscale("log")
    ax.set_ylabel("source photon rate (ph/s)")
    ax.axvline(t_us[i_peak], color="0.7", ls=":", lw=1)
    ax.legend(loc="lower right", fontsize=9)
    ax.set_title(
        f"Source emission at {alt_m[i_peak]/1e3:.1f} km MSL "
        f"(FY337 = {fy337[i_peak]:.0f} ph/MeV, 777 quench = {q777[i_peak]:.1e})",
        fontsize=10)

    ax = axes[2]
    ax.fill_between(t_us, np.clip(r337_lo * to_irradiance_337, 1e-12, None),
                    np.clip(r337_hi * to_irradiance_337, 1e-12, None),
                    color="tab:blue", alpha=0.35,
                    label="337.1 nm, free space")
    ax.fill_between(t_us, np.clip(r777_lo * to_irradiance_777, 1e-12, None),
                    np.clip(r777_hi * to_irradiance_777, 1e-12, None),
                    color="tab:red", alpha=0.30, label="777.4 nm, free space")
    if scattered is not None:
        ax.fill_between(t_us, np.clip(scattered["irr337_lo"], 1e-12, None),
                        np.clip(scattered["irr337_hi"], 1e-12, None),
                        color="#0d366b", alpha=0.55, label="337.1 nm, scattered")
        ax.plot(t_us, scattered["irr337_lo"], color="#0d366b", lw=1.2)
        ax.plot(t_us, scattered["irr777"], color="#7c1a19", lw=1.2,
                label="777.4 nm, scattered")
    ax.set_ylim(bottom=0.0)
    ax.set_ylabel(f"irradiance ({dist_label}) (uW/m$^2$)")
    ax.set_xlabel("time (us)")
    ax.legend(loc="lower right", fontsize=9)
    ax.set_title(
        "Isotropic-source irradiance (no atmosphere/scattering)"
        if scattered is None else
        f"Irradiance on SOURCE time (light travel removed): free space vs "
        f"cloudscat transport ({scattered['label']})",
        fontsize=10)

    caveat = (
        "Degradation term anchored to measured air-fluorescence yields (AIRFLY/Nagano); "
        "337 upper curve = degradation x Xu-2015 enhancement estimate at one mean E/N "
        "(scenario, not a rigorous bound; f is convex, so a field mixture can exceed f(mean)); "
        "777.4 nm is an independent order-of-magnitude model (O2 dissociative excitation, "
        "Erdman & Zipf 1987; x/3 band nominal, O(3p3P)-proxy quenching; not Xu-validated). "
        "Single mean emission altitude; "
        "no hot-leader channel (real events add leader 777.4 nm). "
        + ("No radiative transfer: free-space 1/(4 pi d^2) only."
           if scattered is None else
           "Scattered curves: cloudscat Monte Carlo (Mie + Rayleigh) through the "
           "ALOFT cloud, 7-12 km, 100 cm^-3, 10 um water; direct term included, "
           "so they replace rather than correct the free-space curves.")
    )
    fig.text(0.02, -0.015, caveat, fontsize=7.5, style="italic", wrap=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=180, bbox_inches="tight")
    print(f"wrote {args.output}")

    companion = args.output.with_suffix(".optical.csv")
    with companion.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        header = [
            "time_s", "pairs_per_s", "dep_MeV_per_s", "alt_m", "n_m3", "p_hPa",
            "fy337_ph_per_MeV", "quench777", "en_td", "f_enh_337",
            "r337_lo_ph_s", "r337_hi_ph_s", "r777_mid_ph_s"]
        if scattered is not None:
            header += ["scat337_lo_uW_m2", "scat337_hi_uW_m2", "scat777_uW_m2"]
        writer.writerow(header)
        for i in range(len(t)):
            row = [t[i], pairs_rate[i], dep_mev_s[i], alt_m[i], n_m3[i],
                   p_hpa[i], fy337[i], q777[i], en_td[i], f_enh[i],
                   r337_lo[i], r337_hi[i], r777_mid[i]]
            if scattered is not None:
                row += [scattered["irr337_lo"][i], scattered["irr337_hi"][i],
                        scattered["irr777"][i]]
            writer.writerow([f"{v:.8e}" for v in row])
    print(f"wrote {companion}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
