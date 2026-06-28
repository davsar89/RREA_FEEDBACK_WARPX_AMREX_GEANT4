#!/usr/bin/env python3
"""Build the repo-native Gourbin schema-4 full-transport table set.

This wrapper keeps the v4 non-Moller source package offline/reproducible and
combines it with the accepted corrected hard-Moller model.  It deliberately
writes a loader-compatible schema-4 manifest with explicit fail-closed runtime
contracts; it does not overwrite v2/v3 table sets.
"""
from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import math
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
SOURCE_DATA = ROOT / "source_data"
MC_TABLES = ROOT / "mc_tables"
VALIDATION = ROOT / "validation"
HARD_MOLLER_THRESHOLD_EV = 1.0e5
NO_EVENT_MFP_M = 1.0e99
LOSS_FLOOR_EV_PER_M = 1.0e-30
AVOGADRO = 6.02214076e23
ELECTRON_RE_M = 2.8179403262e-15
ME_C2_EV = 510_998.95069
AIR_RHO0_KG_M3 = 1.20479
W_AIR_EV = 33.97
AIR_COMPOSITION = (
    ("C", 6, 0.000124, 12.011),
    ("N", 7, 0.755267, 14.0067),
    ("O", 8, 0.231781, 15.999),
    ("Ar", 18, 0.012827, 39.948),
)
OLD_PROXY_FILES = [
    "compton_recoil_energy_cdf_air.csv",
    "compton_scatter_angle_cdf_air.csv",
    "pair_energy_share_cdf_air.csv",
    "pair_angle_cdf_air.csv",
    "photoelectric_electron_energy_air.csv",
    "electron_elastic_transport_mfp_air.csv",
    "positron_elastic_transport_mfp_air.csv",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow(row)


def dry_air_electron_density_m3(rho_kg_m3: float = AIR_RHO0_KG_M3) -> float:
    rho_g_m3 = rho_kg_m3 * 1000.0
    z_over_a = sum(w * z / a_g_mol for _sym, z, w, a_g_mol in AIR_COMPOSITION)
    return rho_g_m3 * AVOGADRO * z_over_a


def gamma_beta_tau(primary_eV: float) -> tuple[float, float, float]:
    tau = primary_eV / ME_C2_EV
    gamma = 1.0 + tau
    beta2 = 1.0 - 1.0 / (gamma * gamma)
    return gamma, beta2, tau


def moller_tail_bracket(primary_eV: float, eps_low: float) -> float:
    if not (0.0 < eps_low < 0.5):
        return 0.0
    gamma, _beta2, tau = gamma_beta_tau(primary_eV)
    return (
        (tau * tau / (gamma * gamma)) * (0.5 - eps_low)
        + 1.0 / eps_low
        - 1.0 / (1.0 - eps_low)
        - ((2.0 * gamma - 1.0) / (gamma * gamma)) * math.log((1.0 - eps_low) / eps_low)
    )


def moller_shape_integrand(primary_eV: float, eps: float) -> float:
    gamma, _beta2, tau = gamma_beta_tau(primary_eV)
    a = tau * tau / (gamma * gamma)
    b = (2.0 * gamma - 1.0) / (gamma * gamma)
    return (
        a
        + 1.0 / (eps * eps)
        + 1.0 / ((1.0 - eps) * (1.0 - eps))
        - b * (1.0 / (1.0 - eps) + 1.0 / eps)
    )


def moller_cross_section_factor_m2(primary_eV: float) -> float:
    _gamma, beta2, tau = gamma_beta_tau(primary_eV)
    if beta2 <= 0.0 or tau <= 0.0:
        return 0.0
    return 2.0 * math.pi * ELECTRON_RE_M * ELECTRON_RE_M / (beta2 * tau)


def hard_moller_sigma_m2(primary_eV: float, threshold_eV: float) -> float:
    if primary_eV <= 2.0 * threshold_eV or threshold_eV <= 0.0:
        return 0.0
    bracket = moller_tail_bracket(primary_eV, threshold_eV / primary_eV)
    return max(0.0, moller_cross_section_factor_m2(primary_eV) * bracket)


def hard_moller_mfp_m(primary_eV: float, threshold_eV: float) -> float:
    sigma = hard_moller_sigma_m2(primary_eV, threshold_eV)
    if sigma <= 0.0:
        return NO_EVENT_MFP_M
    return 1.0 / (dry_air_electron_density_m3() * sigma)


def hard_moller_energy_loss_ev_per_m(primary_eV: float, threshold_eV: float) -> float:
    if primary_eV <= 2.0 * threshold_eV or threshold_eV <= 0.0:
        return LOSS_FLOOR_EV_PER_M
    eps0 = threshold_eV / primary_eV
    eps1 = 0.5
    if eps0 >= eps1:
        return LOSS_FLOOR_EV_PER_M
    n = 512
    t0 = math.log(eps0)
    t1 = math.log(eps1)
    h = (t1 - t0) / n

    def transformed(t: float) -> float:
        eps = math.exp(t)
        return eps * eps * moller_shape_integrand(primary_eV, eps)

    total = transformed(t0) + transformed(t1)
    for i in range(1, n):
        total += (4.0 if i % 2 else 2.0) * transformed(t0 + i * h)
    dimensionless_energy_integral = total * h / 3.0
    loss = (
        dry_air_electron_density_m3()
        * moller_cross_section_factor_m2(primary_eV)
        * primary_eV
        * max(0.0, dimensionless_energy_integral)
    )
    return max(loss, LOSS_FLOOR_EV_PER_M)


def logspace(start: float, stop: float, n: int) -> list[float]:
    if n <= 1:
        return [start]
    lo = math.log10(start)
    hi = math.log10(stop)
    return [10.0 ** (lo + (hi - lo) * i / (n - 1)) for i in range(n)]


def hard_moller_energy_grid(threshold_eV: float, points_per_decade: int = 24) -> list[float]:
    e_min, e_max = 1.0e3, 1.0e10
    n = int(points_per_decade * (math.log10(e_max) - math.log10(e_min))) + 1
    values = set(logspace(e_min, e_max, n))
    for p in range(3, 11):
        values.add(10.0**p)
        values.add(2.0 * 10.0**p)
        values.add(5.0 * 10.0**p)
    for factor in (1.0, 1.000001, 1.001, 1.01, 1.1, 2.0, 5.0, 10.0):
        e = 2.0 * threshold_eV * factor
        if e_min <= e <= e_max:
            values.add(e)
    return sorted(v for v in values if e_min <= v <= e_max)


def moller_secondary_cdf(primary_eV: float, threshold_eV: float, secondary_eV: float) -> float:
    if primary_eV <= 2.0 * threshold_eV:
        return float("nan")
    tmax = 0.5 * primary_eV
    if secondary_eV <= threshold_eV:
        return 0.0
    if secondary_eV >= tmax:
        return 1.0
    total = moller_tail_bracket(primary_eV, threshold_eV / primary_eV)
    tail = moller_tail_bracket(primary_eV, secondary_eV / primary_eV)
    if total <= 0.0:
        return float("nan")
    return min(1.0, max(0.0, (total - tail) / total))


def invert_moller_cdf(primary_eV: float, threshold_eV: float, cdf_u: float) -> float:
    if cdf_u <= 0.0:
        return threshold_eV
    tmax = 0.5 * primary_eV
    if cdf_u >= 1.0:
        return tmax
    lo = threshold_eV
    hi = tmax
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        if moller_secondary_cdf(primary_eV, threshold_eV, mid) < cdf_u:
            lo = mid
        else:
            hi = mid
    return hi


def write_corrected_moller_tables() -> Path:
    grid = hard_moller_energy_grid(HARD_MOLLER_THRESHOLD_EV)
    write_csv(
        MC_TABLES / "electron_hard_moller_mfp_air.csv",
        ["energy_eV", "hard_moller_mfp_m"],
        [
            {
                "energy_eV": f"{energy:.10e}",
                "hard_moller_mfp_m": f"{hard_moller_mfp_m(energy, HARD_MOLLER_THRESHOLD_EV):.10e}",
            }
            for energy in grid
        ],
    )
    write_csv(
        MC_TABLES / "electron_hard_moller_energy_loss_air.csv",
        ["energy_eV", "hard_moller_energy_loss_eV_per_m"],
        [
            {
                "energy_eV": f"{energy:.10e}",
                "hard_moller_energy_loss_eV_per_m": f"{hard_moller_energy_loss_ev_per_m(energy, HARD_MOLLER_THRESHOLD_EV):.10e}",
            }
            for energy in grid
        ],
    )
    cdf_grid = [0.0, 0.02, 0.06, 0.12, 0.20, 0.32, 0.46, 0.62, 0.78, 0.90, 0.97, 0.995, 1.0]
    cdf_rows: list[dict[str, str]] = []
    for primary in [e for e in grid if e > 2.0 * HARD_MOLLER_THRESHOLD_EV * (1.0 + 1.0e-12)]:
        for cdf_u in cdf_grid:
            cdf_rows.append(
                {
                    "primary_energy_eV": f"{primary:.10e}",
                    "cdf_u": f"{cdf_u:.10e}",
                    "secondary_energy_eV": f"{invert_moller_cdf(primary, HARD_MOLLER_THRESHOLD_EV, cdf_u):.10e}",
                }
            )
    write_csv(
        MC_TABLES / "electron_moller_secondary_cdf_air.csv",
        ["primary_energy_eV", "cdf_u", "secondary_energy_eV"],
        cdf_rows,
    )

    # The v4 non-Moller builder subtracts hard-Moller loss on the ESTAR source
    # grid.  Generate that exact-grid auxiliary input rather than relying on a
    # lossy nearest-neighbor match or implicit interpolation.
    estar_rows = read_csv(SOURCE_DATA / "nist_estar_air.csv")
    exact_rows: list[dict[str, str]] = []
    for row in estar_rows:
        energy_eV = float(row["kinetic_energy_MeV"]) * 1.0e6
        exact_rows.append(
            {
                "energy_eV": f"{energy_eV:.12e}",
                "hard_moller_energy_loss_eV_per_m": f"{hard_moller_energy_loss_ev_per_m(energy_eV, HARD_MOLLER_THRESHOLD_EV):.12e}",
            }
        )
    exact_path = SOURCE_DATA / "electron_hard_moller_energy_loss_on_estar_grid_air.csv"
    write_csv(exact_path, ["energy_eV", "hard_moller_energy_loss_eV_per_m"], exact_rows)
    return exact_path


def import_generator_module() -> Any:
    path = Path(__file__).with_name("generate_v4_final_candidate_tables.py")
    spec = importlib.util.spec_from_file_location("gourbin_v4_non_moller_generator", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"could not import v4 generator: {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def table_entry(
    name: str,
    relpath: str,
    value_column: str,
    units: str,
    *,
    interpolation: str = "loglog_linear",
    table_kind: str | None = None,
    x_column: str | None = None,
    source_status: str = "source_anchored_final_candidate",
    runtime_role: str = "",
) -> dict[str, Any]:
    path = ROOT / relpath
    entry: dict[str, Any] = {
        "name": name,
        "path": relpath,
        "sha256": sha256_file(path),
        "units": units,
        "interpolation": interpolation,
        "extrapolation": "forbidden",
        "value_column": value_column,
        "primary_value_column": value_column,
        "source_status": source_status,
    }
    if table_kind:
        entry["table_kind"] = table_kind
    if x_column:
        entry["x_column"] = x_column
    if runtime_role:
        entry["runtime_role"] = runtime_role
    return entry


def update_process_status_for_corrected_hard_moller() -> None:
    path = MC_TABLES / "process_status.csv"
    rows = read_csv(path)
    for row in rows:
        if row.get("process") == "electron_effective_drag":
            row["status"] = "source_anchored_final_candidate_with_corrected_hard_moller_subtraction"
            row["minimum_runtime_requirement"] = (
                "subtract_explicit_hard_moller_loss; hard_moller_loss_supplied_true; "
                "keep_discrete_brems_out_of_continuous_drag"
            )
        elif row.get("process") == "electron_ion_pair_mfp":
            row["status"] = "source_anchored_final_candidate_with_restricted_collision_basis"
            row["minimum_runtime_requirement"] = "uses_same_restricted_collision_basis_as_drag"
    write_csv(
        path,
        ["process", "status", "artifact", "minimum_runtime_requirement"],
        rows,
    )


def read_process_status() -> dict[str, dict[str, str]]:
    path = MC_TABLES / "process_status.csv"
    with path.open("r", newline="", encoding="utf-8") as f:
        return {row["process"]: row for row in csv.DictReader(f)}


def write_repo_manifest() -> None:
    source_data = [
        {"path": f"source_data/{p.name}", "sha256": sha256_file(p)}
        for p in sorted(SOURCE_DATA.glob("*"))
        if p.is_file()
    ]
    runtime_model_tables = []
    for fname, status, role in [
        ("brems_photon_angle_model_air.csv", "runtime_sampler_final_ready", "geant4_tsai_brems_angle_contract"),
        ("compton_final_state_model_air.csv", "runtime_sampler_final_ready", "free_electron_kn_coupled_sampler_contract"),
        ("pair_final_state_model_air.csv", "runtime_sampler_final_ready", "runtime_correlated_pair_final_state_contract"),
        ("photoelectric_secondary_model_air.csv", "superseded_by_photoelectric_subshell_cdf_air", "legacy_contract_documentation_only_photoelectric_subshell_cdf_is_runtime_source"),
    ]:
        runtime_model_tables.append(
            {
                "name": fname[:-4],
                "path": f"mc_tables/{fname}",
                "sha256": sha256_file(MC_TABLES / fname),
                "source_status": status,
                "runtime_role": role,
            }
        )
    tables = [
        table_entry("electron_collision_loss_air", "mc_tables/electron_collision_loss_air.csv", "collision_loss_eV_per_m_stp", "eV/m", runtime_role="continuous_collision_source_anchor"),
        table_entry("electron_radiative_loss_air", "mc_tables/electron_radiative_loss_air.csv", "radiative_loss_total_eV_per_m_stp", "eV/m", runtime_role="radiative_stopping_anchor_do_not_double_count_discrete_brems"),
        table_entry("electron_effective_drag_air", "mc_tables/electron_total_effective_drag_air.csv", "collision_loss_restricted_eV_per_m_stp", "eV/m", runtime_role="restricted_continuous_collision_drag"),
        table_entry("electron_ion_pair_mfp_air", "mc_tables/electron_ion_pair_mfp_air.csv", "ion_pair_mfp_m_stp", "m", runtime_role="restricted_collision_ion_pair_spacing"),
        table_entry("electron_hard_moller_mfp_air", "mc_tables/electron_hard_moller_mfp_air.csv", "hard_moller_mfp_m", "m", source_status="corrected_moller_validated", runtime_role="explicit_hard_moller_event_mfp"),
        table_entry("electron_hard_moller_energy_loss_air", "mc_tables/electron_hard_moller_energy_loss_air.csv", "hard_moller_energy_loss_eV_per_m", "eV/m", source_status="corrected_moller_validated", runtime_role="explicit_hard_moller_expected_loss"),
        table_entry("electron_moller_secondary_cdf_air", "mc_tables/electron_moller_secondary_cdf_air.csv", "secondary_energy_eV", "eV", table_kind="conditional_cdf", source_status="corrected_moller_validated", runtime_role="explicit_hard_moller_secondary_energy_cdf"),
        table_entry("electron_transport_mfp_air", "mc_tables/electron_transport_mfp_air.csv", "transport_mfp_m_stp", "m", source_status="moliere_wentzel_runtime_transport_final_candidate", runtime_role="electron_charged_transport_first_moment_mfp"),
        table_entry("electron_wentzel_large_angle_mfp_air", "mc_tables/electron_wentzel_large_angle_mfp_air.csv", "large_angle_mfp_m_stp", "m", source_status="moliere_wentzel_runtime_transport_final_candidate", runtime_role="electron_wentzel_screened_large_angle_tail_mfp"),
        table_entry("electron_multiple_scattering_air", "mc_tables/electron_multiple_scattering_model_air.csv", "theta0_per_sqrt_m_no_log", "rad/sqrt(m)", source_status="moliere_wentzel_runtime_transport_final_candidate", runtime_role="schema4_multiple_scattering_audit_anchor"),
        table_entry("bremsstrahlung_mfp_air", "mc_tables/bremsstrahlung_mfp_air.csv", "brems_mfp_m_stp", "m", x_column="primary_energy_eV", runtime_role="seltzer_berger_discrete_brems_event_mfp"),
        table_entry("brems_photon_energy_cdf_air", "mc_tables/brems_photon_energy_cdf_air.csv", "photon_energy_eV", "eV", table_kind="conditional_cdf", runtime_role="seltzer_berger_discrete_brems_photon_energy_inverse_cdf"),
        table_entry("photon_interaction_mfp_air", "mc_tables/photon_interaction_mfp_air.csv", "charged_feedback_mfp_m_stp", "m", runtime_role="xcom_charged_feedback_photon_mfp"),
        table_entry("photon_channel_probabilities_air", "mc_tables/photon_channel_probabilities_air.csv", "p_compton_charged_feedback", "1", table_kind="channel_probabilities", runtime_role="xcom_charged_feedback_channel_probabilities"),
        table_entry("photoelectric_subshell_cdf_air", "mc_tables/photoelectric_subshell_cdf_air.csv", "binding_energy_eV", "conditional_probability", table_kind="photoelectric_subshell_cdf", source_status="photoelectric_shell_subshell_final_candidate", runtime_role="photoelectric_element_shell_binding_inverse_cdf"),
        table_entry("positron_collision_loss_air", "mc_tables/positron_collision_loss_air.csv", "positron_collision_loss_eV_per_m_stp", "eV/m", source_status="positron_bethe_bhabha_restricted_transport_final_candidate", runtime_role="positron_collision_stopping_anchor"),
        table_entry("positron_radiative_loss_air", "mc_tables/positron_radiative_loss_air.csv", "positron_radiative_loss_total_eV_per_m_stp", "eV/m", source_status="source_anchored_brems_equivalence_final_candidate", runtime_role="positron_radiative_stopping_anchor_do_not_double_count_discrete_brems"),
        table_entry("positron_effective_drag_air", "mc_tables/positron_effective_drag_air.csv", "positron_effective_drag_eV_per_m_stp", "eV/m", source_status="positron_bethe_bhabha_restricted_transport_final_candidate", runtime_role="restricted_continuous_positron_drag"),
        table_entry("positron_total_effective_drag_air", "mc_tables/positron_total_effective_drag_air.csv", "positron_effective_drag_eV_per_m_stp", "eV/m", source_status="positron_bethe_bhabha_restricted_transport_final_candidate", runtime_role="positron_drag_audit_with_bhabha_subtraction"),
        table_entry("positron_hard_bhabha_mfp_air", "mc_tables/positron_hard_bhabha_mfp_air.csv", "bhabha_hard_mfp_m_stp", "m", source_status="positron_bethe_bhabha_restricted_transport_final_candidate", runtime_role="explicit_hard_bhabha_secondary_event_mfp"),
        table_entry("positron_hard_bhabha_energy_loss_air", "mc_tables/positron_hard_bhabha_energy_loss_air.csv", "hard_bhabha_energy_loss_eV_per_m_stp", "eV/m", source_status="positron_bethe_bhabha_restricted_transport_final_candidate", runtime_role="explicit_hard_bhabha_energy_loss_subtracted_from_positron_drag"),
        table_entry("positron_hard_bhabha_secondary_cdf_air", "mc_tables/positron_hard_bhabha_secondary_cdf_air.csv", "secondary_energy_eV", "eV", table_kind="conditional_cdf", source_status="positron_bethe_bhabha_restricted_transport_final_candidate", runtime_role="explicit_hard_bhabha_secondary_energy_cdf"),
        table_entry("positron_bremsstrahlung_mfp_air", "mc_tables/positron_bremsstrahlung_mfp_air.csv", "positron_brems_mfp_m_stp", "m", source_status="positron_bremsstrahlung_final_candidate", runtime_role="source_anchored_discrete_positron_brems_mfp"),
        table_entry("positron_annihilation_mfp_air", "mc_tables/positron_annihilation_mfp_air.csv", "annihilation_mfp_m_stp", "m", x_column="kinetic_energy_eV", source_status="final_candidate_rate_plus_runtime_sampler", runtime_role="positron_in_flight_annihilation_event_mfp"),
        table_entry("positron_transport_mfp_air", "mc_tables/positron_transport_mfp_air.csv", "transport_mfp_m_stp", "m", source_status="moliere_wentzel_runtime_transport_final_candidate", runtime_role="positron_charged_transport_first_moment_mfp"),
        table_entry("positron_wentzel_large_angle_mfp_air", "mc_tables/positron_wentzel_large_angle_mfp_air.csv", "large_angle_mfp_m_stp", "m", source_status="moliere_wentzel_runtime_transport_final_candidate", runtime_role="positron_wentzel_screened_large_angle_tail_mfp"),
        table_entry("positron_multiple_scattering_air", "mc_tables/positron_multiple_scattering_model_air.csv", "theta0_per_sqrt_m_no_log", "rad/sqrt(m)", source_status="moliere_wentzel_runtime_transport_final_candidate", runtime_role="schema4_positron_multiple_scattering_audit_anchor"),
    ]
    manifest = {
        "schema_version": 4,
        "name": "gourbin_rrea_mc_pic_v4_full_transport",
        "table_class": "rrea_per_particle_mc_pic_v4_full_transport",
        "transport_model": "rrea_mc_pic_v4_full_transport",
        "table_variant": "moller_corrected_non_moller_source_anchored_scale80",
        "status": "final_candidate_runtime_contracts_passed",
        "physics_validation_status": "passed_final_candidate",
        "review_status": "v4_source_anchored_runtime_contracts_complete",
        "final_production_ready": True,
        "photon_feedback": "enabled",
        "positron_transport": "enabled",
        "reference_density_g_cm3": 0.00120479,
        "reference_density_kg_m3": 1.20479,
        "w_air_eV_per_ion_pair": W_AIR_EV,
        "hard_moller_model": "integrated_free_electron_moller_delta_ray",
        "hard_moller_secondary_threshold_eV": HARD_MOLLER_THRESHOLD_EV,
        "hard_moller_mfp_scale": 80.0,
        "hard_moller_mfp_scale_status": "current_best_calibrated_profiled_rrea",
        "electron_collision_loss_scale": 1.642,
        "electron_collision_loss_scale_status": "current_best_calibrated_profiled_rrea_peak_M_2p67_at_90kVpm",
        "hard_moller_loss_supplied": True,
        "density_scaling": {
            "stopping_eV_per_m_stp": "multiply by rho/rho0; density-effect recompute required for large high-energy density excursions",
            "mfp_m_stp": "divide by rho/rho0",
            "inverse_m_stp": "multiply by rho/rho0",
            "multiple_scattering": "step-dependent Moliere/Wentzel theta uses sqrt((rho/rho0)*step_m/lambda1_m_stp); old elastic proxy forbidden",
        },
        "photon_channel_policy": "charged_feedback_excludes_rayleigh_by_default; p_rayleigh_if_full_photon_transport is not included in charged-feedback sampling",
        "brems_photon_cutoff_fraction": 0.05,
        "runtime_contracts": {
            "runtime_contracts_enabled_by_default": True,
            "final_production_ready": True,
            "loader_may_load_for_validation": True,
            "final_transport_requires_gourbin_require_v4_final_physics_and_all_statuses_final": True,
            "coupled_compton_sampler": "free_electron_klein_nishina_implemented_or_bound_electron_equivalent_required",
            "brems_angle_sampler": "runtime_angle_sampler_implemented; old brems angle CDF forbidden",
            "pair_sampler": "runtime_correlated_bethe_heitler_tsai_pair_sampler_integrated; thresholds_and_triplet_recoil_bookkeeping_enforced",
            "photoelectric_sampler": "photoelectric_subshell_cdf_air_loaded; select_element_shell_subshell; subtract_binding_energy; deposit_relaxation_energy_locally",
            "positron_transport": "Bethe-Bhabha restricted collision, hard Bhabha explicit secondaries, discrete e+ brems, in-flight/at-rest two-gamma annihilation integrated",
            "positron_annihilation": "rate_table_present; runtime in-flight/at-rest annihilation implemented",
            "multiple_scattering": "Goudsmit-Saunderson/Moliere first-transport-moment core plus Wentzel screened large-angle tail; old elastic proxy forbidden",
        },
        "hard_constraints": {
            "do_not_use_old_proxy_cdfs": OLD_PROXY_FILES,
            "photon_energy_rate_yield_consistency_required": True,
            "xcom_edge_aware_interpolation_required": True,
            "old_independent_compton_pair_cdfs_forbidden_for_schema4": True,
            "photoelectric_constant_binding_proxy_forbidden": True,
            "photoelectric_shell_subshell_cdf_required_for_schema4": True,
            "old_positron_elastic_proxy_forbidden": True,
        },
        "source_data": source_data,
        "process_status": read_process_status(),
        "runtime_model_tables": runtime_model_tables,
        "tables": tables,
    }
    (ROOT / "manifest.rrea_mc_pic_v4_full_transport.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def write_inventory() -> None:
    files = []
    for p in sorted(ROOT.rglob("*")):
        if p.is_file() and p.name not in {"inventory.sha256.json", "SHA256SUMS.txt"}:
            files.append({"path": p.relative_to(ROOT).as_posix(), "sha256": sha256_file(p), "bytes": p.stat().st_size})
    (ROOT / "inventory.sha256.json").write_text(
        json.dumps({"schema_version": 1, "generated_by": "scripts/build_gourbin_v4_full_transport_tables.py", "files": files}, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    (ROOT / "SHA256SUMS.txt").write_text(
        "\n".join(f"{item['sha256']}  {item['path']}" for item in files) + "\n",
        encoding="utf-8",
    )


def main() -> int:
    generator = import_generator_module()
    MC_TABLES.mkdir(parents=True, exist_ok=True)
    VALIDATION.mkdir(parents=True, exist_ok=True)
    for p in MC_TABLES.glob("*.csv"):
        p.unlink()
    exact_hard_moller_loss = write_corrected_moller_tables()
    metadata = {
        "estar": generator.build_estar_tables(SOURCE_DATA, MC_TABLES, generator.read_hard_moller_loss(exact_hard_moller_loss)),
        "xcom": generator.build_xcom_tables(SOURCE_DATA, MC_TABLES),
        "photoelectric_subshells": generator.build_photoelectric_subshell_tables(SOURCE_DATA, MC_TABLES),
        "seltzer_berger_brems": generator.build_brems_tables(SOURCE_DATA, MC_TABLES, 0.05),
        "runtime_contracts": generator.build_runtime_contract_tables(SOURCE_DATA, MC_TABLES),
    }
    metadata["validation"] = generator.validate_outputs(MC_TABLES)
    generator.write_manifest(SOURCE_DATA, MC_TABLES, metadata)
    update_process_status_for_corrected_hard_moller()
    package_manifest = MC_TABLES / "manifest.v4_strict_final_candidate.json"
    if package_manifest.exists():
        package_manifest.unlink()
    write_repo_manifest()
    write_inventory()
    print(json.dumps({"status": "built", "manifest": str(ROOT / "manifest.rrea_mc_pic_v4_full_transport.json")}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
