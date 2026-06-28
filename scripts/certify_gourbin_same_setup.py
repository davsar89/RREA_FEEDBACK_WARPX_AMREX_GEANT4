"""Certify whether a WarpX input deck matches the Gourbin 2024 setup.

This is a pre-comparison gate. It does not decide whether the simulation
matches Gourbin/Celestin results; it decides whether a deck has the physical
setup and diagnostic capability needed before that comparison is meaningful.
"""

from __future__ import annotations

import argparse
import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CASE_MATRIX = ROOT / "cases" / "gourbin_2024" / "case_matrix.json"
DEFAULT_OUTPUT_DIR = ROOT / "results" / "gourbin_2024" / "same_setup_certification"
DEFAULT_SEED_SCHEDULE_MANIFEST = (
    ROOT / "cases" / "gourbin_2024" / "seed_schedules" / "seed_schedule_manifest.json"
)
ME_C2_EV = 510_998.95
N_AIR_STP_M3 = 2.5e25


@dataclass
class Check:
    check_id: str
    status: str
    expected: Any
    observed: Any
    note: str
    level: str = "required"


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def workspace_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def parse_bool(value: str | None) -> bool:
    if value is None:
        return False
    return value.strip().lower() in {"1", "true", "yes", "on"}


def parse_float_tokens(value: str | None) -> list[float]:
    if not value:
        return []
    values: list[float] = []
    for token in value.replace(",", " ").split():
        try:
            values.append(float(token))
        except ValueError:
            pass
    return values


def parse_warpx_inputs(path: Path) -> dict[str, str]:
    params: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        clean = line.split("#", 1)[0].strip()
        if not clean or "=" not in clean:
            continue
        key, value = clean.split("=", 1)
        params[key.strip()] = value.strip()
    return params


def rel_close(observed: float | None, expected: float, rel_tol: float) -> bool:
    if observed is None:
        return False
    return abs(observed - expected) <= rel_tol * max(abs(expected), 1.0)


def check(
    checks: list[Check],
    check_id: str,
    passed: bool,
    expected: Any,
    observed: Any,
    note: str,
    level: str = "required",
) -> None:
    checks.append(
        Check(
            check_id=check_id,
            status="pass" if passed else "fail",
            expected=expected,
            observed=observed,
            note=note,
            level=level,
        )
    )


def warn(
    checks: list[Check],
    check_id: str,
    expected: Any,
    observed: Any,
    note: str,
) -> None:
    checks.append(
        Check(
            check_id=check_id,
            status="warning",
            expected=expected,
            observed=observed,
            note=note,
            level="informational",
        )
    )


def kinetic_ev_from_u(u: float) -> float:
    return ME_C2_EV * (math.sqrt(1.0 + u * u) - 1.0)


def seed_energy_from_uz(params: dict[str, str], species: str = "electrons") -> float | None:
    uz = parse_float_tokens(params.get(f"{species}.multiple_particles_uz"))
    if not uz:
        return None
    energies = [kinetic_ev_from_u(value) for value in uz]
    return sum(energies) / len(energies)


def get_case(matrix: dict[str, Any], case_id: str | None) -> dict[str, Any] | None:
    if case_id is None:
        return None
    for case in matrix.get("cases", []):
        if case.get("case_id") == case_id:
            return case
    raise SystemExit(f"case_id {case_id!r} not found in case matrix")


def get_seed_schedule(
    seed_manifest: dict[str, Any] | None,
    case_id: str | None,
) -> dict[str, Any] | None:
    if not seed_manifest or not case_id:
        return None
    for case in seed_manifest.get("cases", []):
        if case.get("case_id") == case_id:
            return case
    return None


def active_field_diagnostics(params: dict[str, str]) -> dict[str, str]:
    fields = {
        key: value for key, value in params.items() if key.endswith(".fields_to_plot")
    }
    return {
        key: value
        for key, value in fields.items()
        if value.strip().lower() not in {"", "none"}
    }


def certify(
    input_file: Path,
    matrix: dict[str, Any],
    case_id: str | None,
    seed_manifest: dict[str, Any] | None = None,
) -> dict[str, Any]:
    params = parse_warpx_inputs(input_file)
    config = matrix["paper_config"]
    case = get_case(matrix, case_id)
    seed_schedule = get_seed_schedule(seed_manifest, case_id)
    checks: list[Check] = []

    check(
        checks,
        "input_file_parsed",
        bool(params),
        "non-empty WarpX input parameter file",
        f"{len(params)} parameters",
        "The certification can only inspect key=value WarpX parameters.",
    )

    geometry_dims = params.get("geometry.dims", "")
    check(
        checks,
        "geometry_rz_axisymmetric",
        geometry_dims.strip().lower() == "rz",
        "geometry.dims = RZ",
        geometry_dims,
        "The paper setup is axisymmetric cylindrical RZ, not a small 3D slab.",
    )

    prob_lo = parse_float_tokens(params.get("geometry.prob_lo"))
    prob_hi = parse_float_tokens(params.get("geometry.prob_hi"))
    extent = [hi - lo for lo, hi in zip(prob_lo, prob_hi)] if len(prob_lo) == len(prob_hi) else []
    rz_bounds_ok = (
        len(prob_lo) == 2
        and len(prob_hi) == 2
        and rel_close(prob_lo[0], 0.0, 1.0e-9)
        and rel_close(prob_lo[1], 0.0, 1.0e-9)
        and rel_close(prob_hi[0], float(config["domain_radius_m"]), 1.0e-6)
        and rel_close(prob_hi[1], float(config["domain_height_m"]), 1.0e-6)
    )
    check(
        checks,
        "rz_domain_bounds",
        rz_bounds_ok,
        {
            "prob_lo": [0.0, 0.0],
            "prob_hi": [config["domain_radius_m"], config["domain_height_m"]],
        },
        {"prob_lo": prob_lo, "prob_hi": prob_hi, "extent": extent},
        "RZ coordinates should be r,z with the full paper radius and height.",
    )

    rho = None
    if "my_constants.rho_air_stp_ratio" in params:
        rho_values = parse_float_tokens(params["my_constants.rho_air_stp_ratio"])
        rho = rho_values[0] if rho_values else None
    if rho is None and "e_air.background_density" in params:
        density = parse_float_tokens(params["e_air.background_density"])
        rho = density[0] / N_AIR_STP_M3 if density else None
    check(
        checks,
        "density_ratio_eta",
        rel_close(rho, float(config["eta"]), 1.0e-6),
        config["eta"],
        rho,
        "The local target uses 0.25 STP air density at about 12 km altitude.",
    )
    warn(
        checks,
        "altitude_metadata",
        config["altitude_m"],
        params.get("my_constants.altitude_m", "not declared"),
        "Altitude is not a WarpX physics parameter here; declare it as metadata for traceability.",
    )

    e_expected = float(config["electric_field_v_per_m"])
    e_constant = parse_float_tokens(params.get("particles.E_external_particle"))
    ez_constant = abs(e_constant[2]) if len(e_constant) >= 3 else None
    parser_functions = " ".join(
        value
        for key, value in params.items()
        if "_external_particle_function" in key
        or "_external_grid_function" in key
        or "external_field_function" in key
    )
    finite_zone_declared = (
        "400" in parser_functions
        or "acceleration_z_max" in parser_functions
        or "z_acc" in parser_functions.lower()
    )
    field_strength_ok = rel_close(ez_constant, e_expected, 1.0e-6) or str(
        int(round(e_expected))
    ) in parser_functions
    check(
        checks,
        "initial_field_strength",
        field_strength_ok,
        f"|Ez| = {e_expected:g} V/m in acceleration zone",
        {"constant_E": e_constant, "parser_functions": parser_functions[:240]},
        "For eta=0.25 the paper field is 400 kV/m in the acceleration region.",
    )
    check(
        checks,
        "finite_acceleration_zone",
        finite_zone_declared,
        "field applies only for 0 <= z <= 400 m and is initially zero above",
        {
            "constant_external_particle_field": e_constant,
            "parser_functions": parser_functions[:240],
        },
        "A uniform whole-domain particle field is not the paper setup.",
    )

    schedule_path = (
        ROOT / str(seed_schedule.get("schedule_path", ""))
        if seed_schedule
        and not Path(str(seed_schedule.get("schedule_path", ""))).is_absolute()
        else Path(str(seed_schedule.get("schedule_path", "")))
        if seed_schedule
        else None
    )
    seed_schedule_weight = (
        float(seed_schedule["seed_macro_particle_weight"])
        if seed_schedule and "seed_macro_particle_weight" in seed_schedule
        else None
    )
    seed_schedule_energy = (
        float(seed_schedule["seed_energy_eV"])
        if seed_schedule and "seed_energy_eV" in seed_schedule
        else None
    )
    seed_schedule_macro_particles = (
        int(seed_schedule["seed_macro_particles"])
        if seed_schedule and "seed_macro_particles" in seed_schedule
        else None
    )
    seed_schedule_ok = False
    if case and seed_schedule:
        expected_weight = float(case["seed_macro_particle_weight"])
        expected_physical = float(case["injected_physical_electrons_at_final_time"])
        seed_schedule_ok = (
            seed_schedule.get("case_id") == case_id
            and schedule_path is not None
            and schedule_path.exists()
            and seed_schedule_macro_particles
            == int(case["expected_seed_macro_particles_at_final_time"])
            and rel_close(seed_schedule_weight, expected_weight, 1.0e-6)
            and rel_close(seed_schedule_energy, float(config["seed_energy_eV"]), 5.0e-3)
            and rel_close(
                float(seed_schedule.get("represented_physical_electrons", math.nan)),
                expected_physical,
                1.0e-12,
            )
            and float(seed_schedule.get("max_sampled_source_radius_m", math.inf))
            <= float(config["seed_radius_m"])
        )
    check(
        checks,
        "weighted_seed_schedule_available",
        seed_schedule_ok,
        {
            "case_id": case_id,
            "rows": case.get("expected_seed_macro_particles_at_final_time") if case else None,
            "source_radius_m": config["seed_radius_m"],
            "seed_energy_eV": config["seed_energy_eV"],
        },
        {
            "manifest_present": bool(seed_manifest),
            "schedule_path": workspace_path(schedule_path) if schedule_path else None,
            "schedule_exists": schedule_path.exists() if schedule_path else False,
            "seed_macro_particles": seed_schedule_macro_particles,
            "seed_weight": seed_schedule_weight,
            "seed_energy_eV": seed_schedule_energy,
            "max_sampled_source_radius_m": (
                seed_schedule.get("max_sampled_source_radius_m") if seed_schedule else None
            ),
        },
        "The paper-rate source must be a deterministic weighted macro-particle schedule fixed before comparison.",
    )

    seed_energy = seed_energy_from_uz(params)
    effective_seed_energy = seed_energy if seed_energy is not None else seed_schedule_energy
    check(
        checks,
        "seed_energy_1mev",
        rel_close(effective_seed_energy, float(config["seed_energy_eV"]), 5.0e-3),
        config["seed_energy_eV"],
        {
            "input_uz_energy_eV": seed_energy,
            "schedule_energy_eV": seed_schedule_energy,
        },
        "The paper source injects 1 MeV electrons.",
    )

    schedule_region_ok = (
        seed_schedule is not None
        and seed_schedule.get("direction_model") == "field_aligned_positive_z"
        and float(seed_schedule.get("source_radius_limit_m", math.inf))
        == float(config["seed_radius_m"])
        and float(seed_schedule.get("max_sampled_source_radius_m", math.inf))
        <= float(config["seed_radius_m"])
        and float(seed_schedule.get("max_sampled_z_m", math.inf))
        <= float(config["seed_radius_m"])
        and float(seed_schedule.get("max_sampled_r_m", math.inf))
        <= float(config["seed_radius_m"])
    )
    input_source_region = " ".join(
        value
        for key, value in params.items()
        if "source" in key.lower()
        or "injection" in key.lower()
        or "particle" in key.lower()
    )
    input_region_ok = (
        "42" in input_source_region
        and (
            "hemisphere" in input_source_region.lower()
            or "source_radius" in input_source_region.lower()
        )
    )
    check(
        checks,
        "seed_region_hemisphere_42m",
        schedule_region_ok or input_region_ok,
        "uniform weighted source in lower-origin hemisphere of radius 42 m",
        {
            "schedule_region_ok": schedule_region_ok,
            "input_source_region_excerpt": input_source_region[:240],
            "schedule_source_radius_limit_m": (
                seed_schedule.get("source_radius_limit_m") if seed_schedule else None
            ),
            "schedule_max_r_m": seed_schedule.get("max_sampled_r_m") if seed_schedule else None,
            "schedule_max_z_m": seed_schedule.get("max_sampled_z_m") if seed_schedule else None,
        },
        "The source region is part of the physical setup and must not be adjusted after seeing outputs.",
    )

    injection_style = params.get("electrons.injection_style", "")
    source_metadata_rate = parse_float_tokens(params.get("my_constants.injection_rate_per_s"))
    continuous_source = (
        bool(source_metadata_rate)
        or injection_style.lower() not in {"", "none", "multipleparticles"}
        or seed_schedule_ok
    )
    check(
        checks,
        "continuous_weighted_seed_source",
        continuous_source,
        "continuous weighted source with per-rate physical injection rate",
        {
            "electrons.injection_style": injection_style,
            "my_constants.injection_rate_per_s": source_metadata_rate,
            "weighted_seed_schedule_ok": seed_schedule_ok,
        },
        "Static initial particles are not equivalent to the paper injection-rate scan.",
    )

    seed_weights = parse_float_tokens(params.get("electrons.multiple_particles_weight"))
    if case and seed_weights:
        expected_weight = float(case["seed_macro_particle_weight"])
        observed_weight = sum(seed_weights) / len(seed_weights)
        weight_ok = rel_close(observed_weight, expected_weight, 1.0e-6)
        expected = expected_weight
    elif case and seed_schedule_weight is not None:
        observed_weight = seed_schedule_weight
        expected = float(case["seed_macro_particle_weight"])
        weight_ok = rel_close(observed_weight, expected, 1.0e-6)
    elif case:
        observed_weight = None
        expected = float(case["seed_macro_particle_weight"])
        weight_ok = False
    else:
        observed_weight = sum(seed_weights) / len(seed_weights) if seed_weights else None
        expected = "select --case-id to check rate-specific seed weight"
        weight_ok = bool(seed_weights)
    check(
        checks,
        "seed_macro_particle_weight",
        weight_ok,
        expected,
        observed_weight,
        "Paper-scale comparisons require physical seed counts carried by macro-particle weights.",
    )

    maxwell_solver = params.get("algo.maxwell_solver", "")
    has_solver = bool(maxwell_solver) and maxwell_solver.strip().lower() != "none"
    check(
        checks,
        "field_solver_enabled",
        has_solver,
        "algo.maxwell_solver is an active field solver",
        maxwell_solver,
        "A fixed particle-only external field cannot self-quench.",
    )

    species = params.get("particles.species_names", "").split()
    deposition = {
        name: not parse_bool(params.get(f"{name}.do_not_deposit")) for name in species
    }
    depositing = [name for name, deposits in deposition.items() if deposits]
    check(
        checks,
        "weighted_deposition_enabled",
        bool(depositing),
        "at least electron/ion charge-current deposition enabled",
        deposition,
        "Field collapse must come from weighted charge/current or conductivity feedback.",
    )

    active_fields = active_field_diagnostics(params)
    check(
        checks,
        "field_diagnostics_enabled",
        bool(active_fields),
        "grid field diagnostics include E-field components",
        active_fields,
        "Field collapse cannot be verified if fields are not written.",
    )

    low_energy_declared = any(
        "low_energy" in key.lower() or "fluid" in key.lower() or "conductivity" in key.lower()
        for key in params
    )
    check(
        checks,
        "low_energy_density_feedback_declared",
        low_energy_declared,
        "<1 keV electron density/fluid coupled to conductivity",
        "declared" if low_energy_declared else "not declared",
        "Gourbin self-quenching is controlled by weighted sub-keV electron density.",
    )

    photon_declared = any("photon" in name.lower() for name in species)
    check(
        checks,
        "photon_species_declared",
        photon_declared,
        "weighted photon macro-particle species with diagnostics",
        species,
        "Figure 3/4 photon effects cannot be assessed without photons.",
        level="full_assessment",
    )

    setup_required = {
        "geometry_rz_axisymmetric",
        "rz_domain_bounds",
        "density_ratio_eta",
        "initial_field_strength",
        "finite_acceleration_zone",
        "weighted_seed_schedule_available",
        "seed_energy_1mev",
        "seed_region_hemisphere_42m",
        "continuous_weighted_seed_source",
        "seed_macro_particle_weight",
    }
    self_quench_required = setup_required | {
        "field_solver_enabled",
        "weighted_deposition_enabled",
        "field_diagnostics_enabled",
        "low_energy_density_feedback_declared",
    }
    full_required = self_quench_required | {"photon_species_declared"}

    status_by_id = {item.check_id: item.status for item in checks}

    def all_pass(ids: set[str]) -> bool:
        return all(status_by_id.get(check_id) == "pass" for check_id in ids)

    failed_required = [
        item.check_id for item in checks if item.status == "fail" and item.level == "required"
    ]
    summary = {
        "input_file": workspace_path(input_file),
        "case_id": case_id or "",
        "seed_schedule_manifest": (
            workspace_path(Path(seed_manifest.get("manifest_path", "")))
            if seed_manifest and seed_manifest.get("manifest_path")
            else ""
        ),
        "seed_schedule_path": (
            workspace_path(schedule_path) if schedule_path else ""
        ),
        "geometry_and_source_setup_ok": all_pass(setup_required),
        "self_quenching_assessment_ready": all_pass(self_quench_required),
        "full_electron_photon_assessment_ready": all_pass(full_required),
        "failed_required_checks": failed_required,
        "warning_checks": [item.check_id for item in checks if item.status == "warning"],
        "checks": [asdict(item) for item in checks],
    }
    return summary


def make_markdown(summary: dict[str, Any]) -> str:
    lines = [
        "# Gourbin Same-Setup Certification",
        "",
        f"- Input file: `{summary['input_file']}`.",
        f"- Case id: `{summary.get('case_id') or 'not rate-specific'}`.",
        f"- Geometry/source setup OK: `{summary['geometry_and_source_setup_ok']}`.",
        f"- Self-quenching assessment ready: `{summary['self_quenching_assessment_ready']}`.",
        f"- Full electron/photon assessment ready: `{summary['full_electron_photon_assessment_ready']}`.",
        "",
        "## Failed Required Checks",
        "",
    ]
    failed = summary["failed_required_checks"]
    lines.extend([f"- `{item}`" for item in failed] if failed else ["- none"])
    lines.extend(
        [
            "",
            "## Check Table",
            "",
            "| Check | Status | Expected | Observed | Note |",
            "| --- | --- | --- | --- | --- |",
        ]
    )
    for item in summary["checks"]:
        expected = json.dumps(item["expected"], ensure_ascii=True)
        observed = json.dumps(item["observed"], ensure_ascii=True)
        lines.append(
            f"| `{item['check_id']}` | `{item['status']}` | "
            f"`{expected}` | `{observed}` | {item['note']} |"
        )
    lines.append("")
    return "\n".join(lines)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_file", type=Path)
    parser.add_argument("--case-matrix", type=Path, default=DEFAULT_CASE_MATRIX)
    parser.add_argument("--case-id", default=None)
    parser.add_argument(
        "--seed-schedule-manifest",
        type=Path,
        default=None,
        help="Optional weighted seed schedule manifest for rate-specific source certification.",
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--label", default=None)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    matrix = load_json(args.case_matrix)
    seed_manifest = (
        load_json(args.seed_schedule_manifest)
        if args.seed_schedule_manifest and args.seed_schedule_manifest.exists()
        else None
    )
    if seed_manifest is not None:
        seed_manifest["manifest_path"] = workspace_path(args.seed_schedule_manifest)
    summary = certify(args.input_file, matrix, args.case_id, seed_manifest)
    label = args.label or args.input_file.name
    safe_label = "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in label)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / f"{safe_label}.json"
    md_path = args.output_dir / f"{safe_label}.md"
    json_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    md_path.write_text(make_markdown(summary), encoding="utf-8")
    print(f"Wrote {json_path}")
    print(f"Wrote {md_path}")
    if not summary["self_quenching_assessment_ready"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
