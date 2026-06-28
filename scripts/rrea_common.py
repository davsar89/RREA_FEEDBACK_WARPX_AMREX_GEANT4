"""Shared helpers for the WarpX RREA demonstrator project.

The sizing formula used here is the common sea-level RREA estimate

    lambda = 7300 kV / (E - 276 kV/m * density_ratio)

with E in kV/m and lambda in meters. It is a design estimate for choosing
domain lengths, not a validation result for the simplified MCC physics.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
import json
import math
from pathlib import Path
from typing import Iterable


ME_C2_EV = 510_998.95
CLIGHT = 299_792_458.0


@dataclass(frozen=True)
class RreaCase:
    name: str
    efield_v_per_m: float
    seed_energy_ev: float = 100_000.0
    seed_count: int = 200
    seed_weight: float = 1.0
    density_ratio: float = 1.0
    avalanche_lengths: float = 6.0
    domain_length_m: float | None = None
    target_dz_m: float = 0.125
    target_step_m: float = 0.025
    time_safety_factor: float = 1.25
    x_half_width_m: float = 0.05
    y_half_width_m: float = 0.05
    seed_radius_m: float = 0.004
    seed_z_m: float = 0.01
    elastic_cross_section: str = "cross_sections/e_air_elastic.dat"
    ionization_cross_section: str = "cross_sections/e_air_ionization.dat"


def gamma_from_kinetic_ev(kinetic_ev: float) -> float:
    return 1.0 + kinetic_ev / ME_C2_EV


def normalized_u_from_kinetic_ev(kinetic_ev: float) -> float:
    gamma = gamma_from_kinetic_ev(kinetic_ev)
    return math.sqrt(max(gamma * gamma - 1.0, 0.0))


def kinetic_ev_from_u(ux: float, uy: float, uz: float) -> float:
    return ME_C2_EV * (math.sqrt(1.0 + ux * ux + uy * uy + uz * uz) - 1.0)


def avalanche_length_m(
    efield_v_per_m: float,
    density_ratio: float = 1.0,
    threshold_kv_per_m: float = 276.0,
    numerator_kv: float = 7300.0,
) -> float:
    efield_kv_per_m = abs(efield_v_per_m) / 1000.0
    effective_threshold = threshold_kv_per_m * density_ratio
    if efield_kv_per_m <= effective_threshold:
        raise ValueError(
            "RREA length estimate is undefined below threshold: "
            f"E={efield_kv_per_m:g} kV/m <= {effective_threshold:g} kV/m"
        )
    return numerator_kv / (efield_kv_per_m - effective_threshold)


def resolved_case(case: RreaCase) -> dict:
    lam = avalanche_length_m(case.efield_v_per_m, case.density_ratio)
    length = case.domain_length_m or case.avalanche_lengths * lam
    ncell_z = int(math.ceil(length / case.target_dz_m / 8.0) * 8)
    dz = length / ncell_z
    stop_time = case.time_safety_factor * length / CLIGHT
    max_step = max(
        2000,
        int(math.ceil(stop_time / (case.target_step_m / CLIGHT) / 20.0) * 20),
    )
    dt = stop_time / max_step
    diag_interval = max(20, int(math.ceil(max_step / 60.0 / 10.0) * 10))
    data = asdict(case)
    data.update(
        avalanche_length_m=lam,
        domain_length_m=length,
        realized_avalanche_lengths=length / lam,
        ncell_x=8,
        ncell_y=8,
        ncell_z=ncell_z,
        dz_m=dz,
        stop_time_s=stop_time,
        max_step=max_step,
        dt_s=dt,
        diag_interval=diag_interval,
        background_density_m3=2.5e25 * case.density_ratio,
        seed_u=normalized_u_from_kinetic_ev(case.seed_energy_ev),
        efield_sign_convention="Ez is negative so electrons accelerate toward +z",
    )
    return data


def default_cases() -> list[RreaCase]:
    return [
        RreaCase(
            name="rrea_E0800kVm_6lambda_100keV",
            efield_v_per_m=8.0e5,
            seed_count=10,
            x_half_width_m=5.0,
            y_half_width_m=5.0,
        ),
        RreaCase(
            name="rrea_E1000kVm_6lambda_100keV",
            efield_v_per_m=1.0e6,
            seed_count=10,
            x_half_width_m=5.0,
            y_half_width_m=5.0,
        ),
        RreaCase(
            name="rrea_E1500kVm_6lambda_100keV",
            efield_v_per_m=1.5e6,
            seed_count=10,
            x_half_width_m=5.0,
            y_half_width_m=5.0,
        ),
        RreaCase(
            name="rrea_E0800kVm_128m_benchmark_100keV",
            efield_v_per_m=8.0e5,
            domain_length_m=128.0,
            x_half_width_m=5.0,
            y_half_width_m=5.0,
        ),
        RreaCase(
            name="rrea_rho025_E112p8kVm_1km_tuned6lambda_100keV",
            efield_v_per_m=112_800.0,
            seed_count=10,
            density_ratio=0.25,
            domain_length_m=1000.0,
            target_dz_m=1.0,
            target_step_m=0.25,
            time_safety_factor=1.15,
            x_half_width_m=50.0,
            y_half_width_m=50.0,
            ionization_cross_section="cross_sections/e_air_ionization_rho025_1km_s025.dat",
        ),
    ]


def fibonacci_disk_points(count: int, radius: float) -> tuple[list[float], list[float]]:
    if count <= 0:
        return [], []
    golden_angle = math.pi * (3.0 - math.sqrt(5.0))
    xs: list[float] = []
    ys: list[float] = []
    for i in range(count):
        r = radius * math.sqrt((i + 0.5) / count)
        theta = i * golden_angle
        xs.append(r * math.cos(theta))
        ys.append(r * math.sin(theta))
    return xs, ys


def fmt_float(value: float) -> str:
    if value == 0.0:
        return "0.0"
    return f"{value:.10g}"


def fmt_list(values: Iterable[float]) -> str:
    return " ".join(fmt_float(v) for v in values)


def render_warpx_input(
    case: RreaCase,
    *,
    collisions: bool = True,
    efield_scale: float = 1.0,
    label: str | None = None,
) -> str:
    r = resolved_case(case)
    xs, ys = fibonacci_disk_points(case.seed_count, case.seed_radius_m)
    z0 = min(case.seed_z_m, 0.001 * r["domain_length_m"])
    zs = [z0 for _ in range(case.seed_count)]
    zeros = [0.0 for _ in range(case.seed_count)]
    uz = [r["seed_u"] for _ in range(case.seed_count)]
    weights = [case.seed_weight for _ in range(case.seed_count)]
    efield = r["efield_v_per_m"] * efield_scale
    collision_names = "e_air" if collisions else ""
    particle_pusher = "boris" if collisions else "higuera"
    diag_interval = r["diag_interval"]
    title = label or case.name

    lines = [
        f"# {title}",
        "# Generated by scripts/generate_warpx_inputs.py.",
        "# This is a Stage A demonstrator deck, not validated RREA transport.",
        "",
        "authors = \"Codex RREA demonstrator\"",
        "",
        "my_constants.E0 = " + fmt_float(abs(efield)),
        "my_constants.zmax = " + fmt_float(r["domain_length_m"]),
        "my_constants.t_stop = " + fmt_float(r["stop_time_s"]),
        "my_constants.dt_const = " + fmt_float(r["dt_s"]),
        "my_constants.n_steps = " + str(r["max_step"]),
        "my_constants.rho_air_stp_ratio = " + fmt_float(r["density_ratio"]),
        "",
        "max_step = n_steps",
        "stop_time = t_stop",
        "warpx.const_dt = dt_const",
        "warpx.verbose = 0",
        "amr.max_level = 0",
        "",
        "# Small transverse box, long z slab.",
        "geometry.dims = 3",
        f"amr.n_cell = {r['ncell_x']} {r['ncell_y']} {r['ncell_z']}",
        "geometry.prob_lo = "
        + fmt_list([-case.x_half_width_m, -case.y_half_width_m, 0.0]),
        "geometry.prob_hi = "
        + fmt_list([case.x_half_width_m, case.y_half_width_m, r["domain_length_m"]]),
        "",
        "boundary.field_lo = none none none",
        "boundary.field_hi = none none none",
        "boundary.particle_lo = absorbing absorbing absorbing",
        "boundary.particle_hi = absorbing absorbing absorbing",
        "",
        "algo.maxwell_solver = none",
        "algo.particle_pusher = " + particle_pusher,
        "algo.particle_shape = 1",
        "",
        "# Negative Ez accelerates electrons toward +z.",
        "particles.E_ext_particle_init_style = constant",
        "particles.E_external_particle = 0.0 0.0 -" + fmt_float(abs(efield)),
        "# The uniform external field applies throughout the full simulation box.",
        "",
        "particles.species_names = electrons air_ions",
        "",
        "electrons.species_type = electron",
        "electrons.initialize_self_fields = 0",
        "electrons.do_not_deposit = 1",
        "# Each row below is a macro-electron; w is the represented real-electron count.",
        "electrons.injection_style = MultipleParticles",
        "electrons.multiple_particles_pos_x = " + fmt_list(xs),
        "electrons.multiple_particles_pos_y = " + fmt_list(ys),
        "electrons.multiple_particles_pos_z = " + fmt_list(zs),
        "electrons.multiple_particles_ux = " + fmt_list(zeros),
        "electrons.multiple_particles_uy = " + fmt_list(zeros),
        "electrons.multiple_particles_uz = " + fmt_list(uz),
        "electrons.multiple_particles_weight = " + fmt_list(weights),
        "electrons.save_particles_at_zhi = 1",
        "",
        "# Effective dry-air ion bookkeeping species.",
        "air_ions.charge = q_e",
        "air_ions.mass = 4.81e-26",
        "air_ions.injection_style = none",
        "air_ions.initialize_self_fields = 0",
        "air_ions.do_not_deposit = 1",
    ]

    if collisions:
        lines.extend(
            [
                "",
                "collisions.collision_names = " + collision_names,
                "e_air.type = background_mcc",
                "e_air.species = electrons",
                "e_air.background_density = " + fmt_float(r["background_density_m3"]),
                "e_air.background_temperature = 293.15",
                "e_air.background_mass = 4.81e-26",
                "e_air.scattering_processes = elastic ionization",
                "e_air.elastic_cross_section = " + r["elastic_cross_section"],
                "e_air.ionization_cross_section = " + r["ionization_cross_section"],
                "e_air.ionization_energy = 34.0",
                "e_air.ionization_species = air_ions",
            ]
        )
    else:
        lines.extend(["", "# Collisions intentionally disabled for validation."])

    lines.extend(
        [
            "",
            "diagnostics.diags_names = diag0 diag1 screen",
            "",
            "diag0.diag_type = Full",
            "diag0.format = openpmd",
            "diag0.fields_to_plot = none",
            "diag0.intervals = 0:0",
            "diag0.dump_last_timestep = 0",
            "diag0.write_species = 1",
            "diag0.species = electrons air_ions",
            "",
            "diag1.diag_type = Full",
            "diag1.format = openpmd",
            "diag1.fields_to_plot = none",
            f"diag1.intervals = {diag_interval}",
            "diag1.dump_last_timestep = 1",
            "diag1.write_species = 1",
            "diag1.species = electrons air_ions",
            "diag1.electrons.variables = x y z ux uy uz w",
            "diag1.air_ions.variables = x y z ux uy uz w",
            "",
            "screen.diag_type = BoundaryScraping",
            "screen.format = openpmd",
            f"screen.intervals = {diag_interval}",
            "screen.dump_last_timestep = 1",
            "",
        ]
    )
    return "\n".join(lines)


def write_json(path: Path, data: object) -> None:
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
