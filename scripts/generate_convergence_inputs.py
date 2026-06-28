"""Generate opt-in convergence scan input decks for the tuned altitude case."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

from rrea_common import RreaCase, render_warpx_input, resolved_case, write_json


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "cases" / "convergence"


BASE_ALTITUDE_CASE = RreaCase(
    name="rrea_rho025_E112p8kVm_1km_tuned6lambda_dt0250m_100keV",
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
)


def convergence_cases() -> list[RreaCase]:
    return [
        replace(
            BASE_ALTITUDE_CASE,
            name="rrea_rho025_E112p8kVm_1km_tuned6lambda_dt0500m_100keV",
            target_step_m=0.5,
        ),
        BASE_ALTITUDE_CASE,
        replace(
            BASE_ALTITUDE_CASE,
            name="rrea_rho025_E112p8kVm_1km_tuned6lambda_dt0125m_100keV",
            target_step_m=0.125,
        ),
    ]


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    manifest = []
    for case in convergence_cases():
        info = resolved_case(case)
        info["input_file"] = f"cases/convergence/inputs_{case.name}_3d"
        manifest.append(info)
        (OUT / f"inputs_{case.name}_3d").write_text(
            render_warpx_input(case),
            encoding="utf-8",
        )
    write_json(OUT / "convergence_manifest.json", manifest)
    print(f"Wrote {len(manifest)} convergence input decks to {OUT}")


if __name__ == "__main__":
    main()
