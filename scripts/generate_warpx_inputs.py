"""Generate six-avalanche-length WarpX RREA input decks."""

from __future__ import annotations

from pathlib import Path

from rrea_common import default_cases, render_warpx_input, resolved_case, write_json


ROOT = Path(__file__).resolve().parents[1]
CASES_DIR = ROOT / "cases"
VALIDATION_DIR = ROOT / "validation"


def main() -> None:
    CASES_DIR.mkdir(exist_ok=True)
    VALIDATION_DIR.mkdir(exist_ok=True)

    manifest = []
    for case in default_cases():
        info = resolved_case(case)
        info["input_file"] = f"cases/inputs_{case.name}_3d"
        manifest.append(info)
        (CASES_DIR / f"inputs_{case.name}_3d").write_text(
            render_warpx_input(case),
            encoding="utf-8",
        )

    reference_case = default_cases()[0]
    (VALIDATION_DIR / "inputs_no_collisions_E0800kVm_6lambda_100keV_3d").write_text(
        render_warpx_input(
            reference_case,
            collisions=False,
            label="no-collisions analytic acceleration check",
        ),
        encoding="utf-8",
    )
    (VALIDATION_DIR / "inputs_no_field_E0800kVm_6lambda_100keV_3d").write_text(
        render_warpx_input(
            reference_case,
            collisions=True,
            efield_scale=0.0,
            label="collisions with no applied field stopping/range check",
        ),
        encoding="utf-8",
    )

    write_json(CASES_DIR / "case_manifest.json", manifest)
    print(f"Wrote {len(manifest)} production input decks to {CASES_DIR}")
    print(f"Wrote validation decks to {VALIDATION_DIR}")


if __name__ == "__main__":
    main()
