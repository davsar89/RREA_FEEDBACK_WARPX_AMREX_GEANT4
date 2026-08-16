#!/usr/bin/env python3
"""Generate the authenticated low-energy electron closure bundle.

Builds rrea_fluid_closure/dry_air_de_urquijo_2024_v1/ from the single
committed transcription of de Urquijo et al., J. Phys. D 57, 125205 (2024)
(dry-air Tables 2 and 5) in scripts/verify_fluid_closure_anchors.py.  The
bundle is the engine-facing data product for the field-dependent closure
models (en_table_flux_v1 / en_table_attachment_v1):

    electron_flux_mobility_and_attachment.csv   derived coefficient table
    source_transcription.json                   printed-unit rows + provenance
    manifest.json                               schema, scope, policies,
                                                artifact SHA-256 digests

Output is byte-deterministic, so regeneration is the integrity test
(scripts/test_rrea_fluid_closure_bundle.py) and the committed bytes are the
release.  The engine re-hashes the manifest and the CSV against the digest
pinned in its inputs on every run, following the frozen transport-bundle
pattern.

Scope and policy, deliberately explicit:

- Dry air, room temperature (293-300 K).  Not a storm-atmosphere closure.
- Certified range 3-30 Td, the paper's three-body attachment region.
- two_body_frequency_ref_s is 0 by the declared scope of this data product
  (two-body attachment takes over above ~35-40 Td, outside the range); it is
  not a claim that two-body attachment never exists.
- BELOW 3 Td the model HOLDS the 3 Td node -- named in the model_id, counted
  by the engine, never silent.  The production geometry guarantees below-range
  states (the radial taper and quiet domain carry E ~ 0), so a strict
  abort-below policy cannot run at all; holding the lowest measured node is
  the declared v1 choice and a below-3-Td extension is a separate model.
- ABOVE 30 Td evaluation is forbidden: the engine must abort, not clamp.
- The raw low-field attachment nodes (3.3-4.5 Td) are nonmonotonic as
  printed; raw-node piecewise log-linear interpolation preserves them.  A
  smoothed fit would be a different model with its own identifier.
- The uncertainty columns are the paper's broad reported ranges (~1.5% W_F,
  ~10% dry-air eta/N^2), carried as placeholders for the envelope campaign;
  they are not a point-by-point uncertainty model.

Usage:
    python scripts/generate_rrea_fluid_closure_bundle.py [--check]

--check regenerates into a scratch directory and fails if any byte differs
from the committed bundle.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from verify_fluid_closure_anchors import (  # noqa: E402
    DE_URQUIJO_DRY_AIR,
    derived_coefficients,
)

REPO = Path(__file__).resolve().parent.parent
BUNDLE_DIR = REPO / "rrea_fluid_closure" / "dry_air_de_urquijo_2024_v1"
MODEL_ID = "dry_air_de_urquijo_2024_flux_attachment_hold_below_3td_v1"
CSV_NAME = "electron_flux_mobility_and_attachment.csv"
TRANSCRIPTION_NAME = "source_transcription.json"
MANIFEST_NAME = "manifest.json"
N0_M3 = 2.6868e25
CSV_COLUMNS = (
    "en_td",
    "flux_drift_velocity_m_per_s",
    "reduced_flux_mobility_ref_m2_per_v_s",
    "eta_over_n2_cm5",
    "three_body_rate_cm6_per_s",
    "three_body_frequency_ref_s",
    "two_body_frequency_ref_s",
    "relative_uncertainty_mobility",
    "relative_uncertainty_three_body",
    "source_row",
)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def csv_text() -> str:
    lines = [",".join(CSV_COLUMNS)]
    for index, (en_td, w_u, eta_u) in enumerate(DE_URQUIJO_DRY_AIR):
        k0, k3, nu3_ref = derived_coefficients(en_td, w_u, eta_u)
        values = (
            en_td,
            w_u * 1.0e5 * 1.0e-2,
            k0,
            eta_u * 1.0e-39,
            k3,
            nu3_ref,
            0.0,
            0.015,
            0.10,
        )
        lines.append(
            ",".join(repr(value) for value in values)
            + f",t2r{index:02d}_t5r{index:02d}")
    return "\n".join(lines) + "\n"


def transcription_text() -> str:
    return json.dumps(
        {
            "citation": (
                "J. de Urquijo, O. Gonzalez-Magana, E. Basurto and "
                "A. M. Juarez, 'Two- and three-body attachment, electron "
                "transport and ionisation in water-air mixtures', "
                "J. Phys. D: Appl. Phys. 57, 125205 (2024)"
            ),
            "doi": "10.1088/1361-6463/ad164a",
            "attribution_note": (
                "Previously misattributed in this repository to 'Dujko et "
                "al.'; corrected 2026-08-16 against the publisher record."
            ),
            "method": "pulsed-Townsend, room temperature",
            "gas": "dry air (0% H2O columns)",
            "printed_units": {
                "en_td": "Td",
                "flux_drift_velocity": "1e5 cm/s (Table 2, W_F, flux)",
                "eta_over_n2": "1e-39 cm^5 (Table 5, three-body region)",
            },
            "reported_uncertainty": {
                "flux_drift_velocity": "~1-1.5%",
                "eta_over_n2_dry_air": "6-10%",
            },
            "rows": [
                {"en_td": en_td, "w_f_1e5_cm_s": w_u, "eta_n2_1e39_cm5": eta_u}
                for en_td, w_u, eta_u in DE_URQUIJO_DRY_AIR
            ],
            "derivation": {
                "k3_cm6_per_s": "W_F[cm/s] * eta/N^2[cm^5] (paper eq.)",
                "three_body_frequency_ref_s": "k3 * (N0[cm^-3])^2",
                "reduced_flux_mobility_ref_m2_per_v_s": (
                    "W_F[m/s] / (E/N[V m^2] * N0[m^-3])"
                ),
                "reference_number_density_m3": N0_M3,
            },
        },
        indent=2,
        sort_keys=True,
    ) + "\n"


def manifest_text(csv_sha256: str, transcription_sha256: str) -> str:
    return json.dumps(
        {
            "schema_version": 1,
            "model_id": MODEL_ID,
            "gas": {
                "composition": "dry air",
                "measurement_temperature_K": [293.0, 300.0],
            },
            "reference_number_density_m3": N0_M3,
            "en_certified_range_td": [3.0, 30.0],
            "interpolation": {
                "mobility": "piecewise_log_linear_positive",
                "three_body_frequency": "piecewise_log_linear_positive",
                "below_range_policy": "hold_lowest_node",
                "above_range_policy": "forbidden",
            },
            "source": {
                "citation": (
                    "de Urquijo et al., J. Phys. D 57, 125205 (2024)"
                ),
                "doi": "10.1088/1361-6463/ad164a",
                "drift_table": 2,
                "attachment_table": 5,
            },
            "artifacts": [
                {"path": CSV_NAME, "sha256": csv_sha256},
                {"path": TRANSCRIPTION_NAME, "sha256": transcription_sha256},
            ],
        },
        indent=2,
        sort_keys=True,
    ) + "\n"


def bundle_files() -> dict[str, bytes]:
    csv_bytes = csv_text().encode("ascii")
    transcription_bytes = transcription_text().encode("ascii")
    manifest_bytes = manifest_text(
        sha256_bytes(csv_bytes), sha256_bytes(transcription_bytes)
    ).encode("ascii")
    return {
        CSV_NAME: csv_bytes,
        TRANSCRIPTION_NAME: transcription_bytes,
        MANIFEST_NAME: manifest_bytes,
    }


def write_bundle(target_dir: Path) -> Path:
    target_dir.mkdir(parents=True, exist_ok=True)
    for name, data in bundle_files().items():
        (target_dir / name).write_bytes(data)
    return target_dir / MANIFEST_NAME


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check:
        with tempfile.TemporaryDirectory() as scratch:
            write_bundle(Path(scratch))
            failures = []
            for name in bundle_files():
                fresh = (Path(scratch) / name).read_bytes()
                committed_path = BUNDLE_DIR / name
                if not committed_path.exists():
                    failures.append(f"{name}: missing from {BUNDLE_DIR}")
                elif committed_path.read_bytes() != fresh:
                    failures.append(f"{name}: committed bytes differ")
            for failure in failures:
                print(f"MISMATCH {failure}")
            if failures:
                return 1
            print(f"OK bundle reproduces byte-identically: {BUNDLE_DIR}")
    else:
        manifest_path = write_bundle(BUNDLE_DIR)
        print(manifest_path)
        print(sha256_bytes(manifest_path.read_bytes()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
