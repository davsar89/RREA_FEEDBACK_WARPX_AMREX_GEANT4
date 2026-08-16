#!/usr/bin/env python3
"""Integrity and content tests for the committed fluid-closure bundle.

The committed bytes ARE the release: the generator must reproduce them
exactly, the manifest digests must match the artifacts on disk, and the
derived rows must agree with the anchor checker's own arithmetic.  The
engine-side loader repeats the digest and shape validation in C++ at every
startup; this test keeps the committed bundle itself from drifting.
"""

from __future__ import annotations

import csv
import hashlib
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import generate_rrea_fluid_closure_bundle as bundle  # noqa: E402
import verify_fluid_closure_anchors as anchors  # noqa: E402


def read_manifest() -> dict:
    return json.loads(
        (bundle.BUNDLE_DIR / bundle.MANIFEST_NAME).read_text(encoding="ascii"))


def read_rows() -> list[dict]:
    with (bundle.BUNDLE_DIR / bundle.CSV_NAME).open(
            encoding="ascii", newline="") as handle:
        return list(csv.DictReader(handle))


def test_committed_bundle_regenerates_byte_identically():
    for name, fresh in bundle.bundle_files().items():
        committed = (bundle.BUNDLE_DIR / name).read_bytes()
        assert committed == fresh, f"{name} drifted from its generator"


def test_manifest_digests_match_artifacts_on_disk():
    manifest = read_manifest()
    artifacts = {entry["path"]: entry["sha256"]
                 for entry in manifest["artifacts"]}
    assert set(artifacts) == {bundle.CSV_NAME, bundle.TRANSCRIPTION_NAME}
    for path, digest in artifacts.items():
        actual = hashlib.sha256(
            (bundle.BUNDLE_DIR / path).read_bytes()).hexdigest()
        assert actual == digest, f"{path} does not match its manifest digest"


def test_manifest_declares_scope_and_policies():
    manifest = read_manifest()
    assert manifest["schema_version"] == 1
    assert manifest["model_id"] == bundle.MODEL_ID
    assert "hold_below_3td" in manifest["model_id"], (
        "the below-range hold is part of the model identity, not a hidden "
        "clamp")
    assert manifest["en_certified_range_td"] == [3.0, 30.0]
    assert manifest["reference_number_density_m3"] == pytest.approx(
        anchors.LOSCHMIDT_M3)
    interp = manifest["interpolation"]
    assert interp["mobility"] == "piecewise_log_linear_positive"
    assert interp["three_body_frequency"] == "piecewise_log_linear_positive"
    assert interp["below_range_policy"] == "hold_lowest_node"
    assert interp["above_range_policy"] == "forbidden"
    assert manifest["source"]["doi"] == "10.1088/1361-6463/ad164a"
    assert "de Urquijo" in manifest["source"]["citation"]


def test_rows_match_the_anchor_checker_arithmetic():
    rows = read_rows()
    assert len(rows) == len(anchors.DE_URQUIJO_DRY_AIR)
    for row, (en_td, w_u, eta_u) in zip(rows, anchors.DE_URQUIJO_DRY_AIR):
        k0, k3, nu3_ref = anchors.derived_coefficients(en_td, w_u, eta_u)
        assert float(row["en_td"]) == pytest.approx(en_td)
        assert float(row["flux_drift_velocity_m_per_s"]) == pytest.approx(
            w_u * 1.0e3)
        assert float(
            row["reduced_flux_mobility_ref_m2_per_v_s"]) == pytest.approx(k0)
        assert float(row["three_body_rate_cm6_per_s"]) == pytest.approx(k3)
        assert float(row["three_body_frequency_ref_s"]) == pytest.approx(
            nu3_ref)
        assert float(row["two_body_frequency_ref_s"]) == 0.0, (
            "v1 declares a zero two-body channel over 3-30 Td")


def test_10_td_row_reproduces_the_shipped_pair():
    """The bundle's 10 Td row is the shipped field-independent pair."""
    code = anchors.code_constants()
    row = next(row for row in read_rows() if float(row["en_td"]) == 10.0)
    k0 = float(row["reduced_flux_mobility_ref_m2_per_v_s"])
    nu3 = float(row["three_body_frequency_ref_s"])
    assert 0.95 <= code["mu_e_reduced_stp"] / k0 <= 1.05
    assert 0.95 <= code["nu3_stp_s"] / nu3 <= 1.05


def test_rows_are_strictly_increasing_and_positive():
    rows = read_rows()
    en = [float(row["en_td"]) for row in rows]
    assert en == sorted(en) and len(set(en)) == len(en)
    for row in rows:
        assert float(row["reduced_flux_mobility_ref_m2_per_v_s"]) > 0.0
        assert float(row["three_body_frequency_ref_s"]) > 0.0


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-q"]))
