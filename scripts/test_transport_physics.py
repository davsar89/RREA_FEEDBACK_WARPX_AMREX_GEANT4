"""Lean production-transport and fluid-closure physics contracts."""

from __future__ import annotations

import json
import os
from pathlib import Path

import pytest

import generate_rrea_fluid_closure_bundle as closure_bundle
import rrea_table_pack
from rrea_table_pack import main as pack_main
import verify_fluid_closure_anchors as closure_anchors

ROOT = Path(__file__).resolve().parents[1]
BUNDLE = Path(os.environ.get("RREA_BUNDLE") or (
    ROOT / "rrea_transport_tables/schema6/production"))


def _csv_rows(path: Path) -> list[dict[str, object]]:
    """Rows of a packed table.  Numeric cells arrive as float, not text."""
    columns = rrea_table_pack.load_columns(path)
    names = list(columns)
    return [
        {name: columns[name][row] for name in names}
        for row in range(len(columns[names[0]]))
    ]


# The runtime conditional CDFs, i.e. the tables the engine samples.
BREMS_CDF = {
    "electron": "mc_tables/brems_photon_energy_cdf_air.csv.rtb",
    "positron": "mc_tables/positron_brems_photon_energy_cdf_air.csv.rtb",
}


def _cdf_by_parent(path: Path) -> dict[float, list[tuple[float, float]]]:
    groups: dict[float, list[tuple[float, float]]] = {}
    for row in _csv_rows(path):
        groups.setdefault(float(row["primary_energy_eV"]), []).append(
            (float(row["cdf_u"]), float(row["photon_fraction"])))
    for rows in groups.values():
        rows.sort()
    return groups


def _mean_fraction(nodes: list[tuple[float, float]], samples: int = 20001) -> float:
    total = 0.0
    j = 0
    for i in range(samples):
        u = (i + 0.5) / samples
        while j + 2 < len(nodes) and nodes[j + 1][0] < u:
            j += 1
        span = nodes[j + 1][0] - nodes[j][0]
        t = 0.0 if span <= 0.0 else (u - nodes[j][0]) / span
        total += nodes[j][1] + t * (nodes[j + 1][1] - nodes[j][1])
    return total / samples


def _active_holdout() -> list[dict]:
    path = BUNDLE / "validation/brems_holdout_metrics.json.rtb"
    assert path.is_file(), f"missing independent holdout: {path}"
    metrics = json.loads(rrea_table_pack.load_bytes(path).decode("utf-8"))
    return [group for group in metrics["groups"]
            if not group.get("inactive_zero_rate")
            and group.get("holdout_mean_photon_fraction") is not None]


def test_brems_inverse_cdf_matches_independent_holdout() -> None:
    cdfs = {
        species: _cdf_by_parent(BUNDLE / path)
        for species, path in BREMS_CDF.items()
    }
    worst = 0.0
    compared = 0
    for group in _active_holdout():
        nodes = cdfs[str(group["species"])].get(float(group["parent_energy_eV"]))
        assert nodes is not None, group
        want = float(group["holdout_mean_photon_fraction"])
        worst = max(worst, abs(_mean_fraction(nodes) - want) / want)
        compared += 1
    assert compared >= 80
    assert worst <= 0.02


def _closure_rows() -> list[dict[str, str]]:
    text = (closure_bundle.BUNDLE_DIR / closure_bundle.CSV_NAME).read_text(
        encoding="ascii")
    return closure_bundle.parsed_rows(text)


def test_fluid_closure_generator_matches_parsed_rows() -> None:
    shipped = _closure_rows()
    generated = closure_bundle.parsed_rows(closure_bundle.csv_text())
    numeric = closure_bundle.CSV_COLUMNS[:-1]  # the last column is source_row
    assert len(shipped) == len(generated)
    for got, want in zip(shipped, generated):
        assert got["source_row"] == want["source_row"]
        assert [float(got[name]) for name in numeric] == pytest.approx(
            [float(want[name]) for name in numeric], rel=1e-12, abs=0.0), want["source_row"]


def test_fluid_closure_primary_source_sentinels() -> None:
    """Literal sentinels reviewed directly against the printed source tables."""
    low_drift = dict(closure_anchors.HEGERBERG_REID_DRY_AIR_DRIFT)
    assert {td: low_drift[td] for td in (0.1, 0.3, 0.6, 1.0)} == {
        0.1: 2.55, 0.3: 3.46, 0.6: 4.77, 1.0: 6.35,
    }
    rows = {float(row["en_td"]): row for row in _closure_rows()}
    assert min(rows) == closure_anchors.ZERO_FIELD_PROXY_TD
    assert float(rows[0.1]["flux_drift_velocity_m_per_s"]) == 2550.0
    drift = dict(closure_anchors.DE_URQUIJO_DRY_AIR_DRIFT)
    diffusion = dict(closure_anchors.DE_URQUIJO_DRY_AIR_LONGITUDINAL_DIFFUSION)
    attachment = dict(closure_anchors.DE_URQUIJO_DRY_AIR_ATTACHMENT)
    assert {td: drift[td] for td in (3.0, 10.0, 40.0, 100.0)} == {
        3.0: 10.9, 10.0: 20.1, 40.0: 54.1, 100.0: 114.0,
    }
    assert {td: diffusion[td] for td in (33.0, 40.0, 100.0)} == {
        33.0: 5.79, 40.0: 6.24, 100.0: 18.4,
    }
    assert {td: attachment[td] for td in (3.0, 13.0, 15.0, 17.0, 30.0)} == {
        3.0: 50.30, 13.0: 7.78, 15.0: 6.69, 17.0: 5.64, 30.0: 3.54,
    }
    assert all(td not in attachment for td in (3.3, 3.6, 4.5, 5.5, 6.5))


def test_fluid_closure_carries_every_printed_source_value() -> None:
    """Each cited row up to the closure ceiling, converted here unit by unit."""
    a = closure_anchors
    rows = {float(row["en_td"]): row for row in _closure_rows()}
    nd_to_m2_s = 1.0e21 / a.LOSCHMIDT_CM3 * 1.0e-4  # 1e21 cm^-1 s^-1 -> m^2/s
    anchors = [
        *((td, "flux_drift_velocity_m_per_s", w * 1.0e3)  # 1e5 cm/s -> m/s
          for td, w in (*a.HEGERBERG_REID_DRY_AIR_DRIFT, *a.DE_URQUIJO_DRY_AIR_DRIFT)),
        *((td, "eta_over_n2_cm5", eta * 1.0e-39)
          for td, eta in a.DE_URQUIJO_DRY_AIR_ATTACHMENT),
        *((td, "longitudinal_diffusion_ref_m2_per_s", nd * nd_to_m2_s)
          for td, nd in a.DE_URQUIJO_DRY_AIR_LONGITUDINAL_DIFFUSION),
    ]
    for td, column, expected in anchors:
        if td <= a.CLOSURE_MAX_EN_TD:
            assert float(rows[td][column]) == pytest.approx(
                expected, rel=2e-12, abs=0.0), (td, column)
    for td, ratio in a.DUTTON_DRY_AIR_TRANSVERSE_DIFFUSION_TO_MOBILITY:
        if td <= a.CLOSURE_MAX_EN_TD:
            row = rows[td]
            assert float(row["transverse_diffusion_ref_m2_per_s"]) / a.reduced_mobility_ref(
                td, float(row["flux_drift_velocity_m_per_s"])) == pytest.approx(
                ratio, rel=2e-12, abs=0.0), td
    assert max(rows) == a.CLOSURE_MAX_EN_TD
    # The source's nonphysical 7 Td longitudinal-diffusion zero is excluded.
    assert float(rows[7.0]["longitudinal_diffusion_ref_m2_per_s"]) > 0.0


def test_fluid_closure_two_body_channels_have_onsets() -> None:
    """Ordering and positivity are refused by LowEnergyElectronClosure::Load."""
    rows = _closure_rows()
    for column in ("eta_over_n_cm2", "alpha_over_n_cm2"):
        assert float(rows[0][column]) == 0.0 and float(rows[-1][column]) > 0.0
    # de Urquijo measure no ionization through 30 Td.
    assert all(float(r["alpha_over_n_cm2"]) == 0.0 for r in rows if float(r["en_td"]) <= 30.0)


def test_fluid_closure_two_body_chain_meets_dry_air_data() -> None:
    """Morrow-Lowke alpha/N minus the table's A4 eta/N, continued past the
    100 Td end, meets de Urquijo's dry-air (alpha-eta)/N at 120-180 Td within
    5%: dry-air two-body attachment is not measured below 120 Td, so this pins
    the alpha transcription and the net two-body rate near the table top."""
    a = closure_anchors
    for td, net in a.DE_URQUIJO_DRY_AIR_NET_IONIZATION:
        model = a.morrow_lowke_alpha_over_n_cm2(td) - a.morrow_lowke_eta2_over_n_cm2(td)
        assert model == pytest.approx(net * 1.0e-19, rel=0.05, abs=0.0), td


def test_table_container_round_trips_every_kind() -> None:
    """RREATBL restores what it packed, and refuses what it cannot decode."""
    import struct

    import rrea_table_pack as pack

    csv_bytes = b"e_eV,shell,p\n1000,K,0.5\n50000.000000000015,L1,0.5\n"
    blob = pack.pack_bytes("t.csv", csv_bytes)
    header, payload = pack.read_container(blob)
    assert header["kind"] == "columns" and header["rows"] == "2"
    assert [c[1] for c in pack.header_columns(header)] == ["f8", "str", "f8"]
    # Value-exact, including the sub-ulp anchors the loader needs distinct.
    assert pack._columns_from(header, payload)["e_eV"] == [1000.0, 50000.000000000015]
    assert pack._same_values(csv_bytes, pack.unpack_bytes(blob))

    record = bytearray(pack.PAIR_RECORD_BYTES)
    for name, off, dtype in pack.PAIR_FIELDS:
        struct.pack_into(pack._STRUCT[dtype], record, off, 7 if dtype != "f8" else 0.25)
    raw = b"RREAPAIR" + bytes(56) + bytes(record) * 3
    assert pack.unpack_bytes(pack.pack_bytes("p.bin", raw)) == raw

    opaque = b"\x00\x01\x02not text"
    assert pack.unpack_bytes(pack.pack_bytes("x.json", opaque)) == opaque

    for broken in (b"NOTRREA" + blob[7:], blob[:8] + struct.pack("<I", 99) + blob[12:], blob[:-1]):
        with pytest.raises(ValueError):
            pack.read_container(broken)


def test_table_verify_refuses_to_check_nothing(tmp_path: Path) -> None:
    """A verify that examines zero files reads exactly like a pass."""
    (tmp_path / "empty").mkdir()
    assert pack_main(["verify", str(tmp_path / "empty")]) == 1
