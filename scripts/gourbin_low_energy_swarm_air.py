"""Low-energy air swarm transport helpers for Gourbin 2024 validation.

The Gourbin self-quenching estimate needs electron mobility and attachment at
the modeled reduced field. This module does not invent those swarm parameters;
it defines a small CSV ingestion path for an externally selected LXCat/BOLSIG+
or paper-table export, then interpolates mobility and attachment at the target
E/N.
"""

from __future__ import annotations

import csv
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any


EPS0 = 8.854_187_8128e-12
QE = 1.602_176_634e-19

REQUIRED_FIELD = "e_over_n_Td"
MOBILITY_INPUTS = (
    "drift_velocity_m_per_s",
    "mobility_m2_per_vs",
    "reduced_mobility_m2_per_vs_at_stp",
)
ATTACHMENT_INPUTS = (
    "attachment_frequency_s",
    "attachment_rate_coefficient_m3_per_s",
    "reduced_attachment_townsend_m2",
)
SCHEMA = {
    "required": [REQUIRED_FIELD],
    "mobility_one_of": list(MOBILITY_INPUTS),
    "attachment_one_of_for_full_gate": list(ATTACHMENT_INPUTS),
    "recommended": [
        "mean_energy_eV",
        "gas",
        "source_id",
        "source_url",
        "source_reference",
        "method",
        "dataset",
        "notes",
    ],
    "column_notes": {
        "e_over_n_Td": "Reduced electric field in Townsend.",
        "drift_velocity_m_per_s": "Electron drift velocity. Mobility is v_d / E.",
        "mobility_m2_per_vs": "Absolute mobility at the modeled density.",
        "reduced_mobility_m2_per_vs_at_stp": (
            "Mobility scaled to STP density; absolute mobility is value / eta."
        ),
        "attachment_frequency_s": "Attachment loss frequency at the modeled density.",
        "attachment_rate_coefficient_m3_per_s": (
            "Two- or total-attachment rate coefficient; frequency is k * N."
        ),
        "reduced_attachment_townsend_m2": (
            "Townsend attachment coefficient divided by N; frequency is "
            "(eta/N) * N * v_d."
        ),
    },
}


def _parse_float(row: dict[str, str], key: str) -> float | None:
    raw = row.get(key, "")
    if raw is None or str(raw).strip() == "":
        return None
    try:
        value = float(str(raw).strip())
    except ValueError:
        return None
    if not math.isfinite(value):
        return None
    return value


def _positive_interp(x_value: float, points: list[tuple[float, float]]) -> float:
    if not points:
        raise ValueError("no interpolation points")
    ordered = sorted(points)
    if x_value <= ordered[0][0]:
        return ordered[0][1]
    if x_value >= ordered[-1][0]:
        return ordered[-1][1]

    for index in range(1, len(ordered)):
        x0, y0 = ordered[index - 1]
        x1, y1 = ordered[index]
        if not (x0 <= x_value <= x1):
            continue
        if x0 == x1:
            return y1
        fraction = (x_value - x0) / (x1 - x0)
        if y0 > 0.0 and y1 > 0.0:
            return math.exp(math.log(y0) + fraction * (math.log(y1) - math.log(y0)))
        return y0 + fraction * (y1 - y0)
    return ordered[-1][1]


@dataclass(frozen=True)
class SwarmSample:
    e_over_n_Td: float
    mobility_m2_per_vs: float
    attachment_frequency_s: float | None
    drift_velocity_m_per_s: float
    mean_energy_eV: float | None
    source_id: str
    method: str


@dataclass(frozen=True)
class SwarmTransportTable:
    samples: list[SwarmSample]
    metadata: dict[str, Any]
    source_path: Path

    @classmethod
    def from_csv(
        cls,
        path: Path,
        *,
        metadata: dict[str, Any],
        neutral_density_m3: float,
        electric_field_v_per_m: float,
        density_ratio: float,
    ) -> "SwarmTransportTable":
        samples: list[SwarmSample] = []
        with path.open("r", newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                e_over_n = _parse_float(row, REQUIRED_FIELD)
                if e_over_n is None or e_over_n <= 0.0:
                    continue

                drift_velocity = _parse_float(row, "drift_velocity_m_per_s")
                mobility = _parse_float(row, "mobility_m2_per_vs")
                reduced_mobility = _parse_float(
                    row,
                    "reduced_mobility_m2_per_vs_at_stp",
                )
                row_field_v_per_m = e_over_n * 1.0e-21 * neutral_density_m3
                if mobility is None and drift_velocity is not None:
                    mobility = drift_velocity / row_field_v_per_m
                if mobility is None and reduced_mobility is not None:
                    mobility = reduced_mobility / density_ratio
                if mobility is None or mobility <= 0.0:
                    continue
                if drift_velocity is None:
                    drift_velocity = mobility * row_field_v_per_m

                attachment_frequency = _parse_float(row, "attachment_frequency_s")
                attachment_rate = _parse_float(
                    row,
                    "attachment_rate_coefficient_m3_per_s",
                )
                attachment_townsend = _parse_float(
                    row,
                    "reduced_attachment_townsend_m2",
                )
                if attachment_frequency is None and attachment_rate is not None:
                    attachment_frequency = attachment_rate * neutral_density_m3
                if attachment_frequency is None and attachment_townsend is not None:
                    attachment_frequency = (
                        attachment_townsend * neutral_density_m3 * drift_velocity
                    )
                if attachment_frequency is not None and attachment_frequency < 0.0:
                    attachment_frequency = None

                samples.append(
                    SwarmSample(
                        e_over_n_Td=e_over_n,
                        mobility_m2_per_vs=mobility,
                        attachment_frequency_s=attachment_frequency,
                        drift_velocity_m_per_s=drift_velocity,
                        mean_energy_eV=_parse_float(row, "mean_energy_eV"),
                        source_id=(
                            row.get("source_id")
                            or str(metadata.get("source_id", "unspecified"))
                        ),
                        method=row.get("method") or str(metadata.get("method", "")),
                    )
                )

        samples.sort(key=lambda item: item.e_over_n_Td)
        if len(samples) < 2:
            raise ValueError(
                f"swarm table has too few usable rows with mobility: {path}"
            )
        return cls(samples=samples, metadata=metadata, source_path=path)

    def covers(self, e_over_n_Td: float) -> bool:
        return self.samples[0].e_over_n_Td <= e_over_n_Td <= self.samples[-1].e_over_n_Td

    def interpolate(self, e_over_n_Td: float) -> dict[str, Any]:
        mobility = _positive_interp(
            e_over_n_Td,
            [(item.e_over_n_Td, item.mobility_m2_per_vs) for item in self.samples],
        )
        attachment_points = [
            (item.e_over_n_Td, item.attachment_frequency_s)
            for item in self.samples
            if item.attachment_frequency_s is not None
        ]
        attachment_bracketed = (
            len(attachment_points) >= 2
            and min(point[0] for point in attachment_points)
            <= e_over_n_Td
            <= max(point[0] for point in attachment_points)
        )
        attachment = (
            _positive_interp(e_over_n_Td, attachment_points)
            if len(attachment_points) >= 2
            else None
        )
        drift = _positive_interp(
            e_over_n_Td,
            [(item.e_over_n_Td, item.drift_velocity_m_per_s) for item in self.samples],
        )
        energy_points = [
            (item.e_over_n_Td, item.mean_energy_eV)
            for item in self.samples
            if item.mean_energy_eV is not None and item.mean_energy_eV >= 0.0
        ]
        mean_energy = _positive_interp(e_over_n_Td, energy_points) if energy_points else None
        return {
            "e_over_n_Td": e_over_n_Td,
            "mobility_m2_per_vs": mobility,
            "attachment_frequency_s": attachment,
            "attachment_time_s": (
                1.0 / attachment
                if attachment is not None and attachment > 0.0
                else None
            ),
            "drift_velocity_m_per_s": drift,
            "mean_energy_eV": mean_energy,
            "bracketed": self.covers(e_over_n_Td),
            "table_min_e_over_n_Td": self.samples[0].e_over_n_Td,
            "table_max_e_over_n_Td": self.samples[-1].e_over_n_Td,
            "source_path": str(self.source_path),
            "source_id": self.samples[0].source_id,
            "method": self.samples[0].method,
            "attachment_points": len(attachment_points),
            "attachment_bracketed": attachment_bracketed,
            "attachment_table_min_e_over_n_Td": (
                min(point[0] for point in attachment_points)
                if attachment_points
                else None
            ),
            "attachment_table_max_e_over_n_Td": (
                max(point[0] for point in attachment_points)
                if attachment_points
                else None
            ),
        }


def required_schema() -> dict[str, Any]:
    return {
        "csv_schema": SCHEMA,
        "metadata_schema": {
            "recommended": [
                "source_id",
                "source_url",
                "source_reference",
                "method",
                "dataset",
                "gas",
                "temperature_K",
                "density_ratio",
                "license_or_terms",
                "retrieved_utc_date",
            ]
        },
    }


def build_validation_reference(
    analytic_summary: dict[str, Any],
    *,
    stp_neutral_density_m3: float,
    table_path: Path,
    metadata_path: Path,
) -> dict[str, Any]:
    required = [
        "eta",
        "electric_field_v_per_m",
        "electron_mobility_m2_per_vs",
        "mobility_source",
        "attachment_time_s",
        "attachment_frequency_s",
        "tau_rrea_s",
        "n_visible_quench_m3",
        "n_saturation_m3",
    ]
    if any(key not in analytic_summary for key in required):
        return {}

    eta = float(analytic_summary["eta"])
    field_v_m = float(analytic_summary["electric_field_v_per_m"])
    neutral_density_m3 = stp_neutral_density_m3 * eta
    target_e_over_n_Td = field_v_m / neutral_density_m3 / 1.0e-21
    model_mobility = float(analytic_summary["electron_mobility_m2_per_vs"])
    model_attachment = float(analytic_summary["attachment_frequency_s"])
    tau_rrea_s = float(analytic_summary["tau_rrea_s"])
    n_sat = float(analytic_summary["n_saturation_m3"])
    n_visible = float(analytic_summary["n_visible_quench_m3"])

    base: dict[str, Any] = {
        "benchmark": "low-energy mobility and attachment swarm validation",
        "eta": eta,
        "neutral_density_m3": neutral_density_m3,
        "electric_field_v_per_m": field_v_m,
        "reduced_field_V_m2": field_v_m / neutral_density_m3,
        "reduced_field_Td": target_e_over_n_Td,
        "model_electron_mobility_m2_per_vs": model_mobility,
        "model_mobility_source": analytic_summary["mobility_source"],
        "model_attachment_time_s": float(analytic_summary["attachment_time_s"]),
        "model_attachment_frequency_s": model_attachment,
        "paper_anchors": {
            "attachment_time_s": 0.5e-6,
            "attachment_frequency_s": 2.0e6,
            "rrea_characteristic_time_s": tau_rrea_s,
            "saturation_density_m3": n_sat,
            "visible_quench_density_m3": n_visible,
        },
        "required_input": {
            "swarm_csv": str(table_path),
            "swarm_metadata_json": str(metadata_path),
            "csv_template": str(table_path.with_name("low_energy_swarm_air_template.csv")),
            "metadata_template": str(
                metadata_path.with_name("low_energy_swarm_air_metadata_template.json")
            ),
            **required_schema(),
        },
        "acceptance": (
            "Use a provenance-tagged numeric swarm table that brackets the modeled "
            "64 Td reduced field and supplies independent mobility plus attachment "
            "data, then couple those values into the low-energy conductivity model."
        ),
    }

    if not table_path.exists():
        return {
            **base,
            "status": "fail",
            "model_status": "no numeric low-energy swarm table selected",
            "interpretation": (
                "The paper provides the 0.5 us attachment scale and saturation "
                "construction, but the current mobility is calibrated from that "
                "construction. A selected LXCat/BOLSIG+ or paper-derived swarm "
                "table is still required."
            ),
        }

    metadata = {}
    if metadata_path.exists():
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))

    table = SwarmTransportTable.from_csv(
        table_path,
        metadata=metadata,
        neutral_density_m3=neutral_density_m3,
        electric_field_v_per_m=field_v_m,
        density_ratio=eta,
    )
    interpolated = table.interpolate(target_e_over_n_Td)
    source_kind = str(metadata.get("source_kind", "")).lower()
    source_is_independent = source_kind not in {
        "",
        "calibrated_from_paper",
        "analytic_backsolve",
        "placeholder",
    }
    mobility = float(interpolated["mobility_m2_per_vs"])
    attachment = interpolated.get("attachment_frequency_s")
    swarm_n_sat = EPS0 / (QE * mobility * tau_rrea_s)
    attachment_available = attachment is not None
    checks = {
        "target_reduced_field_bracketed": bool(interpolated["bracketed"]),
        "source_is_independent": source_is_independent,
        "mobility_positive": mobility > 0.0,
        "attachment_available": attachment_available,
        "attachment_target_reduced_field_bracketed": bool(
            interpolated.get("attachment_bracketed")
        ),
        "attachment_nonnegative": (
            bool(attachment >= 0.0) if attachment_available else False
        ),
        "mobility_vs_model_relative_difference": (
            abs(mobility - model_mobility) / model_mobility
        ),
        "attachment_vs_model_relative_difference": (
            abs(attachment - model_attachment) / model_attachment
            if attachment_available and model_attachment > 0.0
            else None
        ),
        "swarm_saturation_density_m3": swarm_n_sat,
    }
    status = (
        "pass"
        if checks["target_reduced_field_bracketed"]
        and checks["source_is_independent"]
        and checks["mobility_positive"]
        and checks["attachment_available"]
        and checks["attachment_target_reduced_field_bracketed"]
        and checks["attachment_nonnegative"]
        else "fail"
    )
    if status == "pass":
        model_status = "selected independent swarm table available"
    elif (
        checks["target_reduced_field_bracketed"]
        and checks["source_is_independent"]
        and checks["mobility_positive"]
        and not checks["attachment_available"]
    ):
        model_status = "independent mobility table available; attachment missing"
    else:
        model_status = "swarm table present but not yet acceptable"
    return {
        **base,
        "status": status,
        "model_status": model_status,
        "metadata": metadata,
        "interpolated_swarm_values": interpolated,
        "checks": checks,
        "interpretation": (
            "The table provides independent low-energy transport data at the "
            "modeled reduced field. The final coupled solver should use these "
            "values directly for conductivity and attachment."
            if status == "pass"
            else (
                "An independent low-energy mobility reference now brackets the "
                "modeled reduced field, but attachment still requires an "
                "independent, provenance-tagged swarm table."
                if model_status
                == "independent mobility table available; attachment missing"
                else "The low-energy gate still requires an independent, "
                "bracketed, provenance-tagged swarm table."
            )
        ),
    }
