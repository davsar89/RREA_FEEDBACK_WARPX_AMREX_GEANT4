"""Analyze WarpX openPMD particle output for the RREA demonstrator."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np


ME_C2_EV = 510_998.95


def kinetic_ev(ux: np.ndarray, uy: np.ndarray, uz: np.ndarray) -> np.ndarray:
    return ME_C2_EV * (np.sqrt(1.0 + ux * ux + uy * uy + uz * uz) - 1.0)


def require_openpmd_viewer():
    try:
        from openpmd_viewer import OpenPMDTimeSeries
    except ImportError as exc:
        raise SystemExit(
            "openpmd_viewer is not installed. Install the WarpX analysis "
            "environment, for example with conda-forge package openpmd-viewer."
        ) from exc
    return OpenPMDTimeSeries


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def weighted_quantile(values: np.ndarray, weights: np.ndarray, quantile: float) -> float:
    if values.size == 0:
        return float("nan")
    order = np.argsort(values)
    values = values[order]
    weights = weights[order]
    cumulative = np.cumsum(weights)
    cutoff = quantile * cumulative[-1]
    return float(values[np.searchsorted(cumulative, cutoff, side="left")])


def parse_bool(value: str | None) -> bool:
    if value is None:
        return False
    return str(value).strip().lower() in {"1", "true", "yes", "on"}


def parse_float_tokens(value: str | None) -> list[float]:
    if not value:
        return []
    tokens = str(value).replace(",", " ").split()
    out: list[float] = []
    for token in tokens:
        try:
            out.append(float(token))
        except ValueError:
            pass
    return out


def parse_warpx_inputs(path: Path | None) -> dict[str, str]:
    if path is None:
        return {}
    if not path.exists():
        return {}
    params: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        clean = line.split("#", 1)[0].strip()
        if not clean or "=" not in clean:
            continue
        key, value = clean.split("=", 1)
        params[key.strip()] = value.strip()
    return params


def build_deck_capability_summary(path: Path | None) -> dict:
    params = parse_warpx_inputs(path)
    if not params:
        return {
            "input_file": str(path) if path is not None else "",
            "input_file_parsed": False,
            "self_quenching_evaluable_from_this_deck": False,
            "field_feedback_possible": False,
            "prescribed_field_transport_only": True,
            "reasons": ["No WarpX input file was provided for capability checks."],
        }

    species = params.get("particles.species_names", "").split()
    species_deposition = {
        name: {
            "do_not_deposit": parse_bool(params.get(f"{name}.do_not_deposit")),
            "deposits_charge_current": not parse_bool(
                params.get(f"{name}.do_not_deposit")
            ),
        }
        for name in species
    }
    depositing_species = [
        name
        for name, status in species_deposition.items()
        if status["deposits_charge_current"]
    ]

    field_diags = {
        key: value for key, value in params.items() if key.endswith(".fields_to_plot")
    }
    active_field_diags = {
        key: value
        for key, value in field_diags.items()
        if value.strip().lower() not in {"", "none"}
    }

    maxwell_solver = params.get("algo.maxwell_solver", "")
    has_field_solver = bool(maxwell_solver) and maxwell_solver.strip().lower() != "none"
    field_feedback_possible = has_field_solver and bool(depositing_species)
    field_diagnostics_available = bool(active_field_diags)
    self_quenching_evaluable = field_feedback_possible and field_diagnostics_available

    reasons: list[str] = []
    if not has_field_solver:
        reasons.append("algo.maxwell_solver is none, so fields are not evolved.")
    if not depositing_species:
        reasons.append("All listed species have do_not_deposit enabled.")
    if not field_diagnostics_available:
        reasons.append("No grid fields are written by diagnostics.")
    if params.get("particles.E_ext_particle_init_style"):
        reasons.append(
            "The acceleration field is imposed through particle external fields."
        )

    prob_lo = parse_float_tokens(params.get("geometry.prob_lo"))
    prob_hi = parse_float_tokens(params.get("geometry.prob_hi"))
    geometry_bounds = {}
    if len(prob_lo) == len(prob_hi) and prob_lo:
        geometry_bounds = {
            "prob_lo": prob_lo,
            "prob_hi": prob_hi,
            "extent": [hi - lo for lo, hi in zip(prob_lo, prob_hi)],
        }

    return {
        "input_file": str(path),
        "input_file_parsed": True,
        "geometry_dims": params.get("geometry.dims", ""),
        "geometry_bounds": geometry_bounds,
        "maxwell_solver": maxwell_solver,
        "has_field_solver": has_field_solver,
        "external_particle_field_style": params.get(
            "particles.E_ext_particle_init_style", ""
        ),
        "external_particle_field_v_per_m": parse_float_tokens(
            params.get("particles.E_external_particle")
        ),
        "field_diagnostics": field_diags,
        "active_field_diagnostics": active_field_diags,
        "field_diagnostics_available": field_diagnostics_available,
        "species": species,
        "species_deposition": species_deposition,
        "depositing_species": depositing_species,
        "field_feedback_possible": field_feedback_possible,
        "self_quenching_evaluable_from_this_deck": self_quenching_evaluable,
        "prescribed_field_transport_only": not self_quenching_evaluable,
        "reasons": reasons,
    }


def select_log_population_frames(
    times: np.ndarray, counts: np.ndarray, n_frames: int
) -> list[int]:
    positive = counts > 0.0
    if np.count_nonzero(positive) == 0:
        return []
    if np.count_nonzero(positive) <= n_frames:
        return list(np.flatnonzero(positive))

    first = int(np.flatnonzero(positive)[0])
    last = int(np.flatnonzero(positive)[-1])
    start = max(float(counts[first]), 1.0)
    stop = max(float(counts[last]), start)
    targets = np.geomspace(start, stop, n_frames)

    selected = [first]
    for target in targets[1:-1]:
        distance = np.abs(np.log(np.maximum(counts, 1.0)) - np.log(target))
        for candidate in np.argsort(distance):
            candidate = int(candidate)
            if candidate not in selected and positive[candidate]:
                selected.append(candidate)
                break
    selected.append(last)

    selected = sorted(set(selected), key=lambda idx: times[idx])
    if len(selected) < n_frames:
        remaining = [
            int(idx)
            for idx in np.linspace(first, last, n_frames * 3, dtype=int)
            if int(idx) not in selected and positive[int(idx)]
        ]
        selected.extend(remaining[: n_frames - len(selected)])
        selected = sorted(set(selected), key=lambda idx: times[idx])
    return selected[:n_frames]


def summarize_particles(
    ux: np.ndarray,
    uy: np.ndarray,
    uz: np.ndarray,
    z: np.ndarray,
    w: np.ndarray,
    energy: np.ndarray,
    cutoff_ev: float,
) -> dict:
    runaway = energy > cutoff_ev
    if not np.any(runaway):
        return {
            "weighted_count": 0.0,
            "particle_count": 0,
            "macro_count_above_cutoff": 0,
            "macro_particle_count_total": int(energy.size),
        }

    er = energy[runaway]
    zr = z[runaway]
    wr = w[runaway]
    p_perp = np.sqrt(ux[runaway] * ux[runaway] + uy[runaway] * uy[runaway])
    pz_abs = np.maximum(np.abs(uz[runaway]), 1.0e-30)
    angle = np.arctan2(p_perp, pz_abs)

    return {
        "weighted_count": float(np.sum(wr)),
        "particle_count": int(er.size),
        "macro_count_above_cutoff": int(er.size),
        "macro_particle_count_total": int(energy.size),
        "mean_energy_eV": float(np.average(er, weights=wr)),
        "median_energy_eV": weighted_quantile(er, wr, 0.5),
        "p10_energy_eV": weighted_quantile(er, wr, 0.1),
        "p90_energy_eV": weighted_quantile(er, wr, 0.9),
        "mean_z_m": float(np.average(zr, weights=wr)),
        "min_z_m": float(np.min(zr)),
        "max_z_m": float(np.max(zr)),
        "mean_pperp_over_abs_pz": float(np.average(p_perp / pz_abs, weights=wr)),
        "p90_pperp_over_abs_pz": weighted_quantile(p_perp / pz_abs, wr, 0.9),
        "mean_angle_rad": float(np.average(angle, weights=wr)),
        "p90_angle_rad": weighted_quantile(angle, wr, 0.9),
    }


def analyze(args: argparse.Namespace) -> None:
    OpenPMDTimeSeries = require_openpmd_viewer()
    ts = OpenPMDTimeSeries(str(args.diag_path))
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    deck_summary = build_deck_capability_summary(args.input_file)
    (out / "warpx_deck_capability_summary.json").write_text(
        json.dumps(deck_summary, indent=2) + "\n", encoding="utf-8"
    )

    rows: list[dict] = []
    final_particles = None
    previous_runaway = None
    previous_total = None
    observed_zmax = 0.0
    for iteration, time_s in zip(ts.iterations, ts.t):
        if args.max_iteration is not None and int(iteration) > args.max_iteration:
            continue
        try:
            ux, uy, uz, x, y, z, w = ts.get_particle(
                ["ux", "uy", "uz", "x", "y", "z", "w"],
                species=args.species,
                iteration=iteration,
                plot=False,
            )
        except Exception:
            continue

        if ux.size == 0:
            rows.append(
                {
                    "iteration": int(iteration),
                    "time_s": float(time_s),
                    "weighted_electrons_total": 0.0,
                    "weighted_runaway_10keV": 0.0,
                    "weighted_runaway_100keV": 0.0,
                    "weighted_electrons_ge_marker_cutoff": 0.0,
                    "weighted_electrons_ge_high_energy_cutoff": 0.0,
                    "weighted_electrons_lt_low_energy_cutoff": 0.0,
                    "macro_particles_total": 0,
                    "macro_runaway_10keV": 0,
                    "macro_runaway_100keV": 0,
                    "macro_electrons_ge_marker_cutoff": 0,
                    "macro_electrons_ge_high_energy_cutoff": 0,
                    "macro_electrons_lt_low_energy_cutoff": 0,
                    "n_electrons_total": 0.0,
                    "n_runaway_10keV": 0.0,
                    "n_runaway_100keV": 0.0,
                    "n_electrons_ge_1keV": 0.0,
                    "n_electrons_ge_1MeV": 0.0,
                    "n_electrons_lt_1keV": 0.0,
                    "mean_energy_eV_10keV": "",
                    "mean_z_m_10keV": "",
                    "max_z_m_10keV": "",
                    "max_energy_eV": "",
                    "mean_pperp_over_abs_pz_10keV": "",
                    "delta_weighted_electrons_total": "",
                    "delta_weighted_runaway_10keV": "",
                    "delta_electrons_total": "",
                    "delta_runaway_10keV": "",
                    "particle_count": 0,
                }
            )
            continue

        energy = kinetic_ev(ux, uy, uz)
        runaway10 = energy > args.cutoff_ev
        runaway100 = energy > 100_000.0
        marker = energy >= args.marker_cutoff_ev
        high_energy = energy >= args.high_energy_cutoff_ev
        low_energy = energy < args.low_energy_cutoff_ev
        w10 = w[runaway10]
        n_total = float(np.sum(w))
        n_runaway = float(np.sum(w10))
        n_runaway100 = float(np.sum(w[runaway100]))
        n_marker = float(np.sum(w[marker]))
        n_high_energy = float(np.sum(w[high_energy]))
        n_low_energy = float(np.sum(w[low_energy]))
        macro_total = int(ux.size)
        macro_runaway10 = int(np.count_nonzero(runaway10))
        macro_runaway100 = int(np.count_nonzero(runaway100))
        macro_marker = int(np.count_nonzero(marker))
        macro_high_energy = int(np.count_nonzero(high_energy))
        macro_low_energy = int(np.count_nonzero(low_energy))
        delta_total = "" if previous_total is None else float(n_total - previous_total)
        delta_runaway = (
            "" if previous_runaway is None else float(n_runaway - previous_runaway)
        )
        previous_total = n_total
        previous_runaway = n_runaway
        if z.size:
            observed_zmax = max(observed_zmax, float(np.max(z)))
        p_perp_10 = np.sqrt(ux[runaway10] * ux[runaway10] + uy[runaway10] * uy[runaway10])
        pz_abs_10 = np.maximum(np.abs(uz[runaway10]), 1.0e-30)
        rows.append(
            {
                "iteration": int(iteration),
                "time_s": float(time_s),
                "weighted_electrons_total": n_total,
                "weighted_runaway_10keV": n_runaway,
                "weighted_runaway_100keV": n_runaway100,
                "weighted_electrons_ge_marker_cutoff": n_marker,
                "weighted_electrons_ge_high_energy_cutoff": n_high_energy,
                "weighted_electrons_lt_low_energy_cutoff": n_low_energy,
                "macro_particles_total": macro_total,
                "macro_runaway_10keV": macro_runaway10,
                "macro_runaway_100keV": macro_runaway100,
                "macro_electrons_ge_marker_cutoff": macro_marker,
                "macro_electrons_ge_high_energy_cutoff": macro_high_energy,
                "macro_electrons_lt_low_energy_cutoff": macro_low_energy,
                "n_electrons_total": n_total,
                "n_runaway_10keV": n_runaway,
                "n_runaway_100keV": n_runaway100,
                "n_electrons_ge_1keV": n_marker,
                "n_electrons_ge_1MeV": n_high_energy,
                "n_electrons_lt_1keV": n_low_energy,
                "mean_energy_eV_10keV": float(np.average(energy[runaway10], weights=w10))
                if w10.size
                else "",
                "mean_z_m_10keV": float(np.average(z[runaway10], weights=w10))
                if w10.size
                else "",
                "max_z_m_10keV": float(np.max(z[runaway10])) if w10.size else "",
                "max_energy_eV": float(np.max(energy)) if energy.size else "",
                "mean_pperp_over_abs_pz_10keV": float(
                    np.average(p_perp_10 / pz_abs_10, weights=w10)
                )
                if w10.size
                else "",
                "delta_weighted_electrons_total": delta_total,
                "delta_weighted_runaway_10keV": delta_runaway,
                "delta_electrons_total": delta_total,
                "delta_runaway_10keV": delta_runaway,
                "particle_count": macro_total,
            }
        )
        final_particles = (x, y, z, ux, uy, uz, energy, w, int(iteration))

    write_csv(out / "runaway_timeseries.csv", rows)
    write_csv(
        out / "electron_population_timeseries.csv",
        [
            {
                "iteration": row["iteration"],
                "time_s": row["time_s"],
                "weighted_electrons_total": row["weighted_electrons_total"],
                "weighted_runaway_10keV": row["weighted_runaway_10keV"],
                "weighted_runaway_100keV": row["weighted_runaway_100keV"],
                "weighted_electrons_ge_marker_cutoff": row[
                    "weighted_electrons_ge_marker_cutoff"
                ],
                "weighted_electrons_ge_high_energy_cutoff": row[
                    "weighted_electrons_ge_high_energy_cutoff"
                ],
                "weighted_electrons_lt_low_energy_cutoff": row[
                    "weighted_electrons_lt_low_energy_cutoff"
                ],
                "macro_particles_total": row["macro_particles_total"],
                "macro_runaway_10keV": row["macro_runaway_10keV"],
                "macro_runaway_100keV": row["macro_runaway_100keV"],
                "macro_electrons_ge_marker_cutoff": row[
                    "macro_electrons_ge_marker_cutoff"
                ],
                "macro_electrons_ge_high_energy_cutoff": row[
                    "macro_electrons_ge_high_energy_cutoff"
                ],
                "macro_electrons_lt_low_energy_cutoff": row[
                    "macro_electrons_lt_low_energy_cutoff"
                ],
                "n_electrons_total": row["n_electrons_total"],
                "n_runaway_10keV": row["n_runaway_10keV"],
                "n_runaway_100keV": row["n_runaway_100keV"],
                "n_electrons_ge_1keV": row["n_electrons_ge_1keV"],
                "n_electrons_ge_1MeV": row["n_electrons_ge_1MeV"],
                "n_electrons_lt_1keV": row["n_electrons_lt_1keV"],
                "delta_weighted_electrons_total": row[
                    "delta_weighted_electrons_total"
                ],
                "delta_weighted_runaway_10keV": row[
                    "delta_weighted_runaway_10keV"
                ],
                "delta_electrons_total": row["delta_electrons_total"],
                "delta_runaway_10keV": row["delta_runaway_10keV"],
                "particle_count": row["particle_count"],
            }
            for row in rows
        ],
    )
    write_csv(
        out / "gourbin_comparison_observables.csv",
        [
            {
                "iteration": row["iteration"],
                "time_s": row["time_s"],
                "weighted_electrons_total": row["weighted_electrons_total"],
                "macro_particles_total": row["macro_particles_total"],
                "weighted_electrons_lt_low_energy_cutoff": row[
                    "weighted_electrons_lt_low_energy_cutoff"
                ],
                "macro_electrons_lt_low_energy_cutoff": row[
                    "macro_electrons_lt_low_energy_cutoff"
                ],
                "weighted_electrons_ge_marker_cutoff": row[
                    "weighted_electrons_ge_marker_cutoff"
                ],
                "macro_electrons_ge_marker_cutoff": row[
                    "macro_electrons_ge_marker_cutoff"
                ],
                "weighted_electrons_ge_high_energy_cutoff": row[
                    "weighted_electrons_ge_high_energy_cutoff"
                ],
                "macro_electrons_ge_high_energy_cutoff": row[
                    "macro_electrons_ge_high_energy_cutoff"
                ],
                "weighted_runaway_10keV": row["weighted_runaway_10keV"],
                "weighted_runaway_100keV": row["weighted_runaway_100keV"],
                "max_energy_eV": row["max_energy_eV"],
            }
            for row in rows
        ],
    )
    if rows:
        first_total = float(rows[0]["weighted_electrons_total"])
        final_total = float(rows[-1]["weighted_electrons_total"])
        first_runaway = float(rows[0]["weighted_runaway_10keV"])
        final_runaway = float(rows[-1]["weighted_runaway_10keV"])
        first_high_energy = float(rows[0]["weighted_electrons_ge_high_energy_cutoff"])
        final_high_energy = float(rows[-1]["weighted_electrons_ge_high_energy_cutoff"])
        first_low_energy = float(rows[0]["weighted_electrons_lt_low_energy_cutoff"])
        final_low_energy = float(rows[-1]["weighted_electrons_lt_low_energy_cutoff"])
        population_summary = {
            "initial_weighted_electrons_total": first_total,
            "final_weighted_electrons_total": final_total,
            "initial_weighted_runaway_10keV": first_runaway,
            "final_weighted_runaway_10keV": final_runaway,
            "marker_cutoff_eV": float(args.marker_cutoff_ev),
            "high_energy_cutoff_eV": float(args.high_energy_cutoff_ev),
            "low_energy_cutoff_eV": float(args.low_energy_cutoff_ev),
            "initial_weighted_electrons_ge_high_energy_cutoff": first_high_energy,
            "final_weighted_electrons_ge_high_energy_cutoff": final_high_energy,
            "initial_weighted_electrons_lt_low_energy_cutoff": first_low_energy,
            "final_weighted_electrons_lt_low_energy_cutoff": final_low_energy,
            "initial_macro_particles_total": int(rows[0]["macro_particles_total"]),
            "final_macro_particles_total": int(rows[-1]["macro_particles_total"]),
            "initial_macro_runaway_10keV": int(rows[0]["macro_runaway_10keV"]),
            "final_macro_runaway_10keV": int(rows[-1]["macro_runaway_10keV"]),
            "initial_macro_electrons_ge_high_energy_cutoff": int(
                rows[0]["macro_electrons_ge_high_energy_cutoff"]
            ),
            "final_macro_electrons_ge_high_energy_cutoff": int(
                rows[-1]["macro_electrons_ge_high_energy_cutoff"]
            ),
            "initial_macro_electrons_lt_low_energy_cutoff": int(
                rows[0]["macro_electrons_lt_low_energy_cutoff"]
            ),
            "final_macro_electrons_lt_low_energy_cutoff": int(
                rows[-1]["macro_electrons_lt_low_energy_cutoff"]
            ),
            "initial_total_electrons": first_total,
            "final_total_electrons": final_total,
            "initial_runaway_10keV": first_runaway,
            "final_runaway_10keV": final_runaway,
            "initial_electrons_ge_1MeV": first_high_energy,
            "final_electrons_ge_1MeV": final_high_energy,
            "initial_electrons_lt_1keV": first_low_energy,
            "final_electrons_lt_1keV": final_low_energy,
            "population_multiplier": final_total / first_total
            if first_total > 0.0
            else "",
            "population_efolds": float(np.log(final_total / first_total))
            if first_total > 0.0 and final_total > 0.0
            else "",
            "runaway_10keV_multiplier": final_runaway / first_runaway
            if first_runaway > 0.0
            else "",
            "runaway_10keV_efolds": float(np.log(final_runaway / first_runaway))
            if first_runaway > 0.0 and final_runaway > 0.0
            else "",
            "high_energy_multiplier": final_high_energy / first_high_energy
            if first_high_energy > 0.0
            else "",
            "high_energy_efolds": float(np.log(final_high_energy / first_high_energy))
            if first_high_energy > 0.0 and final_high_energy > 0.0
            else "",
            "self_quenching_evaluable_from_this_deck": deck_summary[
                "self_quenching_evaluable_from_this_deck"
            ],
            "prescribed_field_transport_only": deck_summary[
                "prescribed_field_transport_only"
            ],
        }
        if args.domain_length_m is not None:
            population_summary["domain_length_m"] = float(args.domain_length_m)
            efolds = population_summary["population_efolds"]
            population_summary["domain_length_per_population_efold_m"] = (
                float(args.domain_length_m) / efolds if efolds else ""
            )
        (out / "population_growth_summary.json").write_text(
            json.dumps(population_summary, indent=2) + "\n", encoding="utf-8"
        )
        comparison_summary = {
            "assessment_kind": "independent_or_semi_independent_warpx_observables",
            "assessment_scope": (
                "prescribed-field avalanche transport"
                if deck_summary["prescribed_field_transport_only"]
                else "field-coupled avalanche and field-feedback diagnostics"
            ),
            "same_physical_setup_as_gourbin_2024": "not_determined_by_analyzer",
            "same_setup_notes": [
                "This analyzer reports Gourbin-like observables for the supplied WarpX deck.",
                "Whether the deck itself matches the paper setup is recorded in warpx_deck_capability_summary.json.",
                "A separate case manifest should certify altitude, geometry, field region, source, and macro-particle weights.",
            ],
            "thresholds_eV": {
                "low_energy_electrons_lt": float(args.low_energy_cutoff_ev),
                "energetic_marker_electrons_ge": float(args.marker_cutoff_ev),
                "high_energy_electrons_ge": float(args.high_energy_cutoff_ev),
            },
            "weighted_macro_particle_policy": (
                "physical electron counts are sums of particle weights; macro counts "
                "are reported separately"
            ),
            "population_growth_summary": population_summary,
            "deck_capability_summary": deck_summary,
            "field_quenching_assessment": {
                "evaluable": deck_summary[
                    "self_quenching_evaluable_from_this_deck"
                ],
                "conclusion": (
                    "field feedback diagnostics are present"
                    if deck_summary["self_quenching_evaluable_from_this_deck"]
                    else "field collapse/self-quenching cannot be assessed from this deck"
                ),
                "reasons": deck_summary.get("reasons", []),
            },
            "photon_assessment": {
                "photon_species_detected": "photons" in deck_summary.get("species", []),
                "conclusion": (
                    "photon macro-particle counts can be compared if diagnostics include them"
                    if "photons" in deck_summary.get("species", [])
                    else "photon production cannot be assessed from this electron-only deck"
                ),
            },
        }
        (out / "gourbin_independent_observables.json").write_text(
            json.dumps(comparison_summary, indent=2) + "\n", encoding="utf-8"
        )

    heatmap_rows: list[dict] = []
    heatmap_matrix = None
    heatmap_edges = None
    heatmap_iterations = [
        (int(row["iteration"]), float(row["time_s"]))
        for row in rows
        if int(row["particle_count"]) > 0
    ]
    if heatmap_iterations:
        zmax = args.zmax_m if args.zmax_m is not None else observed_zmax
        zmax = max(zmax, 1.0e-12)
        heatmap_edges = np.linspace(args.zmin_m, zmax, args.z_bins + 1)
        heatmap_matrix = np.zeros((len(heatmap_iterations), args.z_bins))
        for row_index, (iteration, time_s) in enumerate(heatmap_iterations):
            try:
                z, w = ts.get_particle(
                    ["z", "w"],
                    species=args.species,
                    iteration=iteration,
                    plot=False,
                )
            except Exception:
                z = np.array([])
                w = np.array([])
            counts, _ = np.histogram(z, bins=heatmap_edges, weights=w)
            heatmap_matrix[row_index, :] = counts
            centers = 0.5 * (heatmap_edges[:-1] + heatmap_edges[1:])
            for center, count in zip(centers, counts):
                heatmap_rows.append(
                    {
                        "iteration": iteration,
                        "time_s": time_s,
                        "z_m": float(center),
                        "weighted_electron_count": float(count),
                    }
                )
        write_csv(out / "time_z_population_density.csv", heatmap_rows)

    fit_summary = {}
    if final_particles is not None:
        x, y, z, ux, uy, uz, energy, w, iteration = final_particles
        mask = energy > args.cutoff_ev
        if np.any(mask):
            z_run = z[mask]
            w_run = w[mask]
            zmin = float(np.min(z_run))
            zmax = float(np.max(z_run))
            edges = np.linspace(zmin, zmax, args.z_bins + 1)
            counts, edges = np.histogram(z_run, bins=edges, weights=w_run)
            centers = 0.5 * (edges[:-1] + edges[1:])
            lower = zmin + args.fit_min_fraction * (zmax - zmin)
            upper = zmin + args.fit_max_fraction * (zmax - zmin)
            fit_mask = (counts > 0.0) & (centers >= lower) & (centers <= upper)
            hist_rows = [
                {"z_m": float(c), "weighted_count": float(n)}
                for c, n in zip(centers, counts)
            ]
            write_csv(out / "z_histogram_final.csv", hist_rows)
            if np.count_nonzero(fit_mask) >= 3:
                slope, intercept = np.polyfit(centers[fit_mask], np.log(counts[fit_mask]), 1)
                fit_summary = {
                    "iteration": iteration,
                    "fit_z_min_m": float(lower),
                    "fit_z_max_m": float(upper),
                    "slope_1_per_m": float(slope),
                    "avalanche_length_m": float(1.0 / slope) if slope > 0 else "",
                    "intercept": float(intercept),
                    "fit_points": int(np.count_nonzero(fit_mask)),
                }
                write_csv(out / "avalanche_fit.csv", [fit_summary])

            energy_edges = np.logspace(4.0, 8.0, args.energy_bins + 1)
            energy_counts, energy_edges = np.histogram(
                energy[mask], bins=energy_edges, weights=w[mask]
            )
            energy_rows = [
                {
                    "energy_lo_eV": float(lo),
                    "energy_hi_eV": float(hi),
                    "weighted_count": float(count),
                }
                for lo, hi, count in zip(
                    energy_edges[:-1], energy_edges[1:], energy_counts
                )
            ]
            write_csv(out / "energy_spectrum_final.csv", energy_rows)

            p_perp = np.sqrt(ux[mask] * ux[mask] + uy[mask] * uy[mask])
            pz_abs = np.maximum(np.abs(uz[mask]), 1.0e-30)
            ratio = p_perp / pz_abs
            ratio_edges = np.linspace(0.0, max(float(np.max(ratio)), 1.0e-6), 41)
            ratio_counts, ratio_edges = np.histogram(ratio, bins=ratio_edges, weights=w[mask])
            angular_rows = [
                {
                    "pperp_over_abs_pz_lo": float(lo),
                    "pperp_over_abs_pz_hi": float(hi),
                    "weighted_count": float(count),
                }
                for lo, hi, count in zip(
                    ratio_edges[:-1], ratio_edges[1:], ratio_counts
                )
            ]
            write_csv(out / "angular_spread_final.csv", angular_rows)

            summary = summarize_particles(ux, uy, uz, z, w, energy, args.cutoff_ev)
            summary.update(
                {
                    "iteration": int(iteration),
                    "cutoff_ev": float(args.cutoff_ev),
                    "marker_cutoff_eV": float(args.marker_cutoff_ev),
                    "high_energy_cutoff_eV": float(args.high_energy_cutoff_ev),
                    "low_energy_cutoff_eV": float(args.low_energy_cutoff_ev),
                    "weighted_electrons_ge_marker_cutoff": float(
                        np.sum(w[energy >= args.marker_cutoff_ev])
                    ),
                    "weighted_electrons_ge_high_energy_cutoff": float(
                        np.sum(w[energy >= args.high_energy_cutoff_ev])
                    ),
                    "weighted_electrons_lt_low_energy_cutoff": float(
                        np.sum(w[energy < args.low_energy_cutoff_ev])
                    ),
                    "macro_electrons_ge_marker_cutoff": int(
                        np.count_nonzero(energy >= args.marker_cutoff_ev)
                    ),
                    "macro_electrons_ge_high_energy_cutoff": int(
                        np.count_nonzero(energy >= args.high_energy_cutoff_ev)
                    ),
                    "macro_electrons_lt_low_energy_cutoff": int(
                        np.count_nonzero(energy < args.low_energy_cutoff_ev)
                    ),
                    "self_quenching_evaluable_from_this_deck": deck_summary[
                        "self_quenching_evaluable_from_this_deck"
                    ],
                    "x_min_m": float(np.min(x)) if x.size else "",
                    "x_max_m": float(np.max(x)) if x.size else "",
                    "y_min_m": float(np.min(y)) if y.size else "",
                    "y_max_m": float(np.max(y)) if y.size else "",
                    "fit_avalanche_length_m": fit_summary.get(
                        "avalanche_length_m", ""
                    ),
                }
            )
            (out / "final_particle_summary.json").write_text(
                json.dumps(summary, indent=2) + "\n", encoding="utf-8"
            )

    try:
        import matplotlib.pyplot as plt

        if rows:
            fig, ax = plt.subplots(figsize=(8, 4.5), dpi=160)
            ax.plot(
                [row["time_s"] for row in rows],
                [row["n_runaway_10keV"] for row in rows],
                label="K > 10 keV",
            )
            ax.plot(
                [row["time_s"] for row in rows],
                [row["n_runaway_100keV"] for row in rows],
                label="K > 100 keV",
            )
            ax.set_yscale("log")
            ax.set_xlabel("time [s]")
            ax.set_ylabel("weighted electron count")
            ax.legend()
            fig.tight_layout()
            fig.savefig(out / "runaway_timeseries.png")
            plt.close(fig)

            fig, ax = plt.subplots(figsize=(8.5, 4.8), dpi=180)
            times = np.array([row["time_s"] for row in rows], dtype=float)
            total = np.array([row["n_electrons_total"] for row in rows], dtype=float)
            run10 = np.array([row["n_runaway_10keV"] for row in rows], dtype=float)
            run100 = np.array([row["n_runaway_100keV"] for row in rows], dtype=float)
            high = np.array([row["n_electrons_ge_1MeV"] for row in rows], dtype=float)
            ax.plot(times, np.maximum(total, 1.0e-30), label="all electrons", linewidth=2.2)
            ax.plot(times, np.maximum(run10, 1.0e-30), label="K > 10 keV", linewidth=1.7)
            ax.plot(times, np.maximum(run100, 1.0e-30), label="K > 100 keV", linewidth=1.7)
            ax.plot(times, np.maximum(high, 1.0e-30), label="K >= 1 MeV", linewidth=1.7)
            ax.scatter(times[0], max(total[0], 1.0e-30), s=26, color="black", zorder=5)
            ax.scatter(times[-1], max(total[-1], 1.0e-30), s=26, color="black", zorder=5)
            ax.annotate(
                f"{total[0]:.0f}",
                xy=(times[0], max(total[0], 1.0e-30)),
                xytext=(6, 8),
                textcoords="offset points",
                fontsize=8,
            )
            ax.annotate(
                f"{total[-1]:.0f}",
                xy=(times[-1], max(total[-1], 1.0e-30)),
                xytext=(-34, 8),
                textcoords="offset points",
                fontsize=8,
            )
            ax.set_yscale("log")
            ax.set_xlabel("time [s]")
            ax.set_ylabel("weighted electron count")
            ax.legend()
            fig.tight_layout()
            fig.savefig(out / "electron_population_time.png")
            plt.close(fig)

        if heatmap_matrix is not None and heatmap_edges is not None and heatmap_iterations:
            fig, ax = plt.subplots(figsize=(8.5, 4.8), dpi=180)
            times = np.array([time_s for _, time_s in heatmap_iterations], dtype=float)
            values = np.log10(np.maximum(heatmap_matrix.T, 1.0e-12))
            image = ax.imshow(
                values,
                origin="lower",
                aspect="auto",
                extent=[
                    float(times[0]),
                    float(times[-1]),
                    float(heatmap_edges[0]),
                    float(heatmap_edges[-1]),
                ],
                cmap="viridis",
            )
            ax.set_xlabel("time [s]")
            ax.set_ylabel("z [m]")
            cbar = fig.colorbar(image, ax=ax)
            cbar.set_label("log10 weighted electrons / z bin")
            fig.tight_layout()
            fig.savefig(out / "electron_population_time_z.png")
            plt.close(fig)

        if rows and args.snapshot_frames > 0:
            from matplotlib.colors import LogNorm

            times = np.array([row["time_s"] for row in rows], dtype=float)
            total = np.array([row["n_electrons_total"] for row in rows], dtype=float)
            iterations = np.array([row["iteration"] for row in rows], dtype=int)
            macros = np.array([row["macro_particles_total"] for row in rows], dtype=int)
            selected = select_log_population_frames(times, total, args.snapshot_frames)
            if selected:
                zmax = args.zmax_m if args.zmax_m is not None else observed_zmax
                zmax = max(zmax, 1.0e-12)
                z_edges = np.linspace(args.zmin_m, zmax, args.snapshot_z_bins + 1)
                x_edges = np.linspace(
                    args.snapshot_xmin_m,
                    args.snapshot_xmax_m,
                    args.snapshot_x_bins + 1,
                )
                snapshots = []
                max_bin_count = 1.0
                for idx in selected:
                    iteration = int(iterations[idx])
                    try:
                        x, z, w = ts.get_particle(
                            ["x", "z", "w"],
                            species=args.species,
                            iteration=iteration,
                            plot=False,
                        )
                    except Exception:
                        x = np.array([])
                        z = np.array([])
                        w = np.array([])
                    hist, _, _ = np.histogram2d(
                        z, x, bins=[z_edges, x_edges], weights=w
                    )
                    if hist.size:
                        max_bin_count = max(max_bin_count, float(np.max(hist)))
                    snapshots.append((idx, x, z, hist))

                snapshot_rows = [
                    {
                        "panel": panel + 1,
                        "iteration": int(iterations[idx]),
                        "time_s": float(times[idx]),
                        "weighted_electron_count": float(total[idx]),
                        "macro_particle_count": int(macros[idx]),
                    }
                    for panel, idx in enumerate(selected)
                ]
                write_csv(out / "electron_population_snapshots_3x3_frames.csv", snapshot_rows)

                n_cols = 3
                n_rows = int(np.ceil(args.snapshot_frames / n_cols))
                fig, axes = plt.subplots(
                    n_rows,
                    n_cols,
                    figsize=(13.8, 10.0),
                    dpi=180,
                    sharex=True,
                    sharey=True,
                )
                axes_flat = np.ravel(axes)
                norm = LogNorm(vmin=1.0, vmax=max(max_bin_count, 1.0))
                mesh = None
                for panel, ax in enumerate(axes_flat):
                    if panel >= len(snapshots):
                        ax.axis("off")
                        continue
                    idx, x, z, hist = snapshots[panel]
                    mesh = ax.pcolormesh(
                        z_edges,
                        x_edges,
                        hist.T,
                        cmap="magma",
                        norm=norm,
                        shading="auto",
                    )
                    if macros[idx] <= args.snapshot_scatter_macro_limit:
                        ax.scatter(z, x, s=8, c="#7df9ff", linewidths=0.0, alpha=0.8)
                    ax.set_title(
                        f"t={times[idx] * 1e6:.2f} us | "
                        f"Nw={total[idx]:.3g} | mp={macros[idx]}",
                        fontsize=8,
                    )
                    ax.set_xlim(args.zmin_m, zmax)
                    ax.set_ylim(args.snapshot_xmin_m, args.snapshot_xmax_m)
                    ax.grid(color="white", alpha=0.08, linewidth=0.5)

                axes_grid = np.asarray(axes)
                for ax in axes_grid[-1, :]:
                    ax.set_xlabel("z [m]")
                for ax in axes_grid[:, 0]:
                    ax.set_ylabel("x [m]")
                fig.suptitle(
                    "Weighted Electron Population Evolution, Projected x-z",
                    fontsize=14,
                )
                fig.subplots_adjust(
                    left=0.07,
                    right=0.88,
                    bottom=0.07,
                    top=0.92,
                    wspace=0.14,
                    hspace=0.24,
                )
                if mesh is not None:
                    cbar_ax = fig.add_axes([0.905, 0.16, 0.018, 0.66])
                    cbar = fig.colorbar(mesh, cax=cbar_ax)
                    cbar.set_label("weighted electrons / x-z bin")
                fig.savefig(out / "electron_population_snapshots_3x3.png")
                plt.close(fig)
    except Exception as exc:
        print(f"Plotting skipped: {exc}")

    print(f"Wrote analysis products to {out}")
    if fit_summary:
        print("Fitted avalanche length [m]:", fit_summary["avalanche_length_m"])


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("diag_path", type=Path, help="Path to diags/diag1")
    parser.add_argument("--species", default="electrons")
    parser.add_argument("--cutoff-ev", type=float, default=10_000.0)
    parser.add_argument("--marker-cutoff-ev", type=float, default=1_000.0)
    parser.add_argument("--high-energy-cutoff-ev", type=float, default=1_000_000.0)
    parser.add_argument("--low-energy-cutoff-ev", type=float, default=1_000.0)
    parser.add_argument("--z-bins", type=int, default=64)
    parser.add_argument("--zmin-m", type=float, default=0.0)
    parser.add_argument("--zmax-m", type=float, default=None)
    parser.add_argument("--domain-length-m", type=float, default=None)
    parser.add_argument("--energy-bins", type=int, default=64)
    parser.add_argument("--fit-min-fraction", type=float, default=0.2)
    parser.add_argument("--fit-max-fraction", type=float, default=0.8)
    parser.add_argument("--max-iteration", type=int, default=None)
    parser.add_argument("--input-file", type=Path, default=None)
    parser.add_argument("--snapshot-frames", type=int, default=9)
    parser.add_argument("--snapshot-xmin-m", type=float, default=-50.0)
    parser.add_argument("--snapshot-xmax-m", type=float, default=50.0)
    parser.add_argument("--snapshot-x-bins", type=int, default=80)
    parser.add_argument("--snapshot-z-bins", type=int, default=100)
    parser.add_argument("--snapshot-scatter-macro-limit", type=int, default=250)
    parser.add_argument("--output-dir", type=Path, default=Path("results/openpmd_analysis"))
    analyze(parser.parse_args())


if __name__ == "__main__":
    main()
