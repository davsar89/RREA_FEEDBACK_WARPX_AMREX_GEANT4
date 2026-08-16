# Quasi-Electrostatic Field-Collapse Validity Failure

## Second-pass audited diagnosis and step-by-step remediation guide

**Repository basis:** supplied `rrea_warpx_amrex` code bundle, Git commit `e5c4a37`  
**Pinned upstream basis:** WarpX commit `8f3ee117692d653904fdb096dcbb3647554d143e`  
**Audit status:** second-pass source audit completed against the supplied bundle and the pinned WarpX source  
**Document type:** external working design note, not an implementation claim  
**Primary issue:** the collapse phase is advanced by a global conductivity–Poisson solve even when the run's own timescale diagnostic places field communication far outside the quasi-electrostatic ordering  
**Scope of proposed repair:** finite-speed field evolution inside the existing axisymmetric `RZ, m=0` model  
**Not repaired by this work:** missing 3D structure, geomagnetic deflection, field-independent low-energy closure, collapse-phase macroparticle convergence, seed-normalization dependence, and transport-cutoff/model limitations

> **Repository-policy note**
>
> `AGENTS.md` says not to retain migration plans in the tracked repository and says to preserve the current monolithic `RreaWarpXCoupling.cpp` unless the user explicitly changes that architecture. Treat this file as an external working design and review artifact. When implementation lands, move the durable facts into the canonical architecture/run documents and delete or archive this working note outside the tracked tree.

---

## Verification legend

This edition distinguishes four statement classes:

- **Observed in the supplied bundle** — directly present in source, configuration, tests, or repository documentation.
- **Verified in pinned WarpX** — checked against commit `8f3ee117...`.
- **Derived** — arithmetic or a direct mathematical consequence of observed inputs.
- **Proposed** — a design choice that still requires implementation and validation.

Terms are used strictly:

- **QE ordering supported** means the selected timescale ratio is comfortably below a repository policy threshold.
- **Outside QE ordering** means the ratio is at or above the chosen outside-scope threshold.
- **Validated** is reserved for a result that has passed an explicit independent benchmark/convergence program. A timescale ratio alone never validates collapse or radio timing.

---

# Executive conclusion

The current conductivity–Poisson implementation is internally disciplined. It uses physical face conductivities, freezes the old carrier state, Picard-iterates donor selection, commits the exact accepted face fluxes, and checks charge continuity and Gauss consistency.

The critical problem is the equation class: the field is recomputed by a global elliptic solve. That solve communicates changes across the connected mesh during one field update. It is appropriate only when electromagnetic communication across the relevant structure is much faster than material field evolution.

For the documented **v9** example—not every present or future run—the repository reports:

\[
\varepsilon_{\mathrm{src,legacy}}\sim 140,\qquad
\varepsilon_{\mathrm{dom}}\sim 280,
\]

with a minimum fluid Maxwell time of about \(146\ \mathrm{ns}\), a \(12.2\ \mathrm{km}\) mesh diagonal, and a \(40.7\ \mu\mathrm{s}\) domain light-crossing time. The repository itself concludes that collapse-phase field redistribution timing is **model-conditioned, not demonstrated**.

That conclusion survives the second audit. However, the first version of this guide contained important design mistakes. The corrected conclusions are:

1. **The QE metric identifies a serious model-form violation, but it does not by itself validate any run when small.**
2. **The existing source metric is not uniformly conservative.** It uses a one-sided radial extent (`max_r_m`, not a diameter), energetic-particle geometry, and the domain-minimum fluid Maxwell time.
3. **A full Maxwell branch remains the appropriate scientific direction, but the material update cannot yet be assumed local.** The existing finite-volume fluid faces do not component-align with WarpX's RZ Yee current locations.
4. **Stock WarpX kinetic current deposition cannot be adopted blindly.** RREA changes charged worldlines, births, deaths, demotions, annihilations, and endpoint handling after the WarpX push.
5. **WarpX 26.06 FDTD PML is not available in RZ.** The pinned source aborts. The supported first absorbing boundary for RZ Yee is Silver–Mueller; PML requires additional implementation or a different solver path.
6. **The field model belongs in checkpoint/configuration identity; run-derived QE status does not.** QE status is diagnostic/provenance state.
7. **The existing monolithic coupling architecture should be preserved unless explicitly changed.** Pure AMReX helper kernels may be added, but the integration façade remains `RreaWarpXCoupling.cpp`.

The first safe implementation objective is therefore not “turn on Maxwell plus a local damping kernel.” It is:

> establish a charge/current-compatible RZ Maxwell discretization and exact post-transport current history, then select the material coupling algorithm that those discrete layouts actually permit.

---

# Part I — The existing model and the exact failure

## 1. Current per-step model

The production field/fluid step solves, schematically,

\[
-\nabla\cdot\left[
(\varepsilon_0+\Delta t\,\sigma_f)\nabla\phi^{n+1}
\right]
=
\rho_{\mathrm{material}}^*
+
\rho_{\mathrm{external}},
\]

and then constructs

\[
\mathbf E^{n+1}=-\nabla\phi^{n+1}.
\]

In the current production path:

- direct energetic-particle charge is deposited after the pushed particles have undergone the RREA post-push material update;
- low-energy event sources are normalized and handed to the fluid;
- fluid chemistry is advanced;
- old carrier densities are frozen for the drift step;
- physical face donors, species number fluxes, and face conductivity are built;
- the elliptic solve is Picard-iterated until the donor/current fixed point is confirmed;
- the exact accepted species face fluxes advance the fluid densities;
- reaction charge, face-current identity, finite-volume charge continuity, and post-drift Gauss consistency are checked.

Relevant supplied files:

- `native_amrex_rrea/src/ConductivityPoissonSolver.cpp`
- `native_amrex_rrea/src/RreaAmrexAdvance.cpp`
- `native_amrex_rrea/src/LowEnergyFluidFaceTransport.cpp`
- `native_amrex_rrea/warpx_overlay/Source/Rrea/RreaWarpXCoupling.cpp`
- `docs/RREA_WARPX_AMREX_ARCHITECTURE_GUIDE.tex`

This is not a claim that the solver is numerically careless. The defect is a model-form limitation.

## 2. Why an elliptic update is the wrong collapse model when the clocks reverse

Poisson's equation is elliptic. Its solution at one location depends on charge, coefficients, and boundary conditions over the connected domain. A conductivity or charge change in one region can therefore alter the solved potential throughout the mesh during that same update.

A quasi-electrostatic model is justified when the physical electromagnetic communication time is negligible compared with the material evolution time. Define

\[
t_{\mathrm{light}}=\frac{L}{c},
\qquad
\tau_m=\frac{\varepsilon_0}{\sigma},
\qquad
\varepsilon_{\mathrm{QE}}=\frac{L}{c\tau_m}.
\]

Interpretation:

- \(\varepsilon_{\mathrm{QE}}\ll1\): communication is fast compared with material evolution; QE ordering may be defensible.
- \(\varepsilon_{\mathrm{QE}}\sim1\): propagation and material evolution compete; QE timing is uncontrolled.
- \(\varepsilon_{\mathrm{QE}}\gg1\): a global same-step field response is outside the intended ordering.

The policy numbers `0.1` and `1.0` used later are engineering gates, not constants of nature.

## 3. Checked arithmetic for the documented v9 example

For the documented geometry:

\[
L_{\mathrm{dom}}
=
\sqrt{(7000\ \mathrm{m})^2+(10000\ \mathrm{m})^2}
=
12206.6\ \mathrm{m}.
\]

Thus

\[
t_{\mathrm{light,dom}}
=
\frac{12206.6}{299792458}
=
40.7167\ \mu\mathrm{s}.
\]

With \(\tau_{m,\min}=146\ \mathrm{ns}=0.146\ \mu\mathrm{s}\),

\[
\varepsilon_{\mathrm{dom}}
=
\frac{40.7167}{0.146}
=
278.88.
\]

The architecture document rounds this to about 280. It also reports a legacy energetic-source metric near 140 at \(56\ \mu\mathrm{s}\).

The exact values belong to the cited v9 capture. Every new run must compute its own time-dependent metrics.

## 4. What the violation does and does not imply

The diagnostic does **not** prove that all screening is fictitious. A conducting plasma can physically reduce its local total field.

It does show that the current model cannot establish the timing of coordinated redistribution over the selected length scale. The outputs most exposed are:

- collapse onset and duration;
- screening-front trajectory;
- source-wide coordination;
- rebound timing;
- oscillations tied to global redistribution;
- peak current moment and its derivative;
- radio phase and spectrum;
- feedback timing when particles encounter a field that changed non-causally over long distances.

Early prescribed-field transport and local collision bookkeeping can remain useful, subject to their separate uncertainty bands.

## 5. Why retarded radio post-processing is insufficient

A retarded observer integral can propagate a given current history to a receiver. It cannot reconstruct the different particle trajectories, reaction times, conductivity distribution, and current history that a causal source field would have produced.

Observer retardation is necessary for radiation. It is not a replacement for causal source generation.

---

# Part II — Correct interpretation of the existing QE diagnostic

## 6. What the current helper actually measures

`scripts/compute_rrea_radio_waveform.py::qe_validity()` currently uses:

- `min_tau_m`, the **domain minimum** fluid Maxwell time;
- the mesh diagonal for the domain metric;
- `max(span_z_m, max_r_m)` for the energetic-source metric;
- linear interpolation of the Maxwell time to sparse source-frame times;
- maximum values only;
- report-only behavior.

The source geometry comes from energetic-particle moments. The Maxwell time comes from the low-energy fluid. These are not guaranteed to describe the same spatial region.

A second mismatch is numerical: `min_tau_m` is derived from the cell-centered diagnostic conductivity, while the production elliptic operator uses separately constructed upwind physical **face** conductivity. The cell diagnostic is useful, but it is not exactly the minimum relaxation scale of the operator that changes the field.

## 7. Why the existing source metric is neither a strict bound nor a complete validity test

The first draft described the metric as conservative. That was too broad.

It can overstate the violation because it pairs:

- a global/domain-minimum \(\tau_m\), potentially from a small cell;
- with a much larger source or domain length.

It can also understate radial source size because the implementation uses `max_r_m`, a radius measured from the axis, rather than an end-to-end radial diameter `2*max_r_m`.

It also does not measure:

- onset periods skipped by the source-geometry minimum-macroparticle filter;
- sensitivity to sparse source-frame cadence or to interpolating `tau_m` rather than conductivity/log-timescale near a threshold;
- the minimum/weighted scale of the actual face conductivity used by the field operator;
- conductivity/current-weighted spatial coherence;
- the extent of the low-energy conduction-current source;
- whether the minimum-\(\tau_m\) cell is colocated with the selected length;
- the speed of the actual screening front.

Therefore:

- retain the current metric as a **legacy scale diagnostic**;
- do not call it a rigorous upper or lower bound;
- add separately labeled sensitivity scales;
- keep source and domain statuses separate;
- add colocated current/conductivity diagnostics before using a source metric as a promotion gate.

## 8. Recommended metric set

At minimum report:

0. **Legacy cell-conductivity Maxwell time**, retained for reproducibility, plus a new face/operator material-stiffness diagnostic such as `min_tau_m_face` or `max(dt*sigma_face/eps0)` with a precisely documented reduction.

1. **Legacy energetic-source metric**
   \[
   L_{\mathrm{legacy}}=\max(\mathrm{span}_z,\max r).
   \]

2. **Axis-end-to-end source sensitivity**
   \[
   L_{\mathrm{axis}}=\max(\mathrm{span}_z,2\max r).
   \]

3. **Bounding-box diagonal sensitivity**
   \[
   L_{\mathrm{box}}=\sqrt{\mathrm{span}_z^2+(2\max r)^2}.
   \]

4. **Existing `sigma|Ez|`-weighted fluid-conduction RMS scale**, when available
   \[
   L_{\mathrm{fluid,RMS}}
   =
   2\max(r_{\mathrm{rms,current}},z_{\mathrm{rms,current}}).
   \]
   This is a scale, not a full-extent bound, and it describes the repository's existing vertical-conduction weighting rather than a complete vector-current support.

5. **Domain metric**
   \[
   L_{\mathrm{dom}}=\sqrt{L_r^2+L_z^2}.
   \]

A future stronger metric should compute a conductivity/current-weighted connected-region length and a co-located face/operator relaxation statistic from the same field snapshot. Near policy thresholds, repeat the reduction at higher diagnostic cadence and compare interpolation conventions. Until then, the documented v9 ratios remain legacy cell-conductivity diagnostics rather than exact bounds on the production face operator.

## 9. Status semantics

Recommended metric statuses:

```text
ORDERING_SUPPORTED
MARGINAL_QE
OUTSIDE_QE
UNKNOWN
```

Do not emit a positive “timing validated” flag from a timescale test.

A QE-ordering result is a scope diagnostic, not a validation certificate.

Better fields are:

```text
qe_ordering_status
within_qe_model_scope
separate_validation_required
```

A result can be within QE ordering and still fail for boundaries, resolution, closure, geometry, or implementation errors.

## 10. Source and domain gates must remain separate

Examples:

- A local source-collapse product should emphasize the co-located source/current metric.
- A whole-domain current moment and boundary-sensitive product should also consider the domain metric.
- Missing source geometry must not become a zero-length pass.
- An unavailable metric should become `UNKNOWN`, not `ORDERING_SUPPORTED`.

A product-level gate should declare exactly which metrics it uses **and the source-time interval it analyzes**. A late outside-QE portion of a long capture must not silently invalidate a deliberately early-only artifact, and an early-only gate must not be reused for a later collapse product.

For every required non-domain metric, the gate must state an explicit sampling policy and inspect `sample_count`, `sample_time_min/max`, and maximum sample gap. Sparse or partial frame coverage is not equivalent to a demonstrated pass over the full artifact interval.

---

# Part III — Immediate containment before a Maxwell implementation

## 11. Purpose

Containment does not repair the simulation. It prevents the formally out-of-order interval from becoming an unlabeled prediction.

Required behavior:

- preserve the legacy metric for reproducibility;
- add separately named source/current/domain metrics;
- compute them only over the source-time window used by the artifact;
- never extrapolate conductivity time history;
- record sample coverage and cadence;
- classify ordering without claiming validation;
- fail closed for the metrics required by each product;
- permit only an explicit, watermarked model-scope override.

## 12. Audited QE helper

The following is a proposed replacement for the current report-only helper. It is deliberately written as ordinary Python so it can be tested independently before integration.

```python
from __future__ import annotations

import math
from typing import Any, Iterable, Mapping

import numpy as np

C_LIGHT = 299_792_458.0

# Repository policy thresholds, not universal constants of nature.
QE_WARNING_LIMIT = 0.1
QE_OUTSIDE_LIMIT = 1.0


def _first_sample_at_or_above_s(
    time_s: np.ndarray,
    values: np.ndarray,
    threshold: float,
) -> float:
    """Return the first sampled time at/above threshold, never an interpolated crossing."""
    valid = np.isfinite(time_s) & np.isfinite(values)
    indices = np.flatnonzero(valid & (values >= threshold))
    return math.nan if indices.size == 0 else float(time_s[indices[0]])


def _validate_strict_time(name: str, time_s: np.ndarray) -> None:
    if time_s.ndim != 1:
        raise ValueError(f"{name} time array must be one-dimensional")
    if time_s.size and not np.all(np.isfinite(time_s)):
        raise ValueError(f"{name} time array contains non-finite values")
    if time_s.size > 1 and not np.all(np.diff(time_s) > 0.0):
        raise ValueError(f"{name} time array must be strictly increasing")


def _clip_interpolated_series_to_window(
    time_s: np.ndarray,
    values: np.ndarray,
    analysis_window_s: tuple[float, float],
    *,
    name: str,
) -> tuple[np.ndarray, np.ndarray]:
    """Clip one continuous sampled series without extrapolating.

    Window endpoints are inserted by interpolation when they are bracketed by
    samples. Long internal gaps are not hidden: the returned sampling metadata
    exposes the maximum gap and the product gate must enforce an allowed value.
    """
    if time_s.shape != values.shape:
        raise ValueError(f"{name} time/value arrays must have identical shape")
    _validate_strict_time(name, time_s)

    start_s, stop_s = analysis_window_s
    if not (
        math.isfinite(start_s)
        and math.isfinite(stop_s)
        and stop_s >= start_s
    ):
        raise ValueError("analysis window must be finite and ordered")
    if time_s.size == 0 or start_s < time_s[0] or stop_s > time_s[-1]:
        raise ValueError(
            f"{name} does not cover the requested analysis window without extrapolation"
        )

    interior = time_s[(time_s > start_s) & (time_s < stop_s)]
    clipped_time = np.unique(
        np.concatenate(
            [np.array([start_s]), interior, np.array([stop_s])]
        )
    )
    clipped_values = np.interp(clipped_time, time_s, values)
    return clipped_time, clipped_values


def _sample_metadata(time_s: np.ndarray) -> dict[str, float | int]:
    if time_s.size == 0:
        return {
            "sample_count": 0,
            "sample_time_min_s": math.nan,
            "sample_time_max_s": math.nan,
            "max_sample_gap_s": math.nan,
        }
    return {
        "sample_count": int(time_s.size),
        "sample_time_min_s": float(time_s[0]),
        "sample_time_max_s": float(time_s[-1]),
        "max_sample_gap_s": (
            float(np.max(np.diff(time_s)))
            if time_s.size > 1
            else math.inf
        ),
    }


def _metric_summary(
    time_s: np.ndarray,
    values: np.ndarray,
    length_m: np.ndarray,
    *,
    definition: str,
) -> dict[str, Any]:
    if not (time_s.shape == values.shape == length_m.shape):
        raise ValueError("metric arrays must have identical shape")

    valid = (
        np.isfinite(time_s)
        & np.isfinite(values)
        & np.isfinite(length_m)
        & (values >= 0.0)
        & (length_m >= 0.0)
    )
    if not np.any(valid):
        return {
            "available": False,
            "status": "UNAVAILABLE",
            "definition": definition,
            "max": math.nan,
            "time_of_max_s": math.nan,
            "length_m_at_max": math.nan,
            "first_warning_sample_s": math.nan,
            "first_outside_sample_s": math.nan,
            **_sample_metadata(np.array([], dtype=float)),
        }

    t = time_s[valid]
    v = values[valid]
    length = length_m[valid]
    order = np.argsort(t, kind="stable")
    t, v, length = t[order], v[order], length[order]
    _validate_strict_time(definition, t)

    index = int(np.argmax(v))
    maximum = float(v[index])
    if maximum >= QE_OUTSIDE_LIMIT:
        status = "OUTSIDE_QE_ORDERING"
    elif maximum >= QE_WARNING_LIMIT:
        status = "MARGINAL_QE_ORDERING"
    else:
        status = "WITHIN_QE_ORDERING"

    return {
        "available": True,
        "status": status,
        "definition": definition,
        "max": maximum,
        "time_of_max_s": float(t[index]),
        "length_m_at_max": float(length[index]),
        "first_warning_sample_s": _first_sample_at_or_above_s(
            t, v, QE_WARNING_LIMIT
        ),
        "first_outside_sample_s": _first_sample_at_or_above_s(
            t, v, QE_OUTSIDE_LIMIT
        ),
        **_sample_metadata(t),
    }


def qe_validity_v2(
    reduced: Mapping[str, Any],
    source_geometry: Mapping[str, Any] | None,
    domain_height_m: float,
    domain_radius_m: float,
    *,
    analysis_time_window_s: tuple[float, float] | None = None,
) -> dict[str, Any]:
    """Return separately named QE-ordering diagnostics.

    No returned field claims physical validation. The legacy source definition
    is retained exactly for reproducibility; more physical size sensitivities
    are added beside it rather than silently changing its meaning.
    """
    time_all = np.asarray(reduced["time_s"], dtype=float)
    tau_all = np.asarray(reduced.get("min_tau_m", []), dtype=float)
    if time_all.shape != tau_all.shape:
        raise ValueError("time_s and min_tau_m must have identical shape")
    _validate_strict_time("reduced", time_all)

    # sigma == 0 is represented by a large finite sentinel in the current code.
    usable = (
        np.isfinite(time_all)
        & np.isfinite(tau_all)
        & (tau_all > 0.0)
        & (tau_all < 1.0e299)
    )
    if not np.any(usable):
        return {
            "available": False,
            "definition_version": "qe_validity_v2",
            "field_model": "quasi_electrostatic_conductivity_poisson",
            "overall_status": "UNAVAILABLE",
            "reason": "no usable Maxwell-time samples",
        }

    time_tau = time_all[usable]
    tau = tau_all[usable]
    _validate_strict_time("usable reduced", time_tau)

    if analysis_time_window_s is None:
        analysis_time_window_s = (float(time_tau[0]), float(time_tau[-1]))

    time_domain, tau_domain = _clip_interpolated_series_to_window(
        time_tau,
        tau,
        analysis_time_window_s,
        name="Maxwell-time series",
    )

    if not (
        math.isfinite(domain_height_m)
        and math.isfinite(domain_radius_m)
        and domain_height_m > 0.0
        and domain_radius_m > 0.0
    ):
        raise ValueError("domain extents must be finite and positive")

    domain_length_m = math.hypot(domain_height_m, domain_radius_m)
    domain_length = np.full_like(time_domain, domain_length_m)
    domain_eps = domain_length / (C_LIGHT * tau_domain)

    metrics: dict[str, dict[str, Any]] = {
        "domain": _metric_summary(
            time_domain,
            domain_eps,
            domain_length,
            definition="mesh diagonal / (c * domain-min cell Maxwell time)",
        )
    }

    frames = (source_geometry or {}).get("frames", {})
    frame_time = np.asarray(frames.get("time_s", []), dtype=float)
    if frame_time.size:
        span_z = np.asarray(frames.get("span_z_m", []), dtype=float)
        max_r = np.asarray(frames.get("max_r_m", []), dtype=float)
        if not (frame_time.shape == span_z.shape == max_r.shape):
            raise ValueError("source geometry arrays have inconsistent shapes")
        _validate_strict_time("source geometry", frame_time)

        start_s, stop_s = analysis_time_window_s
        in_window = (frame_time >= start_s) & (frame_time <= stop_s)
        ft = frame_time[in_window]
        sz = span_z[in_window]
        mr = max_r[in_window]

        if ft.size:
            if ft[0] < time_tau[0] or ft[-1] > time_tau[-1]:
                raise ValueError(
                    "source frames exceed Maxwell-time coverage; extrapolation is forbidden"
                )
            tau_at = np.interp(ft, time_tau, tau)

            legacy_length = np.maximum(sz, mr)
            axis_end_to_end = np.maximum(sz, 2.0 * mr)
            bbox_diagonal = np.hypot(sz, 2.0 * mr)

            metrics["source_legacy_one_sided"] = _metric_summary(
                ft,
                legacy_length / (C_LIGHT * tau_at),
                legacy_length,
                definition=(
                    "legacy max(span_z_m, max_r_m) using energetic-source "
                    "geometry and domain-min cell Maxwell time"
                ),
            )
            metrics["source_axis_end_to_end"] = _metric_summary(
                ft,
                axis_end_to_end / (C_LIGHT * tau_at),
                axis_end_to_end,
                definition=(
                    "max(span_z_m, 2*max_r_m) sensitivity using energetic-source "
                    "geometry and domain-min cell Maxwell time"
                ),
            )
            metrics["source_bbox_diagonal"] = _metric_summary(
                ft,
                bbox_diagonal / (C_LIGHT * tau_at),
                bbox_diagonal,
                definition=(
                    "hypot(span_z_m, 2*max_r_m) sensitivity using energetic-source "
                    "geometry and domain-min cell Maxwell time"
                ),
            )

    # Existing reduced outputs can provide a current-weighted scale, although
    # they still pair that scale with the domain-min cell Maxwell time.
    rms_r_all = np.asarray(reduced.get("fluid_current_rms_r_m", []), dtype=float)
    rms_z_all = np.asarray(reduced.get("fluid_current_rms_z_m", []), dtype=float)
    if rms_r_all.shape == time_all.shape and rms_z_all.shape == time_all.shape:
        finite_rms = usable & np.isfinite(rms_r_all) & np.isfinite(rms_z_all)
        if np.any(finite_rms):
            tr = time_all[finite_rms]
            rms_length_all = np.maximum(
                2.0 * np.maximum(rms_r_all[finite_rms], 0.0),
                2.0 * np.maximum(rms_z_all[finite_rms], 0.0),
            )
            tr_clip, length_clip = _clip_interpolated_series_to_window(
                tr,
                rms_length_all,
                analysis_time_window_s,
                name="fluid-current RMS scale",
            )
            tau_at = np.interp(tr_clip, time_tau, tau)
            metrics["fluid_current_rms"] = _metric_summary(
                tr_clip,
                length_clip / (C_LIGHT * tau_at),
                length_clip,
                definition=(
                    "2*max(sigma|Ez|-weighted rms_r, rms_z) paired with "
                    "domain-min cell Maxwell time"
                ),
            )

    available_statuses = [
        metric["status"]
        for metric in metrics.values()
        if metric.get("available")
    ]
    rank = {
        "WITHIN_QE_ORDERING": 0,
        "MARGINAL_QE_ORDERING": 1,
        "OUTSIDE_QE_ORDERING": 2,
    }
    overall_status = (
        max(available_statuses, key=rank.__getitem__)
        if available_statuses
        else "UNAVAILABLE"
    )

    return {
        "available": bool(available_statuses),
        "definition_version": "qe_validity_v2",
        "field_model": "quasi_electrostatic_conductivity_poisson",
        "analysis_time_window_s": [
            float(analysis_time_window_s[0]),
            float(analysis_time_window_s[1]),
        ],
        "warning_threshold": QE_WARNING_LIMIT,
        "outside_threshold": QE_OUTSIDE_LIMIT,
        "overall_status": overall_status,
        "metrics": metrics,
        "tau_m_min_s_in_window": float(np.min(tau_domain)),
        "interpretation": (
            "ordering diagnostic only; a within-ordering result is necessary "
            "but not sufficient evidence of validated timing"
        ),
    }


def require_qe_scope(
    qe: Mapping[str, Any],
    *,
    metric_names: Iterable[str],
    sampling_policy_by_metric: Mapping[str, Mapping[str, float | int]],
    allow_outside_scope: bool,
) -> str | None:
    """Return a watermark or fail closed for one product's source-time scope."""
    failures: list[str] = []
    metrics = qe.get("metrics", {})
    window = qe.get("analysis_time_window_s", [math.nan, math.nan])
    window_start, window_stop = float(window[0]), float(window[1])

    for name in metric_names:
        metric = metrics.get(name)
        if metric is None or not metric.get("available", False):
            failures.append(f"{name}=UNAVAILABLE")
            continue
        if metric["status"] != "WITHIN_QE_ORDERING":
            failures.append(f"{name}={metric['status']}")

        policy = sampling_policy_by_metric.get(name)
        if policy is None:
            failures.append(f"{name}=SAMPLING_POLICY_UNSPECIFIED")
            continue

        min_sample_count = int(policy["min_sample_count"])
        max_sample_gap_s = float(policy["max_sample_gap_s"])
        count = int(metric.get("sample_count", 0))
        gap = float(metric.get("max_sample_gap_s", math.inf))
        t_min = float(metric.get("sample_time_min_s", math.nan))
        t_max = float(metric.get("sample_time_max_s", math.nan))

        if count < min_sample_count:
            failures.append(f"{name}=INSUFFICIENT_SAMPLE_COUNT({count})")
        if not math.isfinite(gap) or gap > max_sample_gap_s:
            failures.append(f"{name}=SAMPLE_GAP({gap:.6g}s)")
        if not (
            math.isfinite(t_min)
            and math.isfinite(t_max)
            and t_min <= window_start + max_sample_gap_s
            and t_max >= window_stop - max_sample_gap_s
        ):
            failures.append(f"{name}=WINDOW_NOT_COVERED_WITHIN_ALLOWED_GAP")

    if not failures:
        return None

    message = "QE scope gate failed: " + "; ".join(failures)
    if not allow_outside_scope:
        raise SystemExit(message)
    return "QE SCOPE NOT ESTABLISHED — MODEL-SCOPE OUTPUT, NOT A PREDICTION"
```

## 13. Interpretation rules

The helper intentionally returns no field named `collapse_timing_validated` or `radio_source_timing_validated`.

A metric with status `WITHIN_QE_ORDERING` means only:

> This selected ratio did not itself demonstrate a breakdown over the selected sampled window.

It does not prove:

- the low-energy closure is correct;
- the boundary is correct;
- the field is converged;
- the source extent is complete;
- particle statistics are converged;
- radio timing is validated.

The time fields are explicitly named `first_warning_sample_s` and `first_outside_sample_s`. They are sampled detection times, not interpolated physical threshold crossings.

## 14. Product-specific scope

Each artifact must state:

1. its source-time window;
2. the required metric names;
3. a sampling policy for every required metric;
4. its response to unavailable data;
5. whether a model-scope override was used.

Examples:

- a local early-time transport diagnostic may require a named compact-source metric over a short interval;
- a whole-domain current moment may require the fluid-current scale and domain metric;
- a radio artifact should require the scale of the current that actually carries the recorded moment, not only the energetic-particle geometry.

No product may silently use `overall_status` as a universal scientific decision.

## 15. Sidecar

Write a machine-readable analysis artifact, for example:

```json
{
  "format": "rrea_field_model_scope_v2",
  "field_model": "quasi_electrostatic_conductivity_poisson",
  "qe_definition_version": "qe_validity_v2",
  "analysis_time_window_s": [0.0, 0.0001],
  "required_metrics": ["fluid_current_rms", "domain"],
  "sampling_policy_by_metric": {
    "fluid_current_rms": {
      "min_sample_count": 20,
      "max_sample_gap_s": 5e-7
    },
    "domain": {
      "min_sample_count": 100,
      "max_sample_gap_s": 2e-7
    }
  },
  "overall_status": "OUTSIDE_QE_ORDERING",
  "first_outside_sample_by_metric_s": {
    "fluid_current_rms": 0.0000123,
    "domain": 0.0000108
  },
  "override_used": true,
  "scope_label": "QE SCOPE NOT ESTABLISHED — MODEL-SCOPE OUTPUT"
}
```

The numeric values above are examples. Actual values must come from the analyzed capture.

This sidecar is analysis provenance. It is not part of the immutable simulation-physics configuration.

## 16. Tests

```python
import numpy as np
import pytest


def test_qe_v2_closed_form_and_labels():
    reduced = {
        "time_s": np.array([0.0, 1.0e-6, 2.0e-6]),
        "min_tau_m": np.array([10.0e-6, 1.0e-6, 0.1e-6]),
        "fluid_current_rms_r_m": np.array([5.0, 5.0, 5.0]),
        "fluid_current_rms_z_m": np.array([15.0, 15.0, 15.0]),
    }
    geometry = {
        "frames": {
            "time_s": np.array([0.0, 1.0e-6, 2.0e-6]),
            "span_z_m": np.array([30.0, 30.0, 30.0]),
            "max_r_m": np.array([10.0, 10.0, 10.0]),
        }
    }

    result = qe_validity_v2(
        reduced,
        geometry,
        300.0,
        400.0,
        analysis_time_window_s=(0.0, 2.0e-6),
    )

    legacy = result["metrics"]["source_legacy_one_sided"]
    axis = result["metrics"]["source_axis_end_to_end"]
    assert legacy["max"] == pytest.approx(30.0 / (C_LIGHT * 0.1e-6))
    assert axis["max"] == pytest.approx(30.0 / (C_LIGHT * 0.1e-6))
    assert "first_outside_sample_s" in legacy
    assert "collapse_timing_validated" not in result


def test_qe_v2_radial_end_to_end_exceeds_legacy_when_radial_dominates():
    reduced = {
        "time_s": np.array([0.0, 1.0e-6]),
        "min_tau_m": np.array([1.0e-6, 1.0e-6]),
    }
    geometry = {
        "frames": {
            "time_s": np.array([0.0, 1.0e-6]),
            "span_z_m": np.array([5.0, 5.0]),
            "max_r_m": np.array([20.0, 20.0]),
        }
    }
    result = qe_validity_v2(reduced, geometry, 100.0, 100.0)
    legacy = result["metrics"]["source_legacy_one_sided"]["max"]
    end_to_end = result["metrics"]["source_axis_end_to_end"]["max"]
    assert end_to_end == pytest.approx(2.0 * legacy)


def test_qe_v2_rejects_extrapolation():
    reduced = {
        "time_s": np.array([0.0, 1.0e-6]),
        "min_tau_m": np.array([1.0e-6, 1.0e-6]),
    }
    with pytest.raises(ValueError, match="without extrapolation"):
        qe_validity_v2(
            reduced,
            None,
            100.0,
            100.0,
            analysis_time_window_s=(-1.0e-6, 1.0e-6),
        )


def test_qe_v2_ignores_sigma_zero_sentinel():
    reduced = {
        "time_s": np.array([0.0, 1.0e-6, 2.0e-6]),
        "min_tau_m": np.array([1.0e300, 1.0e-6, 0.5e-6]),
    }
    result = qe_validity_v2(
        reduced,
        None,
        300.0,
        400.0,
        analysis_time_window_s=(1.0e-6, 2.0e-6),
    )
    assert result["tau_m_min_s_in_window"] == pytest.approx(0.5e-6)


def test_scope_gate_fails_on_unknown_or_sparse_metric():
    qe = {
        "analysis_time_window_s": [0.0, 1.0],
        "metrics": {
            "source": {
                "available": True,
                "status": "WITHIN_QE_ORDERING",
                "sample_count": 1,
                "sample_time_min_s": 0.5,
                "sample_time_max_s": 0.5,
                "max_sample_gap_s": float("inf"),
            }
        },
    }
    with pytest.raises(SystemExit, match="QE scope gate failed"):
        require_qe_scope(
            qe,
            metric_names=["source"],
            sampling_policy_by_metric={
                "source": {"min_sample_count": 2, "max_sample_gap_s": 0.2}
            },
            allow_outside_scope=False,
        )
```

Also test:

- exact legacy-value compatibility with the current helper;
- artifact window endpoint interpolation for continuous reduced series;
- sparse source frames;
- duplicate/non-monotonic times;
- NaN source extents;
- missing current-RMS columns;
- separate source/domain statuses;
- override watermark propagation to PNG, CSV, JSON, and terminal output.

## 17. Containment acceptance checklist

- [ ] Legacy source metric is preserved and explicitly named one-sided.
- [ ] End-to-end and bounding-box sensitivities are separate metrics.
- [ ] Fluid-current scale is used where available and relevant.
- [ ] Cell-min versus face/operator stiffness distinction is stated.
- [ ] Analysis window is explicit.
- [ ] No extrapolation occurs.
- [ ] Every required metric has a sampling policy and full window coverage.
- [ ] First-threshold fields are labeled as sampled detections.
- [ ] Source and domain status remain separate.
- [ ] No positive timing-validation boolean is emitted.
- [ ] Outside/unavailable required metrics fail closed by default.
- [ ] Override produces a visible watermark and machine-readable sidecar.
- [ ] Existing numerical waveform is unchanged by containment alone.

---

# Part IV — Pinned WarpX facts discovered in the second audit

## 18. Ordinary RZ Yee Maxwell evolution exists

At pinned WarpX commit `8f3ee117...`, `FiniteDifferenceSolver::EvolveE` selects `CylindricalYeeAlgorithm` in RZ and advances all three electric components with RZ axis regularization.

This supports an RZ Yee propagation branch.

## 19. Stock macroscopic conductivity does not work in RZ

At the same commit, `MacroscopicEvolveE.cpp` aborts in RZ with:

```text
currently macro E-push does not work for RZ
```

Therefore no configuration-only switch can supply the required material coupling.

## 20. FDTD PML does not work in RZ at the pinned commit

This is a correction to the first draft.

`Source/FieldSolver/FiniteDifferenceSolver/EvolveEPML.cpp` aborts for RZ/Rcylinder/Rsphere with:

```text
PML are only implemented in Cartesian geometry.
```

The pinned RZ PML example uses **PSATD**, not Yee.

Consequences:

- the first RZ Yee implementation must not configure `boundary.* = pml`;
- repeated PML assumptions in the first draft were wrong;
- the first supported absorber should be Silver–Mueller;
- a future RZ FDTD PML is a separate implementation project;
- a PSATD alternative changes field staggering, current treatment, solver behavior, and material coupling and needs a separate design review.

## 21. Silver–Mueller is available for RZ Yee

The pinned source contains RZ branches in `ApplySilverMuellerBoundary.cpp`, and the pinned RZ example uses:

```text
boundary.field_lo = none absorbing_silver_mueller
boundary.field_hi = absorbing_silver_mueller absorbing_silver_mueller
```

This is the verified first boundary candidate for the RZ Yee branch.

It still needs a reflection/domain ladder over the collapse spectrum. “Supported” does not mean “sufficiently accurate for this source.”

## 22. Exact pinned RZ Yee staggering

For ordinary RZ Yee at the pinned commit:

| Quantity | AMReX `IndexType` in `(r,z)` |
|---|---|
| \(E_r,J_r\) | `(0,1)` — cell-centered in \(r\), nodal in \(z\) |
| \(E_\theta,J_\theta\) | `(1,1)` — nodal in \(r,z\) |
| \(E_z,J_z\) | `(1,0)` — nodal in \(r\), cell-centered in \(z\) |
| \(\rho_{\mathrm{WarpX}}\) | `(1,1)` — nodal in \(r,z\) |

The existing low-energy finite-volume fields use:

| Fluid quantity | AMReX `IndexType` |
|---|---|
| cell charge/densities | `(0,0)` |
| radial face flux | `(1,0)` |
| axial face flux | `(0,1)` |

This has a critical consequence:

- radial fluid flux `(1,0)` does **not** component-align with \(J_r\); it has the staggering of \(J_z\);
- axial fluid flux `(0,1)` does **not** component-align with \(J_z\); it has the staggering of \(J_r\);
- fluid charge `(0,0)` does not align with WarpX nodal charge `(1,1)`.

The material coupling is therefore not a trivial copy and not automatically a local diagonal update.

---

# Part V — Architecture gates that must be resolved before coding the full branch

## 23. Explicit field-model identity

Add an immutable field model, for example:

```text
quasi_electrostatic_conductivity_poisson
maxwell_rz_yee_material_coupled
```

The exact Maxwell name should not promise “local implicit” until the discrete algorithm is selected.

Suggested enum:

```cpp
enum class RreaFieldModel : int {
    QuasiElectrostaticConductivityPoisson = 0,
    MaxwellRZYeeMaterialCoupled = 1,
};
```

Rules:

- include it in canonical physics configuration;
- bump/version the canonical physics-configuration format rather than silently changing the `v1` byte contract;
- reject cross-mode restart;
- keep solver tolerances/iteration budgets technical only where that remains scientifically justified;
- keep the current QE default until all promotion gates pass.

## 24. Preserve the current coupling façade unless explicitly authorized otherwise

Repository policy says to preserve the monolithic `RreaWarpXCoupling.cpp`.

The safe architecture is:

- `RreaWarpXCoupling.cpp` remains the WarpX-aware owner and ordering façade;
- pure AMReX mathematical kernels may live in the native library;
- WarpX-specific field-register/index adapters remain in the overlay;
- do not split the façade into a new architecture without explicit user sign-off.

## 25. Background/dynamic decomposition remains a good physical concept

Use

\[
\mathbf E_{\mathrm{total}}
=
\mathbf E_{\mathrm{bg}}
+
\delta\mathbf E,
\qquad
\mathbf B_{\mathrm{total}}=\delta\mathbf B
\]

for the initial zero-background-magnetic-field model.

Benefits:

- the checked storm profile/taper remains a prescribed source;
- dynamic fields propagate;
- an absorbing boundary acts on the dynamic field, not the immutable storm model;
- screening naturally develops through \(\delta\mathbf E\approx-\mathbf E_{\mathrm{bg}}\) in a strongly conducting region.

However, separate storage is a concept, not yet an implementation.

The intended discrete constraint split is

\[
\boxed{
D_y(\varepsilon_0 E_{\mathrm{bg},y})
=
\rho_{\mathrm{external},y},
\qquad
D_y(\varepsilon_0\delta E_y)
=
\rho_{\mathrm{material},y}
}
\]

and the mapped background should also satisfy the discrete electrostatic condition

\[
C_y E_{\mathrm{bg},y}=0,
\]

where \(D_y\) and \(C_y\) are the divergence and curl operators of the selected WarpX Yee complex.

A native Maxwell Gauss cleaner/control field must compare the **dynamic** field with material charge only. It must not see the fixed external cloud charge unless the background field is also placed in the same native field variable. Total-field diagnostics can reconstruct both sides afterward.

Do not obtain the Yee background by independently interpolating vector components without checking curl. Prefer deriving all mapped components from one discrete scalar potential or an equivalent compatible construction, then verify both background Gauss and curl identities. A small interpolation-created curl would launch a spurious electromagnetic pulse even before any avalanche physics occurs.

## 26. The background-gather implementation is an explicit blocker

The current RREA mode rejects native WarpX external E/B fields. The Maxwell branch must ensure the same total field is used by:

- the WarpX pusher;
- RREA chord field-work integration;
- low-energy donor/mobility/current construction;
- diagnostics.

The existing code has separate native WarpX gather behavior and RREA's cell-centered chord-field gather. The Maxwell migration must not assume these are numerically identical merely because they read the same underlying field. Either make them share one canonical interpolation or measure and bound the handoff difference.

Candidate designs:

### Option A — dynamic field in WarpX, mode-specific total gather

- keep `Efield_fp` as dynamic \(\delta E\);
- build or modify the gather/auxiliary field so managed particles gather `delta_E + E_bg`;
- ensure non-managed species behavior is intentional;
- make RREA's custom field gather use the same background representation.

### Option B — temporarily add/subtract background around gather

- add `E_bg` to the exact field used for gather;
- perform particle gather/push;
- subtract it before the dynamic Maxwell update;
- prove byte/tolerance reversibility and no asynchronous diagnostic sees the temporary total field.

This is operationally risky under MPI/GPU/diagnostic ordering.

### Option C — certified mode-specific external-field path

- relax the current external-field prohibition only for the Maxwell field model;
- include the external field in RREA chord work, fluid closure, provenance, and all gathers;
- prohibit all other external field spellings.

No option is accepted until:

- total gathered field matches an analytic fixture;
- background is added exactly once;
- background remains immutable;
- restart reproduces the same gather;
- field work and pusher work are consistent.

## 27. Compatible charge/current maps

Define:

- \(G\): maps WarpX Yee total \(E\) to fluid transport faces;
- \(\Sigma_f\): fluid constitutive/upwind operation on those faces;
- \(P\): maps fluid face current to WarpX Yee current locations;
- \(Q\): maps fluid cell charge to the WarpX nodal charge grid;
- \(D_f\): finite-volume divergence used by the fluid update;
- \(D_y\): WarpX-compatible divergence on the Yee/nodal charge complex.

The required compatibility identity is not

\[
D_y(PJ_f)=D_fJ_f,
\]

because the two charge grids differ. It is

\[
\boxed{
D_y(PJ_f)
=
Q(D_fJ_f)
}
\]

together with

\[
\rho_y=Q\rho_f.
\]

This identity must include RZ metric factors and axis rules.

It is also not sufficient by itself. Two current maps can have the same divergence and differ by a divergence-free component, changing magnetic/radio fields. The map must be physically consistent and convergent.

A desirable discrete power identity is

\[
\boxed{
\langle E_y,PJ_f\rangle_y
=
\langle GE_y,J_f\rangle_f
}
\]

with the correct RZ primal/dual volume weights. In compatible-discretization language, \(P\) should be the weighted adjoint of the field map \(G\), or the deviation must be explicitly bounded. This prevents the field update and fluid update from assigning different electrical work to the same current.

Global-integral agreement is insufficient. Bound locally:

- divergence compatibility;
- charge mapping;
- discrete power/work consistency;
- symmetry/order/isotropy error;
- any divergence-free mapping component.

## 28. Why the first draft's general local formula was premature

For a conductivity collocated at one electric-field degree of freedom,

\[
J=\sigma(E_{\mathrm{bg}}+\delta E^{n+1})
\]

gives the local backward-Euler special case

\[
\delta E^{n+1}
=
\frac{
\delta E^*
-(\Delta t\sigma/\varepsilon_0)E_{\mathrm{bg}}
}{
1+\Delta t\sigma/\varepsilon_0
}.
\]

This is a valuable analytic unit test.

But with the actual maps,

\[
J_y
=
P\Sigma_fG(E_{\mathrm{bg}}+\delta E^{n+1}),
\]

the material update is generally

\[
\boxed{
\left[
I+\frac{\Delta t}{\varepsilon_0}P\Sigma_fG
\right]\delta E^{n+1}
=
\delta E^*
-
\frac{\Delta t}{\varepsilon_0}P\Sigma_fG E_{\mathrm{bg}}
}
\]

for a frozen donor/mobility state.

Unless \(P\Sigma_fG\) is proven diagonal or block-local, the update is not point-local.

## 29. Material-coupling options

The staggering audit must choose among:

### Option 1 — compatible redesign that makes the constitutive update local/block-local

Examples:

- represent fluid charge/current on a dual complex compatible with WarpX Yee;
- construct local Hodge mappings with exact continuity;
- retain a separate conservative carrier update.

Advantages:

- material stiffness can be treated locally;
- numerical domain of dependence remains controlled.

Cost:

- significant fluid-layout redesign;
- careful migration/checkpoint work.

### Option 2 — retain finite-volume charge and solve the frozen material operator

Solve the matrix-free operator

\[
A=I+\frac{\Delta t}{\varepsilon_0}P\Sigma_fG.
\]

If \(P\) is the weighted adjoint of \(G\) and frozen \(\Sigma_f\ge0\), then \(P\Sigma_fG\) should be non-negative in the corresponding weighted inner product. That is a useful stability/solver design target, but it must be demonstrated for the actual RZ maps and boundary treatment.

Requirements:

- prove the operator and axis/boundary treatment;
- quantify the numerical domain of dependence of the implicit solve;
- ensure it does not recreate source-wide same-step communication at scientifically important amplitude;
- integrate donor Picard outside the linear solve;
- preserve exact \(Q/P\) continuity.

This is not automatically acceptable merely because the PDE contains Maxwell curls.

### Option 3 — explicit or subcycled fluid current as an engineering canary

Use

\[
E^{n+1}=E^*-\frac{\Delta t}{\varepsilon_0}J_f(E^n)
\]

with sufficiently small material substeps.

Useful for:

- integration debugging;
- light-cone and current-map tests;
- comparing against the implicit special case.

Not a likely production solution when \(\tau_m\ll\Delta t\).

### Decision gate

Do not name or promote the branch as “implicit local fluid” until the `IndexType`/compatibility tests prove that description.

---

# Part VI — The kinetic-current blocker

## 30. Current electrostatic ordering avoids an exact kinetic-current requirement

The supplied source-preparation script enforces:

```text
inject scheduled seeds
capture old positions
WarpX OneStep/push
RREA AfterParticlePushBeforeBoundaries
WarpX resampling
WarpX boundary handling
RREA replacement field solve
```

The RREA material stage operates on the already pushed macro-step chord. Within the current first-order transport model, interaction physics changes energy/momentum and may terminate the chord, but it does not create a fully re-pushed piecewise spatial trajectory for every post-collision direction inside the same macro step.

It can:

- stop a parent mid-chord;
- change momentum;
- create charged secondaries at within-step birth times;
- demote charged particles to fluid at a physical stopping point;
- annihilate positrons;
- resolve escape versus demotion;
- invalidate/remove particles.

The electrostatic path then deposits the **final charge** and solves Poisson. It does not require a current that exactly represents every modified worldline.

## 31. Why stock WarpX current deposition is not sufficient by construction

In a normal electromagnetic WarpX step, current is deposited during the particle push. In the current RREA ordering, the material transport occurs afterward.

Therefore stock current initially represents the unmodified WarpX push chord, while the final charge can reflect a different path and different particle set.

Examples:

- an electron is stopped and demoted midway through the pushed chord;
- a parent is annihilated or removed after current deposition;
- a charged secondary is born at a recorded fractional time but, in the current first-order operator split, is inserted at the event location and is not residual-pushed during that same macro step;
- a boundary/terminal decision shortens the in-domain path;
- kinetic charge is transferred to a cell-centered fluid source.

Without a correction, generally

\[
\rho^{n+1}-\rho^n+\Delta t\,D_yJ_{\mathrm{stock}}\ne0.
\]

This is a critical implementation blocker, not a small diagnostic detail.

## 32. Acceptable strategies for kinetic/source current

### Strategy A — deposit current from actual piecewise worldlines

During RREA transport, deposit charge-conserving current for the **implemented numerical worldline**:

- the pushed parent chord, truncated where the current transport algorithm terminates it;
- newborn charge/source insertion under the explicitly selected end-of-step or upgraded fractional-time contract;
- exact boundary crossings;
- kinetic-to-fluid transfer endpoints.

This is the most direct approach relative to the implemented transport scheme, but a major implementation. It must not invent residual deflected paths that the current first-order macro-step transport does not actually advance.

### Strategy B — stock push current plus a rigorously defined correction/source current

Compute the discrete residual after all RREA charge changes and construct a current correction satisfying

\[
D_yJ_{\mathrm{corr}}
=
-\frac{\rho^{n+1}-\rho^n}{\Delta t}
-D_yJ_{\mathrm{stock}}.
\]

The divergence equation is necessary but not sufficient: it determines only the longitudinal/divergent part of the correction. Any solenoidal part remains unconstrained and can change magnetic fields and radiation while leaving charge continuity perfect.

Requirements:

- correction is derived from actual event/worldline kinematics, not from charge residual alone;
- its longitudinal part closes the exact discrete residual;
- its transverse/solenoidal content is physically specified or proven negligible for the scoped observables;
- correction is localized to the actual event/worldline geometry;
- boundary conditions and null-space treatment are explicit;
- correction is recorded as a physical/source-current channel;
- it is not hidden inside generic divergence cleaning;
- energy/momentum implications are understood.

An arbitrary minimum-norm global correction can itself introduce nonlocal source behavior and is not automatically acceptable. A charge-only correction cannot, by itself, validate radio or magnetic observables.

### Strategy C — restructure transport/current deposition within the push

Interleave transport events and current deposition so WarpX sees actual segments.

This may be the cleanest long-term method but is the most invasive to pinned WarpX/RREA ordering.

### Strategy D — one-step-lagged reaction/source current

This is an engineering fallback only. It introduces a model error and potentially artificial radiation. It must be explicitly labeled, timestep-converged, and not promoted without a quantified bound.

## 33. Initial Maxwell scope

Before the current strategy is solved:

- use no charged particles for the vacuum light-cone test;
- use analytically prescribed continuity-consistent sources;
- use static/uniform conductor fixtures;
- disable adaptive charged-particle population control;
- do not run a scientific production avalanche and infer causal timing.

## 34. Birth-time and population-control contract

### Current birth-time behavior

The current transport records a within-step birth fraction for source/current-moment timing, but newborn macroparticles are inserted at the event position and first move on the next macro step. The fraction alone does not deposit a Maxwell current.

The Maxwell branch must choose one numerical contract:

1. **Preserve the current end-of-step operator split.** Birth/death/transfer charge enters at the step boundary, with an explicitly derived source current consistent with that discrete update. Do not invent a residual newborn trajectory.
2. **Upgrade to fractional-time residual transport.** Move newborns for the remaining step, deposit every piecewise segment, and revalidate the transport order and timestep convergence. This is a new algorithm, not bookkeeping.

Whichever contract is selected must also be used by current moments, energy work, checkpoints, and event fixtures.

### Population control is also a source operation

The current adaptive Horvitz–Thompson resampling is unbiased for weight-sum observables in expectation, but it does not preserve the local charge field of each realization exactly. In electrostatic mode the final charge is simply redeposited. In Maxwell mode a stochastic local charge change without a corresponding current/source term creates a continuity and radiation error.

For the first Maxwell certification path:

- disable charged-particle resampling/splitting/merging;
- keep strict population ceilings as fail-closed limits;
- add a deterministic fixture proving the no-control path.

Later population control is acceptable only if it is locally charge/current compatible on the selected grid and its magnetic/radiative noise is bounded. Expectation-unbiasedness alone is insufficient for per-realization Gauss and Ampère consistency.

---

# Part VII — Total continuity and source accounting

## 35. Required total identity

On the WarpX charge/current complex,

\[
\frac{\rho_y^{n+1}-\rho_y^n}{\Delta t}
+
D_y
\left(
J_{\mathrm{kinetic}}
+
J_{\mathrm{fluid}}
+
J_{\mathrm{event/source}}
\right)
=0.
\]

Every term must share the same time convention and compatible grid.

## 36. Event classes to audit

Audit at least:

- electron demotion;
- positron terminal annihilation;
- nuclear pair creation;
- triplet pair production;
- photoelectric absorption;
- Compton recoil/ion source;
- hard Møller and Bhabha secondaries;
- sub-cutoff pair products;
- seed injection;
- particle escape;
- fluid boundary outflow;
- attachment/recombination and other carrier conversions;
- charged-particle resampling, splitting, merging, and roulette.

The existing per-event physical charge ledger is necessary but not sufficient. The mesh deposition and timing must also close.

## 37. Seed injection

Safe first numerical scope:

- simultaneous `t=0` seed population only;
- deposit that population as initial data;
- construct a consistent initial dynamic field;
- begin evolution.

This avoids an unresolved within-run source current. It does not, by itself, model the physical reservoir or mechanism that created the initial net charge.

A nonzero-time injection of net electrons requires a charge reservoir or boundary/source current. Do not add charge and rely on cleaning.

## 38. Boundary ledger

Record:

- kinetic charge inside;
- fluid charge inside;
- cumulative injected/source charge;
- cumulative kinetic outward charge flux;
- cumulative fluid outward charge flux;
- cumulative event reservoir charge;
- local and global continuity residual.

For charged escape, verify the actual current/removal ordering, not just global charge totals.

## 39. Cleaning is not a source model

Divergence cleaning may control accumulated numerical error. It must not hide:

- a missing post-push source current;
- an incompatible fluid current map;
- a seed-injection jump;
- a boundary charge loss.

Always record pre-cleaning continuity/Gauss residuals and the cleaning correction.

## 40. A full-domain Poisson projection every Maxwell step is not the repair

An elliptic projection can restore Gauss's law after an inconsistent current. Using such a projection as the routine physical field update would reintroduce the original source-wide same-step communication problem under a different name.

Acceptable uses are limited to:

- constructing verified initial constraint data;
- diagnosing a residual;
- a mathematically bounded cleaning/control correction after the physical Maxwell/current update.

It must not replace the missing actual-worldline current, fluid compatible map, or boundary/source model. Record the projection correction separately and demonstrate that it converges toward zero with the underlying discretization.

---

# Part VIII — Boundaries and initialization

## 41. First supported RZ Yee boundary plan

At the pinned commit, use:

```text
warpx.do_electrostatic = none
algo.maxwell_solver = yee

boundary.field_lo = none absorbing_silver_mueller
boundary.field_hi = absorbing_silver_mueller absorbing_silver_mueller
```

This is illustrative of the pinned example and must still pass the repository's mode-specific parser/contract.

Do not configure FDTD PML in RZ at this commit.

## 42. Silver–Mueller validation

Run an absorber/domain ladder:

1. analytic or continuity-consistent pulse toward each boundary;
2. measure incident and reflected field at source-side probes;
3. resolve reflection by frequency band;
4. enlarge radial and axial domains;
5. compare the source region before and after the earliest possible return;
6. test axis and corner behavior.

Promotion requires boundary effects below the scientific uncertainty budget over the analyzed interval.

### Static and near-field caveat

Silver–Mueller is an outgoing-wave approximation. It is not automatically an exact open boundary for:

- a net material charge;
- a slowly varying Coulomb field;
- induction/near-field components with wavelengths much larger than the domain;
- the initial field of an injected charged seed.

Therefore the first boundary ladder must include, separately from pulse reflection:

1. a stationary compact-charge fixture;
2. a slowly varying charge dipole/current fixture;
3. net-charge versus charge-neutral initialization;
4. domain-size dependence of source-region electrostatic/induction fields;
5. long-time drift of the Gauss and field-energy ledgers.

If these tests fail, the design needs a reviewed open-boundary/constraint treatment or a source/reservoir model—not a claim that Silver–Mueller alone solves the boundary problem.

### Charged-particle exterior convention

A charged particle crossing the computational boundary is not physically erased from the universe. Its in-domain charge change can be balanced by an outward boundary current, yet its exterior Coulomb/induction/radiation field may continue to influence the interior.

The Maxwell model must state one of the following and test it:

- the domain is large enough and the scientific interval short enough that escaped-charge exterior fields are negligible;
- an analytic or numerical exterior/source continuation is supplied;
- the physical source is charge-neutralized before escape;
- the boundary represents a specified absorbing reservoir whose field response is part of the model.

A closed global charge ledger is necessary but does not by itself prove the interior electromagnetic boundary field is correct.

## 43. Future boundary alternatives

### Implement RZ FDTD PML

A separate upstream-quality project. It requires RZ split-field/auxiliary equations, axis treatment, current coupling, checkpointing, and tests.

### Use RZ PSATD with PML

Pinned WarpX has an RZ PSATD PML test, but PSATD:

- changes field staggering to cell-centered in RZ;
- changes current correction/time treatment;
- is globally spectral;
- requires a fresh causality/material-coupling review;
- is not a drop-in substitute for the proposed Yee path.

Do not mix the two designs.

## 44. Initial Gauss constraint is not a trivial reuse of the current Poisson solver

The current RREA Poisson solver is certified for the electrostatic PEC/periodic contract. A Maxwell run with Silver–Mueller boundaries needs an explicit initial-constraint design.

Options:

- choose an initially neutral analytic fixture;
- construct dynamic initial fields with a separately verified open/finite-domain Poisson solve;
- use a large-domain approximation and quantify boundary error;
- define the seed/source reservoir so initial net charge is neutral.

A one-time Poisson solve is physically acceptable for initial data, but its boundary conditions and charge grid must match the Maxwell setup.

## 45. Initial magnetic field

If the initial seed has directed relativistic momentum, \(B=0\) is not a fully steady current-consistent state. Choose and test:

- quantified startup transient;
- continuity-consistent source ramp;
- separately constructed magnetostatic perturbation.

Do not let a startup pulse contaminate the observable used to validate collapse radiation.

---

# Part IX — Corrected step-order design

## 46. No production ordering should be selected before two discrete decisions

First decide:

1. how actual RREA worldline/source current is represented;
2. how fluid charge/current maps compatibly to WarpX Yee.

Only then freeze the Maxwell time-centering.

## 47. Conceptual ordering

A possible high-level ordering is:

```text
1. Apply allowed t=0 or continuity-modeled sources.
2. Build the total gather field from dynamic field plus background.
3. Capture old particle positions/state.
4. Advance particles while producing a provisional kinetic current.
5. Apply RREA material transport and within-step births/deaths/terminations.
6. Replace or correct the provisional current so it represents actual worldlines.
7. Normalize event sources and update fluid chemistry once.
8. Build compatible fluid charge/current on the WarpX complex.
9. Advance B and the vacuum/source part of E with the pinned RZ Yee scheme.
10. Solve/apply the selected material coupling consistent with P, Q, G.
11. Commit the exact carrier flux used by the field coupling.
12. Apply Silver–Mueller and physical field boundary operations at the correct pinned call sites.
13. Verify total continuity and pre-cleaning Gauss residual.
14. Apply any certified cleaning/control.
15. Handle/check boundary charge state according to the chosen current/removal order.
16. Write diagnostics/checkpoint.
```

The exact order is intentionally not presented as final code. It must be derived from pinned WarpX leapfrog centering and tested with split-run/restart fixtures.

---

# Part X — Material coupling after the compatibility decision

## 48. Special-case local conductor kernel

Retain the local formula as a unit-test/reference kernel only:

```cpp
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
amrex::Real local_be_conductor_reference(
    amrex::Real delta_e_star,
    amrex::Real e_background,
    amrex::Real sigma,
    amrex::Real dt_s) noexcept
{
    sigma = amrex::max(sigma, amrex::Real(0.0));
    amrex::Real const a = dt_s * sigma / rrea::eps0;
    return (delta_e_star - a * e_background)
        / (amrex::Real(1.0) + a);
}
```

This verifies the uniform/collocated limit. It is not the general production algorithm.

## 49. Frozen-donor operator interface

A safer architecture-level interface is:

```cpp
class RreaMaterialAmpereOperatorRZ {
public:
    void MapYeeTotalEToFluidFaces(...);       // G
    void BuildFrozenFaceCurrent(...);         // Sigma_f
    void MapFluidCurrentToYee(...);           // P
    void MapFluidChargeToYee(...);            // Q

    void ApplyFrozenOperator(
        YeeVectorField const& delta_e,
        YeeVectorField& result,
        amrex::Real dt_s) const;

    RreaCompatibilityDiagnostics
    VerifyChargeCurrentComplex(...) const;  // divergence + charge
    RreaPowerHandoffDiagnostics
    VerifyDiscretePowerIdentity(...) const; // weighted E·J
};
```

The solver can then select a local/block-local path only after `ApplyFrozenOperator` is shown to have that structure.

## 50. Donor nonlinearity

Keep the existing invariant:

- freeze carrier densities once;
- build donor/mobility/current from a trial total field;
- solve the frozen material field equation;
- rebuild donors/current;
- require no donor changes and bounded current/field changes;
- require a confirmation iteration;
- commit the exact accepted species fluxes.

Do not rebuild a nominally equivalent current after convergence.

## 51. Theta component

For `m=0`:

- \(J_\theta\) has no azimuthal divergence contribution;
- it still enters Ampère's law and Ohmic work;
- \(E_\theta\) is forced to zero at the axis by the pinned RZ Yee rule.

The theta constitutive current needs a separate sampled conductivity at `(1,1)`. It is not an advective finite-volume face flux and should not be faked by reusing radial/axial donor codes.

Initial options:

- implement a separately tested isotropic theta conductivity;
- fail closed for a restricted polarization canary when \(E_\theta\) exceeds a measured floor.

Never leave theta in vacuum silently while claiming isotropic conductivity.

---

# Part XI — Diagnostics, authoritative current, and energy

## 52. Core field diagnostics

Record:

- field model and exact solver/current-deposition/filter settings;
- max norms of dynamic \(E\) and \(B\);
- dynamic and relative-total field energies;
- outward dynamic and relative-total Poynting flux by boundary;
- Silver–Mueller reflection/energy residual diagnostics in canaries;
- pre/post-cleaning Gauss residual;
- total continuity residual;
- \(Q/P/G\) compatibility and weighted-power residuals;
- kinetic actual-worldline/source-current residual;
- population-control source residual;
- Maxwell Courant number;
- legacy cell and actual face/operator material-stiffness diagnostics;
- absorber/domain return times;
- diagnostic sample interval and Nyquist frequency.

## 53. Solver-authoritative current and current moment

The current used for Maxwell–Ampère after every actual-worldline correction, fluid contribution, allowed filtering, and source channel is the authoritative electromagnetic source.

Persist enough information to reconstruct or directly record:

- total \(J_r,J_\theta,J_z\) at the solver's time centering;
- kinetic, fluid, physical event/source, and numerical-control channels separately;
- the exact filter/current-correction state;
- the discrete RZ quadrature weights used for integral moments.

Define the vertical current moment from the same accepted solver current, schematically,

\[
M_z^{n+1/2}
=
\langle 1,J_z^{n+1/2}\rangle_{\mathrm{Yee,RZ}},
\]

not from a separately reconstructed velocity sum unless that reconstruction is proven identical on the same time/staggering convention.

During migration, record both:

1. the legacy `global_jz_*` decomposition;
2. the solver-authoritative moment.

Their difference is a required diagnostic. A Maxwell radio product must use the physically classified solver-authoritative source; a divergence-cleaning or arbitrary correction current must not be silently radiated as though it were material current.

## 54. Two equivalent field-energy ledgers

Assume the prescribed background is time-independent and discretely curl-free, and \(B_{\mathrm{bg}}=0\).

### Dynamic-only ledger

\[
U_{\mathrm{dyn}}
=
\int
\left[
\frac{\varepsilon_0|\delta E|^2}{2}
+
\frac{|\delta B|^2}{2\mu_0}
\right]dV,
\]

\[
S_{\mathrm{dyn}}
=
\frac{\delta E\times\delta B}{\mu_0}.
\]

The discrete balance should approach

\[
\Delta U_{\mathrm{dyn}}
+
\int_{t_0}^{t_1}\!\oint_{\partial\Omega}
S_{\mathrm{dyn}}\cdot dA\,dt
+
\int_{t_0}^{t_1}\!\int_\Omega
J_{\mathrm{material/source}}\cdot\delta E\,dV\,dt
=
R_{\mathrm{dyn}}.
\]

### Total-minus-fixed-background ledger

The field energy relative to the fixed background is

\[
U_{\mathrm{rel}}
=
\int
\left[
\frac{\varepsilon_0}{2}
\left(|E_{\mathrm{bg}}+\delta E|^2-|E_{\mathrm{bg}}|^2\right)
+
\frac{|\delta B|^2}{2\mu_0}
\right]dV
\]

\[
=
U_{\mathrm{dyn}}
+
\int\varepsilon_0 E_{\mathrm{bg}}\cdot\delta E\,dV,
\]

with relative flux

\[
S_{\mathrm{rel}}
=
\frac{(E_{\mathrm{bg}}+\delta E)\times\delta B}{\mu_0}.
\]

Its work term uses the total physical field:

\[
\Delta U_{\mathrm{rel}}
+
\int\!\oint S_{\mathrm{rel}}\cdot dA\,dt
+
\int\!\int J_{\mathrm{material/source}}\cdot
(E_{\mathrm{bg}}+\delta E)\,dV\,dt
=
R_{\mathrm{rel}}.
\]

These ledgers are complementary. Merely reporting \(\int J\cdot E_{\mathrm{bg}}\) as an external-reservoir term without the cross field energy and cross Poynting flux is incomplete.

Split work by channel:

- kinetic particles;
- low-energy fluid;
- physical event/source current;
- any numerical correction/cleaning current.

For kinetic particles, reconcile field work with the actual WarpX momentum change and RREA chord material-loss/work ledger so work is neither omitted nor counted twice.

The low-energy fluid has no full thermal-energy equation. Record

\[
W_{\mathrm{fluid,Joule}}
=
\int J_{\mathrm{fluid}}\cdot E_{\mathrm{total}}\,dV\,dt
\]

as an explicit unresolved thermal/chemical sink unless a destination equation is added. A source-current correction also carries work and must name the physical reservoir receiving or supplying it.

For Silver–Mueller, reconcile field-energy change, volume work, and boundary flux/residual. Do not use a nonexistent RZ Yee PML energy channel.

## 55. Radio products

After a causal source branch exists:

- use direct Maxwell probes only within a domain that actually contains the observer or a meaningful verification point;
- otherwise use the solver-authoritative causal current in a finite-source retarded observer integral;
- never apply retardation twice;
- preserve the existing source-size and observer-geometry caveats;
- carry current time-centering and diagnostic bandwidth into every spectrum.

The production 10 km by 7 km domain cannot directly represent a 100 km ground receiver.

---

# Part XII — Timestep, filtering, dispersion, and stability

## 56. Checked rough Yee CFL

Current production geometry:

- \(\Delta t=2.5\ \mathrm{ns}\);
- \(\Delta r=5\ \mathrm{m}\);
- \(\Delta z=7\ \mathrm{m}\).

A simple 2D Yee estimate gives

\[
\Delta t_{\mathrm{CFL}}
\approx
\frac{1}{c\sqrt{\Delta r^{-2}+\Delta z^{-2}}}
=
13.57\ \mathrm{ns},
\]

and

\[
C=c\Delta t\sqrt{\Delta r^{-2}+\Delta z^{-2}}
=0.184.
\]

This is only a preliminary arithmetic check. Use the pinned WarpX timestep logic and include the RZ axis, Silver–Mueller boundary, any current/filter path, and the selected material operator.

## 57. Electromagnetic mesh dispersion

A stable Yee calculation can still have unacceptable phase/group-velocity error.

Vacuum wavelengths are approximately:

- 1 MHz: \(300\ \mathrm{m}\), about 43 axial and 60 radial cells;
- 10 MHz: \(30\ \mathrm{m}\), about 4.3 axial and 6 radial cells.

Thus MHz-scale content may be numerically well resolved while the upper multi-MHz spectrum can be strongly dispersive or anisotropic on the production mesh. Do not infer spectral validity from the CFL number.

For every claimed radio band:

- report cells per wavelength in both directions;
- measure numerical phase/group velocity with RZ pulses;
- run radial and axial mesh ladders;
- identify the frequency above which amplitude/phase is not converged.

## 58. Diagnostic sampling and Nyquist limits

The field step Nyquist at \(2.5\ \mathrm{ns}\) is high, but the current observable is only as wide-band as its output cadence.

The default reduced diagnostic interval is 50 steps:

\[
\Delta t_{\mathrm{diag}}=125\ \mathrm{ns},
\qquad
f_{\mathrm{Nyquist}}=4\ \mathrm{MHz}.
\]

A spectrum above that frequency cannot be recovered from the default reduced current-moment series. Frame streams may be slower still.

Every waveform/spectrum must record:

- solver step;
- source-current sample interval;
- Nyquist frequency;
- gaps/restarts/regridding status;
- anti-alias/filter treatment.

High-frequency certification may require a dedicated per-step or sub-cadence authoritative-current stream rather than the standard reduced CSV.

## 59. Filtering and current-deposition state

For the first Maxwell certification branch:

- explicitly pin the current-deposition algorithm after verifying the pinned parser spelling;
- set `warpx.use_filter = 0`;
- disable current centering/correction paths not required by the selected solver;
- record all effective algorithm IDs in canonical provenance.

If a filter is later enabled, certify the **filtered** current actually used by Ampère:

- continuity after filtering;
- weighted power identity;
- authoritative current moment;
- magnetic/radiative response;
- filter energy loss and phase delay.

A filtered field/current pipeline cannot be compared with an unfiltered legacy current reconstruction as though they were identical sources.

## 60. Magnetic curvature and transport ordering

The Maxwell branch introduces self-consistent \(B\). WarpX pushes charged particles in that field over the macro step, but the current RREA material stage applies collisions and direction changes afterward and does not re-push every residual segment.

Measure:

- gyro/curvature deflection over one macro step;
- error when a collision changes direction mid-step;
- sensitivity to the existing timestep ladder;
- need for piecewise Lorentz subcycling in the upgraded actual-worldline current path.

A small electrostatic transport timestep bias does not automatically bound this new magnetic-path error.

## 61. Separate stability questions

- Yee CFL controls wave stability.
- Mesh dispersion controls usable electromagnetic bandwidth.
- Material stiffness depends on the selected \(P\Sigma G\) treatment.
- Fluid outgoing CFL controls carrier density positivity/conservation.
- Particle/interaction subcycling controls path accuracy.
- Actual-worldline source current may impose an additional segment limit.
- Macroparticle shot noise and numerical Cherenkov behavior can dominate an EM spectrum.

Passing one does not pass the others.

## 62. Timestep ladder

Use at least the repository's existing halving pattern:

```text
2.5 ns
1.25 ns
0.625 ns
```

Compare:

- light-cone arrival and numerical phase velocity;
- compatibility/continuity residuals;
- conductor response;
- magnetic curvature/path error;
- collapse onset;
- solver-authoritative current moment;
- multiplication;
- boundary reflection;
- dynamic and relative-total energy ledgers;
- fluid Joule and physical source-current work;
- EM noise spectrum;
- runtime.

---

# Part XIII — Validation program

## 63. Test A — continuity-consistent vacuum light cone

Use either:

- a divergence-free compact current pulse; or
- an analytic matched \((\rho,J)\) source satisfying continuity.

Do not inject an arbitrary current pulse that itself violates Gauss.

Acceptance:

- no systematic pre-arrival signal outside the numerical domain of dependence;
- arrival follows distance divided by \(c\) within measured numerical dispersion/pulse-width error;
- no early boundary return;
- stable axis behavior.

## 64. Test B — pinned RZ Silver–Mueller wave and near-field boundary

Launch pulses toward radial and axial boundaries.

Measure:

- incident/reflected amplitude by frequency band;
- reflected energy;
- return time;
- corner/axis artifacts;
- domain-size dependence.

Separately run:

- stationary compact charge;
- slowly varying dipole/current;
- net-charge and charge-neutral initialization;
- escaped-charge/exterior-field fixtures.

A low wave-reflection coefficient does not establish a correct DC, induction, or charged-exterior boundary.

## 65. Test C — background discrete Gauss/curl and gather

Construct the checked storm background and require:

\[
D_y(\varepsilon_0E_{\mathrm{bg},y})=\rho_{\mathrm{external},y},
\qquad
C_yE_{\mathrm{bg},y}=0
\]

at the stated tolerance.

With \(\delta E=0\):

- WarpX pusher gather equals the canonical analytic/discrete background;
- RREA chord-work gather uses the same interpolation or a separately bounded one;
- fluid face field equals \(GE_{\mathrm{bg},y}\);
- no component sees \(2E_{\mathrm{bg}}\);
- background remains byte/tolerance stable after boundary application and restart;
- no startup radiation appears from mapping curl error.

## 66. Test D — local collocated conductor reference

On a deliberately collocated unit fixture:

\[
E^n=E^0(1+\Delta t/\tau_m)^{-n}.
\]

This validates the local reference kernel only, not the full finite-volume/Yee production operator.

## 67. Test E — compatible charge/current/power maps

Test \(Q,P,G,D_f,D_y\) with:

- constant and linear radial/axial currents;
- compact known-divergence current;
- divergence-free/solenoidal current;
- axis-touching support;
- MPI box boundaries;
- physical boundaries.

Require local convergence of

\[
D_y(PJ_f)-Q(D_fJ_f)
\]

and verify

\[
\rho_y=Q\rho_f,
\qquad
\langle E_y,PJ_f\rangle_y
=
\langle GE_y,J_f\rangle_f.
\]

A divergence-free current test is mandatory because continuity alone cannot determine magnetic/radio behavior.

## 68. Test F — actual-worldline and birth-time current

Deterministic fixtures:

- uninterrupted parent motion;
- mid-chord stop/demotion;
- charged secondary born at a known fraction under the chosen end-of-step contract;
- upgraded residual-time birth path, if that algorithm is implemented;
- pair event;
- positron annihilation;
- boundary crossing;
- parent removal.

Require:

- physical event ledger closes;
- final mesh charge matches expected deposition;
- total current continuity closes before cleaning;
- source current matches the **implemented** numerical worldline/time split;
- magnetic/radiative fields agree with an analytic or segment reference where one exists;
- result is MPI-layout invariant.

## 69. Test G — population-control source

Run the same charged fixture with:

1. population control disabled;
2. each proposed split/merge/roulette operation enabled in isolation.

For any enabled control require:

- exact or explicitly modeled local charge/current balance per realization;
- no Gauss jump;
- bounded magnetic/radiative noise;
- solver-authoritative current moment consistency;
- deterministic MPI/rank-order contract where required.

The first scientific Maxwell branch should keep charged population control disabled until this gate passes.

## 70. Test H — filter/current pipeline

With a known continuity-consistent current:

- verify the exact current deposited by the chosen algorithm;
- verify no hidden filter/current-centering path is active in the baseline;
- if filtering is enabled later, repeat continuity, power, phase, spectrum, and current-moment tests on the filtered current;
- record the effective algorithm IDs and settings in restart/provenance.

## 71. Test I — initial constraint and startup transient

Use:

1. neutral analytic fixture;
2. charged but stationary fixture;
3. directed production-like seed.

Measure:

- initial dynamic and total Gauss residuals;
- background curl residual;
- startup radiation;
- dependence on initialization boundary method;
- contamination window for radio/collapse observables.

## 72. Test J — electromagnetic macroparticle noise and numerical Cherenkov behavior

The electrostatic branch did not propagate particle-current noise as waves. Maxwell mode does.

Run no-collision or controlled-beam canaries across:

- particle weights/counts;
- timestep and mesh;
- current-deposition settings;
- filter-off baseline and any later reviewed filter;
- axis/off-axis trajectories.

Measure:

- field-noise spectrum;
- spurious radiated energy;
- numerical Cherenkov growth;
- effect on fluid conductivity and collapse trigger;
- convergence of authoritative current moments.

## 73. Test K — real-path QE-limit bridge

Repository policy forbids toy engine probes for the physics comparison. Use the canonical profiled driver.

Choose an interval/case whose named source/current metric is comfortably within ordering—for example an engineering target below 0.05—without treating 0.05 as a universal validation threshold.

Compare matched QE and Maxwell:

- total field;
- multiplication;
- fluid densities;
- event counts;
- solver-authoritative and legacy current moments;
- charge/energy ledgers.

Differences must fit combined discretization, boundary, time-centering, current-map, and Monte Carlo uncertainty.

## 74. Test L — bounded collapse canary

Matched physical inputs and seed realization:

- same transport tables;
- same fluid closure;
- same mesh/timestep;
- same particle resolution;
- same background;
- charged population control disabled or separately certified;
- filter/current pipeline fixed and recorded;
- explicitly documented different boundary equations.

Analyze before a possible Maxwell boundary wave returns, then run a domain/absorber ladder.

That timing restriction is necessary but not sufficient: the QE elliptic boundary influences the source solution globally from the first solve. Quantify the QE finite-boundary effect with radial/axial domain ladders or a separate large-domain/static open-boundary reference before attributing an early difference solely to causality.

Record:

- QE metric sampled detections;
- first statistically/numerically significant QE/Maxwell divergence;
- collapse front;
- field minimum;
- rebound;
- authoritative current moment;
- dynamic and relative-total field energy;
- outward Poynting flux;
- multiplication and feedback returns;
- particle-resolution and EM-noise sensitivity.

## 75. Test M — convergence, dispersion, and diagnostic-bandwidth ladders

Required:

- timestep;
- radial and axial mesh;
- Silver–Mueller/domain;
- particle resolution;
- fluid closure;
- seed replicate where stochastic spread matters;
- current-output cadence;
- radio-band phase/amplitude convergence.

The planned 200k/500k/1M population ladder may be a starting point, not a guaranteed sufficient ladder.

## 76. Test N — restart and MPI layout

Verify:

- continuous versus split-run state;
- exact field/current time centering;
- WarpX-owned E/B restoration;
- RREA background identity;
- fluid and source-current history;
- population/filter state;
- energy/charge ledgers;
- first post-restart continuity/Gauss residual;
- allowed rank-count redistribution only after a dedicated contract.

Do not duplicate WarpX E/B payload in the RREA checkpoint unless the pinned checkpoint omits required state. First inventory what WarpX already stores.

## 77. Test O — authoritative current reconstruction versus direct field

On a specially sized verification domain:

- compare a direct field probe with a retarded reconstruction from the solver-authoritative physical current;
- compare the legacy reconstructed current moment as a diagnostic, not as assumed truth;
- exclude arbitrary numerical-cleaning current from physical radiation unless its reservoir/meaning is defined;
- restrict to a geometry/frequency regime where the observer reconstruction applies;
- compare phase, amplitude, spectrum, and energy.

This is a closure test, not a requirement to enlarge every production run to 100 km.

---

# Part XIV — Step-by-step implementation plan

## 78. Change set 1 — analysis containment only

Files:

- `scripts/compute_rrea_radio_waveform.py`
- `scripts/plot_rrea_radio_multiband.py`
- associated Python tests
- canonical caveat documentation

Changes:

- add v2 separate metrics/statuses;
- prevent extrapolation;
- add explicit scope override and watermark;
- write `field_model_scope.json`;
- never emit timing “validated” from the metric.

No simulation-physics change.

## 79. Change set 2 — explicit field identity, QE behavior unchanged

Files:

- `config/rrea_defaults.json`
- `scripts/rrea_run_support.py`
- `scripts/run_rrea_profiled_video_capture.py`
- `RreaWarpXCoupling.cpp`
- checkpoint/config tests

Configuration placement:

- add `field_model` under `capture_defaults`, or explicitly version/extend the top-level schema;
- do not add an unrecognized top-level key to the current strict JSON schema.

Evidence:

- default remains QE;
- canonical physics-configuration/checkpoint format is explicitly versioned for the new field model;
- the deterministic short QE real-path fixture is unchanged; require bitwise identity where the pinned build permits it, otherwise document and bound any roundoff-only difference;
- field model enters canonical physics identity;
- computed QE status does not;
- cross-mode restart fails closed.

## 80. Change set 3 — pinned field-layout inventory

Before new field physics:

- assert exact WarpX RZ E/J/rho `IndexType`;
- assert fluid charge/face layouts;
- record mode-dependent PSATD/Yee differences;
- add tests against pinned commit context;
- fail source preparation if the upstream layout changes.

This change set decides whether the intended material algorithm is local, block-local, or operator-coupled.

## 81. Change set 4 — background gather canary

Keep `RreaWarpXCoupling.cpp` as the integration façade.

Add only the minimum mode-specific helper/adapters needed to:

- store/reconstruct immutable background;
- gather total field for the pusher;
- use identical total field in RREA chord work;
- expose total field to fluid mapping;
- leave dynamic field arrays unpolluted outside gather.

No conductivity and no scientific avalanche yet.

## 82. Change set 5 — vacuum RZ Yee plus Silver–Mueller

Enable:

```text
algo.maxwell_solver = yee
absorbing_silver_mueller boundaries
```

Run:

- light-cone;
- absorber reflection;
- axis;
- CFL;
- checkpoint/restart.

Do not configure FDTD PML.

## 83. Change set 6 — exact kinetic/source-current strategy

Choose and implement one of the current strategies in Part VI.

Initially:

- deterministic event fixtures;
- `t=0` seed only;
- no production collapse.

No event class is enabled in the Maxwell scientific path until its mesh charge/current continuity closes.

## 84. Change set 7 — compatible fluid charge/current complex

Implement:

- \(G\) total E mapping;
- \(P\) fluid current mapping;
- \(Q\) fluid charge mapping;
- exact RZ metrics/axis;
- compatibility diagnostic;
- theta conductivity path.

Suggested separation:

```text
native AMReX:
    generic compatible mapping/math primitives
overlay:
    RreaWarpXFieldAdapterRZ.H/.cpp
    exact WarpX field-register and IndexType bindings
```

Do **not** put WarpX-specific types into the current native-only `RreaFieldHandoff.H`.

## 85. Change set 8 — select and implement material solver

After layout evidence:

- local/block-local if proven;
- otherwise a reviewed operator treatment;
- explicit/subcycled only as a labeled engineering canary.

Retain:

- frozen old state;
- donor Picard;
- confirmation iteration;
- exact accepted flux commit;
- continuity and energy checks.

## 86. Change set 9 — initial-constraint and source startup

Implement and validate:

- initial charge mapping;
- initial dynamic field construction;
- boundary treatment;
- directed-seed startup decision;
- `t>0` net-charge injection rejection.

## 87. Change set 10 — real-path QE bridge

Use only the canonical profiled driver. No second simulation path.

Require:

- same physical inputs;
- named metric in ordering;
- timestep ladder;
- combined numerical/statistical uncertainty.

## 88. Change set 11 — bounded collapse canary

Require:

- causal field and source-current gates;
- no boundary return;
- full high-cadence diagnostics;
- particle and closure sensitivity.

## 89. Change set 12 — production ladders and promotion review

No headline result until:

- all mandatory validation gates pass;
- collapse converges;
- absorber/domain effects are bounded;
- current/source continuity has no secular residual;
- particle and closure uncertainty are reported;
- field model is explicit in every output/campaign contract.

---

# Part XV — File-by-file plan

## 90. `scripts/compute_rrea_radio_waveform.py`

- add audited metric implementation;
- preserve the legacy one-sided metric value for reproducibility;
- add end-to-end, bounding-box, and fluid-current scales;
- use sampled-detection field names;
- no extrapolation;
- separate source/domain status;
- product-specific window and per-metric sampling gate;
- sidecar and watermark;
- tests.

## 91. `scripts/plot_rrea_radio_multiband.py`

- consume the same scope object;
- never recompute a different status silently;
- distinguish model-scope current reconstruction from a future causal-source result;
- include field model/metric version in metadata.

## 92. `scripts/run_rrea_profiled_video_capture.py`

Add an immutable `--field-model`.

QE mode retains existing settings.

Maxwell engineering mode:

- electromagnetic Yee;
- no per-step electrostatic solve;
- Silver–Mueller boundaries;
- fixed single-level RZ `m=0`;
- no unsupported nonzero-time net charge;
- charged population control disabled until certified;
- filter-off certification baseline and explicitly pinned current-deposition algorithm;
- explicit field/background/current/birth-time contract;
- CFL, dispersion, diagnostic-Nyquist, and return-time diagnostics.

Keep this as the only production/engine driver.

## 93. `scripts/rrea_run_support.py` and `config/rrea_defaults.json`

- add field-model constants and strict validation;
- put default under `capture_defaults` unless schema is explicitly versioned;
- protect field-model overrides;
- derive mesh spacing for CFL;
- retain QE default;
- do not add PML tuning defaults to the RZ Yee mode.

## 94. `native_amrex_rrea/include/rrea/RreaFieldModel.H` — proposed new pure helper

- enum/string parse;
- no WarpX dependency;
- serialization token;
- unit tests.

This helper does not change the monolithic coupling façade.

## 95. Native compatible-mapping helpers — proposed

Possible files:

```text
native_amrex_rrea/include/rrea/RreaCompatibleCurrentRZ.H
native_amrex_rrea/src/RreaCompatibleCurrentRZ.cpp
```

Only generic AMReX/RZ math:

- \(Q/P/G\) primitives;
- metric/axis coefficients;
- compatibility diagnostics;
- no WarpX field-register types.

## 96. Overlay WarpX adapter — proposed

```text
native_amrex_rrea/warpx_overlay/Source/Rrea/RreaWarpXFieldAdapterRZ.H
native_amrex_rrea/warpx_overlay/Source/Rrea/RreaWarpXFieldAdapterRZ.cpp
```

Own:

- exact pinned `FieldType` lookup;
- E/J/rho `IndexType` assertions;
- dynamic/background gather marshalling;
- call into native compatible primitives.

## 97. `native_amrex_rrea/include/rrea/RreaFieldHandoff.H`

Keep its current native role. Add only AMReX-generic helpers if needed.

Do not make it include WarpX headers or `ablastr::fields::VectorField`.

## 98. `LowEnergyFluidState.H` and `LowEnergyFluidFaceTransport.cpp`

Preserve:

- donor/mobility logic;
- exact accepted number flux;
- explicitly selected birth-time/source convention;
- outgoing CFL;
- conservative charge update.

Add:

- explicit physical charge-current extraction from accepted flux;
- interfaces needed by \(P\);
- separate theta conductivity sampling;
- tests for total background field, donor flips, zero field, high sigma.

Do not change closure coefficients during the initial Maxwell migration.

## 99. `RreaAmrexAdvance.cpp`

Keep QE behavior stable.

Extract reusable pure helper operations only where this does not change the public integration architecture. Do not replace the current monolithic WarpX coupling without sign-off.

## 100. `RreaWarpXCoupling.cpp`

Remain the integration owner.

Add mode-scoped logic for:

- field model parse/identity;
- background gather;
- pinned field/current adapters;
- actual-worldline current/source correction;
- total continuity and ledgers;
- Silver–Mueller contract;
- checkpoint metadata.

The source-order patch must assert every new hook and its exact relation to push, transport, resampling, boundaries, and field update.

## 101. `scripts/prepare_rrea_warpx_source.py`

Patch exact pinned call sites for:

- Maxwell gather/background;
- current/source completion;
- material-coupled E update;
- diagnostics/checkpoint only where needed.

Tests:

- exact hook counts;
- exact order;
- idempotence;
- moved-needle failure;
- no effect in non-RREA builds;
- QE mode unchanged.

## 102. Checkpoint code

Inventory WarpX checkpoint fields first.

Use a new checkpoint/configuration format or explicit continuation epoch for the Maxwell branch; do not retrofit it into the existing QE checkpoint-v2 byte contract.

Add only missing RREA state:

- field model;
- background identity/reconstruction contract;
- source-current correction history if required;
- compatible fluid mapping state if required;
- continuity/boundary ledgers;
- explicit time-centering/version marker.

Do not duplicate dynamic E/B without evidence that WarpX omits them.

## 103. Campaign contracts

Do not silently replace the authenticated QE campaign with Maxwell.

Use separate field-model identities and never pool QE/Maxwell realizations.

## 104. Documentation

When implementation is real:

- update canonical architecture guide;
- update rerun guide;
- update plain-language explainer;
- update active caveat/status.

Do not commit this migration note as permanent repository documentation.

---

# Part XVI — Non-solutions and failure modes

## 105. Better Poisson convergence

More iterations, tighter tolerances, and a different bottom solver can repair numerical convergence. They do not add a light cone.

## 106. Smaller timestep in the same QE field model

Improves discretization; does not change instantaneous global communication.

## 107. Retardation only in post-processing

Propagates an already generated source history; does not correct source causality.

## 108. Artificial conductivity reduction

Changes the discharge physics and hides the violation.

## 109. Assuming the local BE formula applies after interpolation

False unless the complete \(P\Sigma G\) operator is proven local/block-local.

## 110. Using cleaning as missing current

Can make Gauss small while source continuity remains physically wrong.

## 111. Using RZ Yee PML at the pinned commit

The code aborts. Use Silver–Mueller or implement/review another path.

## 112. Adding background twice

Prevent with one named total-gather path and analytic `delta_E=0` tests.

## 113. Using stock kinetic current after post-push worldline changes

Produces a continuity mismatch unless corrected/replaced.

## 114. Smooth but incompatible FV-to-Yee interpolation

May preserve global charge while generating local Gauss error.

## 115. Leaving theta in vacuum

Violates the intended isotropic material response if \(E_\theta\) is present.

## 116. Mixing field-model checkpoints

Must fail closed.

## 117. Treating “before Maxwell reflection return” as a complete boundary match

The QE elliptic boundary acts globally from the first solve, while the Maxwell absorber affects propagating fields causally. Restricting to an early interval removes returned Maxwell waves but does not remove the QE finite-boundary influence. Use QE and Maxwell domain ladders or a large-domain/open-reference closure before attributing differences to causality.

## 118. Promoting from one visually plausible collapse

No promotion without current continuity, compatibility, boundary, timestep, mesh, particle, closure, restart, and energy evidence.

## 119. Using a full-domain projection as the routine Maxwell update

A global Poisson correction can make Gauss small while restoring same-step source-wide communication. Use it only as bounded initialization/diagnostic/cleaning support, never as the missing physical current evolution.

## 120. Resampling charged macros without a source current

Expectation-unbiased roulette can still change local charge in one realization and radiate numerically. Disable it or make the operation locally charge/current compatible.

## 121. Radiating the legacy current reconstruction instead of the Ampère current

If worldline corrections, fluid maps, filters, or source currents change the current used by the solver, the old velocity-sum moment is no longer authoritative. Record and use the accepted physical solver current.

## 122. Mapping the background with nonzero discrete curl

Independent component interpolation can launch a startup pulse. Derive/map the background compatibly and test both discrete Gauss and curl.

## 123. Enabling a filter without recertifying continuity, work, and phase

The filtered current is the actual source seen by Ampère. A hidden filter can alter Gauss, current moment, spectral phase, and energy.

## 124. Interpreting frequencies above the source-output Nyquist or mesh-dispersion limit

A stable field step does not recover a spectrum that was undersampled or spatially unresolved. Record diagnostic cadence and converge the requested radio band.

---

# Part XVII — Promotion checklist

## 125. Containment

- [ ] Legacy, end-to-end, fluid-RMS, and domain metrics are separately labeled.
- [ ] No extrapolation outside time overlap.
- [ ] No metric emits a timing-validation claim.
- [ ] Product-level scope gate names required metrics and source-time window.
- [ ] Required source metrics have adequate frame count/time coverage.
- [ ] Unknown/outside results fail closed by default.
- [ ] Override watermarks every artifact.
- [ ] Field-model scope sidecar is written.
- [ ] Field model—not QE result—is in physics identity.

## 126. Pinned field infrastructure

- [ ] RZ Yee path verified at pinned commit.
- [ ] Stock RZ macroscopic path not selected.
- [ ] FDTD RZ PML not selected.
- [ ] Silver–Mueller wave-reflection/domain ladder passes.
- [ ] Static-charge and slow near-field boundary ladders pass.
- [ ] Exact E/J/rho `IndexType` assertions pass.
- [ ] CFL and axis tests pass.

## 127. Background field

- [ ] One immutable background representation.
- [ ] WarpX pusher sees total field exactly once.
- [ ] RREA chord work shares the canonical gather or has a bounded, documented interpolation difference.
- [ ] Fluid mapping sees the same total field.
- [ ] Background remains stable through boundary operation and restart.
- [ ] Background satisfies discrete Gauss and curl on the Yee grid.
- [ ] Dynamic and total Gauss ledgers use the correct charge split.

## 128. Kinetic/source current

- [ ] Actual post-transport worldlines are represented.
- [ ] Every charged event fixture closes.
- [ ] `t>0` net-charge injection is rejected or modeled.
- [ ] Boundary escape ledger closes and the charged-exterior convention is tested.
- [ ] Birth-time/end-of-step source convention is explicit.
- [ ] Charged population control is disabled or exactly certified.
- [ ] No generic cleaning or routine global projection substitutes for source current.
- [ ] Any correction current has a physically justified transverse/solenoidal part.

## 129. Fluid compatible complex

- [ ] \(Q,P,G\) are documented.
- [ ] \(D_yP=QD_f\) test passes locally.
- [ ] Weighted discrete power identity passes.
- [ ] Divergence-free mapping response is physically/convergently correct.
- [ ] Fluid charge maps to WarpX nodal charge.
- [ ] Axis and MPI box boundaries pass.
- [ ] Theta material response is explicit.
- [ ] Exact accepted carrier flux advances density.

## 130. Material solver

- [ ] Local/block-local claim is proven or removed.
- [ ] Frozen-donor operator is verified.
- [ ] Picard plus confirmation converges.
- [ ] Conductivity stiffness is controlled.
- [ ] Numerical domain of dependence is acceptable.
- [ ] Dynamic-only and total-minus-background energy ledgers reconcile, including cross terms.
- [ ] Particle work, fluid Joule sink, physical source-current work, and boundary flux reconcile.

## 131. Scientific validation

- [ ] Continuity-consistent light cone.
- [ ] Silver–Mueller reflection/domain ladder.
- [ ] Initial constraint/startup test.
- [ ] Real-path QE bridge.
- [ ] Timestep, mesh-dispersion, and diagnostic-bandwidth ladders.
- [ ] Filter/current-deposition pipeline certified.
- [ ] EM macroparticle-noise/numerical-Cherenkov ladder.
- [ ] Particle-resolution ladder.
- [ ] Fluid-closure sensitivity.
- [ ] Bounded collapse canary.
- [ ] Restart and MPI layout.
- [ ] Solver-authoritative current moment agrees with accepted current quadrature.
- [ ] Direct/reconstructed radio closure where feasible.
- [ ] Remaining 3D/geomagnetic/closure caveats stated.

## 132. Production promotion

- [ ] One reviewed profile completes.
- [ ] No Maxwell boundary return contaminates the headline interval.
- [ ] Immediate QE finite-boundary influence is independently bounded.
- [ ] Output labels name field model, current authority, sampling interval, and usable bandwidth.
- [ ] Campaign contracts remain separate.
- [ ] No invalid QE output is reused as Maxwell evidence.
- [ ] Canonical documentation updated.
- [ ] This working migration note is not retained as a second canonical design.

---

# Part XVIII — Evidence map and residual uncertainties

## 133. Supplied-bundle evidence

| Claim | Supplied source |
|---|---|
| QE measured violation and v9 values | `docs/RREA_WARPX_AMREX_ARCHITECTURE_GUIDE.tex`, model-scope section around source lines 1690–1717 |
| Current QE helper | `scripts/compute_rrea_radio_waveform.py`, `qe_validity`, source lines 744–782 |
| Source geometry uses `max_r_m` | same script, `load_source_geometry`, source lines 118–157 |
| Conductivity coefficient | `native_amrex_rrea/src/ConductivityPoissonSolver.cpp`, `ComputeBeta` |
| Donor/face sigma/number flux | `native_amrex_rrea/src/LowEnergyFluidFaceTransport.cpp`, `BuildImplicitFaceTransport` |
| Picard, confirmation, exact flux commit | `native_amrex_rrea/src/RreaAmrexAdvance.cpp`, `AdvanceOneStep` |
| Current field mode hard-wired to electrostatic | `RreaWarpXCoupling.cpp`, mode validator and parameter reader |
| Current boundary contract | same file, `validate_rrea_field_boundary_contract` |
| Post-push transport/resampling ordering | `scripts/prepare_rrea_warpx_source.py::patch_evolve` and architecture guide |
| Mid-chord termination/demotion and recorded birth fraction | RREA particle interaction source in the bundle |
| Adaptive population control is expectation-unbiased only | `RreaWarpXCoupling.cpp`, adaptive-resample comment |
| Defaults/grid | `config/rrea_defaults.json`, `scripts/rrea_run_support.py`, driver tests |
| Repository architecture/migration policy | `AGENTS.md` |

## 134. Pinned WarpX evidence

| Claim | Pinned WarpX source |
|---|---|
| Ordinary RZ Yee exists | `Source/FieldSolver/FiniteDifferenceSolver/EvolveE.cpp` |
| Stock macroscopic E push aborts in RZ | `.../MacroscopicEvolveE.cpp` |
| FDTD PML aborts in RZ | `.../EvolveEPML.cpp` |
| RZ PSATD PML example | `Examples/Tests/pml/inputs_test_rz_pml_psatd` |
| RZ Silver–Mueller implementation | `.../ApplySilverMuellerBoundary.cpp` |
| RZ Silver–Mueller input | `Examples/Tests/silver_mueller/inputs_test_rz_silver_mueller_z` |
| RZ E/J/rho staggering | `Source/WarpX.cpp`, `AllocLevelMFs` nodal flags |

## 135. Residual implementation uncertainties

These are unresolved design questions, not hidden assumptions:

1. Which actual-worldline current strategy best fits the current post-push transport engine?
2. Can a compatible dual-grid design make the material operator block-local?
3. What total-field gather path is safest under WarpX auxiliary fields, MPI, GPU, and diagnostics?
4. What initial-constraint boundary solve is appropriate for Silver–Mueller runs?
5. What Silver–Mueller/domain size bounds wave, DC/near-field, and escaped-charge exterior error?
6. What source/current extent metric best tracks the connected conducting region and actual face/operator stiffness?
7. What cleaning/control method is needed after exact source/current compatibility is achieved?
8. What startup model is acceptable for a directed `t=0` seed?
9. Which end-of-step or fractional-time birth/current contract is acceptable?
10. Can any charged population-control scheme satisfy local per-realization continuity?
11. What filter/current-deposition configuration minimizes EM noise without obscuring physics?
12. What diagnostic cadence and mesh resolve the claimed radio band?
13. How large must collapse particle and closure ladders be?
14. Would a separately reviewed PSATD path ever be preferable after the Yee canaries?

No answer should be invented before the corresponding source/test evidence exists.

---

# Final technical conclusion

The original critical finding remains correct: the documented collapse is far outside the quasi-electrostatic communication ordering, so the current model cannot establish collapse or radio-source timing.

The second audit changes the implementation prescription substantially.

The corrected path is:

1. contain and label QE scope immediately;
2. keep source/domain metrics separate and stop calling a passed ratio “validation”;
3. preserve the existing QE solver and monolithic coupling façade;
4. use pinned RZ Yee propagation with the supported Silver–Mueller absorber for the first Maxwell branch;
5. solve the actual post-push kinetic/source-current, birth-time, population-control, and charged-boundary problem;
6. build compatible fluid charge/current/power mappings \(Q,P,G\) for the exact Yee and finite-volume grids;
7. choose the material solver only after proving whether \(P\Sigma G\) is local, block-local, or coupled;
8. use the solver-authoritative accepted current for moments/radio;
9. validate light cone, continuity, Gauss/curl, dual energy ledgers, absorber/static boundary, filtering, EM noise, restart, bandwidth, and convergence before any scientific promotion.

Until those gates pass, the scientifically correct behavior is:

- retain QE runs as model-scope and early-ordering comparisons;
- fail closed on predictive collapse/radio labels when the required QE metric is outside scope or unavailable;
- do not describe a proposed Maxwell remediation as implemented or validated.
