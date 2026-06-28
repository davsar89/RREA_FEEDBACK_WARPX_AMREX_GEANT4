"""Stable import surface for Gourbin final-runtime hook implementations.

The current implementation is a reference-backed aggregate hook path: it
streams the fixed weighted seed schedules, calls the validated ESTAR,
Seltzer-Berger, XCOM, low-energy swarm, and Maxwell-relaxation kernels, and can
be installed through the native PyWarpX callback points used by the smoke
tests. It is deliberately not yet a promoted final paper solver because it is
not bound to real WarpX particle arrays, deposited charge/current, or full
paper-grid field state.
"""

from __future__ import annotations

from typing import Any

from gourbin_pywarpx_callback_smoke import HOOK_ORDER, PYWARPX_CALLBACK_POINTS
from gourbin_pywarpx_native_research_process_smoke import (
    ResearchProcessKernels,
    ResearchProcessState,
    build_states,
    execute_native_callback_points,
    make_native_callbacks,
)


IMPLEMENTATION_SCOPE = (
    "reference_aggregate_runtime_hooks_not_final_particle_grid_binding"
)
IMPLEMENTATION_STATUS = "implemented_reference_aggregate_not_final_run"
UNBOUND_FINAL_SOLVER_SURFACES = [
    "warpx_particle_array_injection",
    "warpx_particle_push_state_readback",
    "warpx_charge_current_deposition_arrays",
    "warpx_paper_grid_field_read_write",
    "openpmd_final_diagnostic_writer",
]


def hook_records() -> list[dict[str, Any]]:
    """Return machine-readable hook metadata for readiness audits."""

    return [
        {
            "hook_id": hook_id,
            "callback_point": PYWARPX_CALLBACK_POINTS[hook_id],
            "implemented_on": "ResearchProcessState",
            "implementation_status": IMPLEMENTATION_STATUS,
            "callable_present": hasattr(ResearchProcessState, hook_id),
            "source_module": "scripts.gourbin_pywarpx_native_research_process_smoke",
            "single_real_electron_records_used": False,
            "particle_arrays_allocated_by_reference_path": False,
        }
        for hook_id in HOOK_ORDER
    ]


__all__ = [
    "HOOK_ORDER",
    "PYWARPX_CALLBACK_POINTS",
    "IMPLEMENTATION_SCOPE",
    "IMPLEMENTATION_STATUS",
    "UNBOUND_FINAL_SOLVER_SURFACES",
    "ResearchProcessKernels",
    "ResearchProcessState",
    "build_states",
    "make_native_callbacks",
    "execute_native_callback_points",
    "hook_records",
]
