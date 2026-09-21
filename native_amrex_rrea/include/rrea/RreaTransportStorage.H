#pragma once

// Arena selection for the private transport workspace.
//
// On a platform reporting concurrentManagedAccess = 0, a kernel over managed
// storage costs ~94 us/MiB per full-array pass where the same kernel over
// ordinary device storage costs a fraction of that, and neither memory advice
// nor prefetch is permitted to recover it (docs/GPU_PORT.md). The default arena
// must stay managed, because host orchestration, diagnostic and checkpoint
// callbacks still dereference WarpX particle and mesh arrays, so the escape is
// per-MultiFab: fields that only device operations populate and consume can
// take The_Device_Arena() while everything else keeps the managed default.
//
// Moving the four scratch fields alone measured 1.005 (95% CI 0.932-1.078),
// a null, which is why `workspace` covers the larger group -- scratch, closure
// coefficients, face electric fields, face number fluxes and the limiter --
// rather than four inputs whose neighbours stay managed.

#include <AMReX.H>
#include <AMReX_Arena.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>

#include <memory>

namespace rrea {

struct TransportStorageOptions {
    int scratch = 0;
    int workspace = 0;
};

inline TransportStorageOptions const& GetTransportStorageOptions()
{
    static TransportStorageOptions const options = [] {
        TransportStorageOptions v;
        amrex::ParmParse pp("rrea");
        pp.query("transport_scratch_device_arena", v.scratch);
        pp.query("transport_workspace_device_arena", v.workspace);
        if ((v.scratch != 0 && v.scratch != 1)
            || (v.workspace != 0 && v.workspace != 1)) {
            amrex::Abort("transport arena flags must be 0 or 1");
        }
#ifndef AMREX_USE_GPU
        if (v.scratch || v.workspace) {
            amrex::Abort("device transport workspace requires a GPU build");
        }
#endif
        amrex::Print() << "RREA transport storage: scratch=" << v.scratch
                       << " workspace=" << v.workspace << "\n";
        return v;
    }();
    return options;
}

inline std::unique_ptr<amrex::MultiFab> MakeTransportWorkspaceField(
    amrex::BoxArray const& ba,
    amrex::DistributionMapping const& dm,
    int ncomp, int ngrow, bool old_scratch = false)
{
    auto const& options = GetTransportStorageOptions();
    bool const device = options.workspace || (old_scratch && options.scratch);
    auto* const arena = device ? amrex::The_Device_Arena() : amrex::The_Arena();
    amrex::MFInfo info;
    info.SetArena(arena);
    auto field = std::make_unique<amrex::MultiFab>(ba, dm, ncomp, ngrow, info);
    // Check the arena the field actually got, not the flag that asked for it.
    if (field->arena() != arena) {
        amrex::Abort("transport field did not use the requested arena");
    }
    return field;
}

}  // namespace rrea
