#ifndef RREA_FIELD_HANDOFF_H
#define RREA_FIELD_HANDOFF_H

#include <AMReX_Array.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_MFIter.H>
#include <AMReX_MultiFab.H>

namespace rrea {

// Construct the physical face-E fields used by the carrier discretization
// from cell-centered Er/Ez.  This is the single initialization/recovery path
// for both the coupled advance and the standalone fluid compatibility API.
// The Maxwell advance subsequently replaces these values with its own
// committed physical face fields; there is no elliptic solve on this path.
inline void InitializePhysicalFaceElectricField(
    amrex::Array<amrex::MultiFab*, AMREX_SPACEDIM> const& face_field,
    amrex::MultiFab const& er_cell,
    amrex::MultiFab const& ez_cell,
    amrex::Geometry const& geom)
{
    if (er_cell.nComp() != 1 || ez_cell.nComp() != 1
        || er_cell.boxArray() != ez_cell.boxArray()
        || er_cell.DistributionMap() != ez_cell.DistributionMap()) {
        amrex::Abort(
            "RREA face-field initialization requires matching scalar cell fields");
    }
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        amrex::BoxArray expected = er_cell.boxArray();
        expected.surroundingNodes(dir);
        if (face_field[dir] == nullptr || face_field[dir]->nComp() != 1
            || face_field[dir]->boxArray() != expected
            || face_field[dir]->DistributionMap() != er_cell.DistributionMap()) {
            amrex::Abort(
                "RREA face-field initialization received a mismatched face layout");
        }
    }

    amrex::MultiFab er_g(er_cell.boxArray(), er_cell.DistributionMap(), 1, 1);
    amrex::MultiFab ez_g(ez_cell.boxArray(), ez_cell.DistributionMap(), 1, 1);
    er_g.setVal(0.0);
    ez_g.setVal(0.0);
    amrex::MultiFab::Copy(er_g, er_cell, 0, 0, 1, 0);
    amrex::MultiFab::Copy(ez_g, ez_cell, 0, 0, 1, 0);
    er_g.FillBoundary(geom.periodicity());
    ez_g.FillBoundary(geom.periodicity());

    auto const domain = geom.Domain();
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        auto& face = *face_field[dir];
        for (amrex::MFIter mfi(face, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto const bx = mfi.tilebox();
            auto const er = er_g.const_array(mfi);
            auto const ez = ez_g.const_array(mfi);
            auto const out = face.array(mfi);
            amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
                if (dir == 0) {
                    if (i <= domain.smallEnd(0)) {
                        out(i, j, k) = 0.0;
                    } else if (i > domain.bigEnd(0)) {
                        out(i, j, k) = er(i - 1, j, k);
                    } else {
                        out(i, j, k) =
                            0.5 * (er(i - 1, j, k) + er(i, j, k));
                    }
                }
#if (AMREX_SPACEDIM >= 2)
                else if (geom.isPeriodic(1)) {
                    out(i, j, k) =
                        0.5 * (ez(i, j - 1, k) + ez(i, j, k));
                } else if (j <= domain.smallEnd(1)) {
                    out(i, j, k) = ez(i, domain.smallEnd(1), k);
                } else if (j > domain.bigEnd(1)) {
                    out(i, j, k) = ez(i, domain.bigEnd(1), k);
                } else {
                    out(i, j, k) =
                        0.5 * (ez(i, j - 1, k) + ez(i, j, k));
                }
#endif
            });
        }
        face.OverrideSync(geom.periodicity());
    }
}

// Interpolate an authoritative cell-centered scalar onto any WarpX native
// staggering.  Nodal directions average the two bracketing cells.  Periodic
// neighbors come from a filled one-cell source halo; only physical boundaries
// use one-sided clamping.  FillBoundaryAndSync then resolves overlapping valid
// nodes and fills the destination's interior/periodic guards in one operation.
inline void InterpolateCellCenteredToNative(
    amrex::MultiFab const& cell_src,
    amrex::MultiFab& native_dst,
    amrex::Geometry const& geom)
{
    amrex::BoxArray const expected_native =
        amrex::convert(cell_src.boxArray(), native_dst.ixType().toIntVect());
    if (cell_src.nComp() != 1 || native_dst.nComp() != 1
        || native_dst.boxArray() != expected_native
        || cell_src.DistributionMap() != native_dst.DistributionMap()) {
        amrex::Abort(
            "RREA adapter interpolation requires scalar fields with matching grid decomposition");
    }
    amrex::MultiFab src_g(cell_src.boxArray(), cell_src.DistributionMap(), 1, 1);
    src_g.setVal(0.0);
    amrex::MultiFab::Copy(src_g, cell_src, 0, 0, 1, 0);
    src_g.FillBoundary(geom.periodicity());

    auto const ix = native_dst.ixType();
    bool const node_r = ix.nodeCentered(0);
#if (AMREX_SPACEDIM >= 2)
    bool const node_z = ix.nodeCentered(1);
#else
    bool const node_z = false;
#endif
    auto const domain = geom.Domain();
    int const cell_lo_r = domain.smallEnd(0);
    int const cell_hi_r = domain.bigEnd(0);
    bool const periodic_r = geom.isPeriodic(0);
#if (AMREX_SPACEDIM >= 2)
    int const cell_lo_z = domain.smallEnd(1);
    int const cell_hi_z = domain.bigEnd(1);
    bool const periodic_z = geom.isPeriodic(1);
#else
    int const cell_lo_z = 0;
    int const cell_hi_z = 0;
    bool const periodic_z = false;
#endif
    for (amrex::MFIter mfi(native_dst, amrex::TilingIfNotGPU());
         mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const src_arr = src_g.const_array(mfi);
        auto const dst_arr = native_dst.array(mfi);
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                amrex::Real sum = amrex::Real(0.0);
                int count = 0;
                for (int a = (node_r ? -1 : 0); a <= 0; ++a) {
                    int ii = i + a;
                    if (!periodic_r) {
                        ii = amrex::min(amrex::max(ii, cell_lo_r), cell_hi_r);
                    }
                    for (int b = (node_z ? -1 : 0); b <= 0; ++b) {
                        int jj = j + b;
                        if (!periodic_z) {
                            jj = amrex::min(amrex::max(jj, cell_lo_z), cell_hi_z);
                        }
                        sum += src_arr(ii, jj, k);
                        ++count;
                    }
                }
                dst_arr(i, j, k) = sum / static_cast<amrex::Real>(count);
            });
    }
    native_dst.FillBoundaryAndSync(geom.periodicity());
}

}  // namespace rrea

#endif
