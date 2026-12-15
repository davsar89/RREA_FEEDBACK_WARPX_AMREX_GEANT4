#include "rrea/RreaEventAccumulator.H"

#include "rrea/RreaConstants.H"

#include <AMReX_Array4.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_IntVect.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace rrea {

RreaEventAccumulator::RreaEventAccumulator(
    amrex::Geometry const& geom,
    amrex::BoxArray const& box_array,
    amrex::DistributionMapping const& distribution_map,
    int n_grow)
    : m_geom(geom)
{
    RequireHybridManagedMemory();
    for (auto& field : m_fields) {
        field.define(box_array, distribution_map, 1, n_grow);
    }
    auto const& reference = m_fields[0];
    std::vector<std::pair<amrex::Box, amrex::Box>> boxes;
    boxes.reserve(static_cast<std::size_t>(reference.local_size()));
    m_box_arrays.reserve(static_cast<std::size_t>(reference.local_size()));
    for (amrex::MFIter mfi(reference); mfi.isValid(); ++mfi) {
        amrex::Box const valid_box = mfi.validbox();
        boxes.emplace_back(valid_box, amrex::grow(valid_box, n_grow));
        m_box_arrays.push_back({m_fields[0].array(mfi), m_fields[1].array(mfi)});
    }
    amrex::Box const domain = m_geom.Domain();
    m_domain_ilo = domain.smallEnd(0);
    m_domain_jlo = domain.smallEnd(1);
    m_domain_nr = domain.length(0);
    m_cell_route.assign(
        static_cast<std::size_t>(m_domain_nr) * static_cast<std::size_t>(domain.length(1)),
        std::int32_t{-1});
    auto mark = [&](amrex::Box const& bx, std::int32_t tag) {
        amrex::Box const clipped = bx & domain;
        if (clipped.isEmpty()) { return; }
        for (int j = clipped.smallEnd(1); j <= clipped.bigEnd(1); ++j) {
            std::size_t const row = static_cast<std::size_t>(j - m_domain_jlo)
                * static_cast<std::size_t>(m_domain_nr);
            for (int i = clipped.smallEnd(0); i <= clipped.bigEnd(0); ++i) {
                m_cell_route[row + static_cast<std::size_t>(i - m_domain_ilo)] = tag;
            }
        }
    };
    // Reverse pass preserves exact first-in-BoxArray grown-box precedence;
    // valid boxes are disjoint and overwrite grown entries afterwards.
    for (std::size_t b = boxes.size(); b-- > 0;) {
        mark(boxes[b].second, -static_cast<std::int32_t>(b) - 2);
    }
    for (std::size_t b = 0; b < boxes.size(); ++b) {
        mark(boxes[b].first, static_cast<std::int32_t>(b));
    }
    Reset();
}

void RreaEventAccumulator::Reset()
{
    for (auto& field : m_fields) {
        field.setVal(0.0);
    }
    // Wait for async GPU zeroing before host deposits write managed memory.
    GpuSynchronize();
    m_deferred_offbox.clear();
}

void RreaEventAccumulator::FlushDeferredOffboxDeposits()
{
    auto& deferred = m_deferred_offbox;
    amrex::Long total = static_cast<amrex::Long>(deferred.size());
    amrex::ParallelDescriptor::ReduceLongSum(total);
    if (total == 0) {
        return;
    }

    // Serialize as (field_id, i, j, value) quadruples; the integer members
    // are far below 2^53, so the double encoding is exact.
    std::vector<double> flat;
    flat.reserve(deferred.size() * 4U);
    for (auto const& entry : deferred) {
        flat.push_back(static_cast<double>(entry.field_id));
        flat.push_back(static_cast<double>(entry.i));
        flat.push_back(static_cast<double>(entry.j));
        flat.push_back(entry.value);
    }
    deferred.clear();

    std::vector<double> global;
#ifdef AMREX_USE_MPI
    {
        MPI_Comm comm = amrex::ParallelDescriptor::Communicator();
        int const nprocs = amrex::ParallelDescriptor::NProcs();
        int const local_n = static_cast<int>(flat.size());
        std::vector<int> counts(nprocs, 0);
        MPI_Allgather(&local_n, 1, MPI_INT, counts.data(), 1, MPI_INT, comm);
        std::vector<int> displs(nprocs, 0);
        long global_n = 0;
        for (int rank = 0; rank < nprocs; ++rank) {
            displs[rank] = static_cast<int>(global_n);
            global_n += counts[rank];
        }
        global.resize(static_cast<std::size_t>(global_n));
        MPI_Allgatherv(
            flat.data(), local_n, MPI_DOUBLE,
            global.data(), counts.data(), displs.data(), MPI_DOUBLE, comm);
    }
#else
    global = std::move(flat);
#endif

    // One deterministic global order (field, cell, value) so every rank and
    // every layout performs the identical per-cell summation sequence.
    std::vector<DeferredOffboxDeposit> entries;
    entries.reserve(global.size() / 4U);
    for (std::size_t offset = 0; offset + 3U < global.size(); offset += 4U) {
        entries.push_back(DeferredOffboxDeposit{
            static_cast<int>(global[offset]),
            static_cast<int>(global[offset + 1U]),
            static_cast<int>(global[offset + 2U]),
            global[offset + 3U]});
    }
    std::sort(
        entries.begin(),
        entries.end(),
        [](DeferredOffboxDeposit const& a, DeferredOffboxDeposit const& b) {
            if (a.field_id != b.field_id) { return a.field_id < b.field_id; }
            if (a.i != b.i) { return a.i < b.i; }
            if (a.j != b.j) { return a.j < b.j; }
            return a.value < b.value;
        });
    for (auto const& entry : entries) {
        std::int32_t const route = m_cell_route[
            static_cast<std::size_t>(entry.i - m_domain_ilo)
            + static_cast<std::size_t>(m_domain_nr)
                * static_cast<std::size_t>(entry.j - m_domain_jlo)];
        if (route >= 0) {
            m_box_arrays[static_cast<std::size_t>(route)][entry.field_id](
                entry.i, entry.j, 0) += entry.value;
        }
    }
}

void RreaEventAccumulator::NormalizeAndSync(double dt_s)
{
    if (dt_s <= 0.0) {
        throw std::runtime_error("RreaEventAccumulator requires positive dt");
    }
    // Route beyond-ghost deposits to their exact owning cells (collective).
    FlushDeferredOffboxDeposits();
    auto const& geom = m_geom;
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    auto const domain_lo = geom.Domain().smallEnd();
    for (auto& mf : m_fields) {
        // Fold grow-cell deposits (off-rank backtracked interaction points)
        // into the owning valid cells before normalizing.
        mf.SumBoundary(geom.periodicity());
        for (amrex::MFIter mfi(mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto const arr = mf.array(mfi);
            amrex::ParallelFor(
                mfi.tilebox(),
                [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                    double const volume = RreaRzShellCellVolume(
                        plo[0], dx[0], dx[1], i, domain_lo[0]);
                    double const denom = volume * dt_s;
                    arr(i, j, k) = (denom > 0.0) ? arr(i, j, k) / denom : 0.0;
                });
        }
    }
}

void RreaEventAccumulator::AddToField(
    int field_id,
    double r_m,
    double z_m,
    double value)
{
    if (!std::isfinite(value) || value == 0.0) {
        return;
    }
    auto const& geom = m_geom;
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    auto const& domain = geom.Domain();
    int const i_containing = domain.smallEnd(0)
        + static_cast<int>(std::floor((r_m - plo[0]) / dx[0]));
    int const j_containing = domain.smallEnd(1)
        + static_cast<int>(std::floor((z_m - plo[1]) / dx[1]));
    amrex::IntVect const containing_cell(
        AMREX_D_DECL(i_containing, j_containing, 0));
    if (!domain.contains(containing_cell)) {
        return;
    }

    // WarpX 26.06 order-1 charge deposition evaluates the linear shape at
    // x_cell = (x-ProbLo)/dx + domain_lo - 1/2 for a cell-centered target.
    // Reproduce that stencil before the common RZ cell-volume normalization.
    // std::floor is intentional: WarpX evaluates its local coordinate after
    // growing the particle tile, so the equivalent global left index is the
    // mathematical floor even for support immediately below the RZ axis.
    auto const cr = rrea::cic_axis(r_m, plo[0], dx[0], domain.smallEnd(0));
    int const i0 = cr.lo;
    double const wr1 = cr.frac;
    double const wr0 = 1.0 - wr1;
    auto const cz = rrea::cic_axis(z_m, plo[1], dx[1], domain.smallEnd(1));
    int const j0 = cz.lo;
    double const wz1 = cz.frac;
    double const wz0 = 1.0 - wz1;

    for (int rz = 0; rz < 2; ++rz) {
        double const wz = rz == 0 ? wz0 : wz1;
        if (wz == 0.0) {
            continue;
        }
        int recipient_j = j0 + rz;
        if (recipient_j < domain.smallEnd(1)
            || recipient_j > domain.bigEnd(1)) {
            // WarpX leaves this support in a physical ghost cell; it is
            // not folded into the valid domain at an absorbing boundary.
            continue;
        }
        for (int rr = 0; rr < 2; ++rr) {
            double const wr = rr == 0 ? wr0 : wr1;
            double const recipient_value = value * wr * wz;
            if (recipient_value == 0.0) {
                continue;
            }
            int recipient_i = i0 + rr;
            if (recipient_i < domain.smallEnd(0)
                || recipient_i > domain.bigEnd(0)) {
                if (recipient_i == domain.smallEnd(0) - 1
                    && plo[0] == 0.0) {
                    // WarpX's RZ inverse-volume pass folds the mode-0 radial
                    // ghost contribution across the axis with positive sign.
                    recipient_i = domain.smallEnd(0);
                } else {
                    continue;
                }
            }
            AddToRecipientCell(field_id, recipient_i, recipient_j, recipient_value);
        }
    }
}

void RreaEventAccumulator::AddToRecipientCell(
    int field_id,
    int i,
    int j,
    double value)
{
    if (!std::isfinite(value) || value == 0.0) {
        return;
    }
    std::int32_t const route = m_cell_route[
        static_cast<std::size_t>(i - m_domain_ilo)
        + static_cast<std::size_t>(m_domain_nr)
            * static_cast<std::size_t>(j - m_domain_jlo)];
    auto add_to_box = [&](std::size_t box) {
        auto const& arrs = m_box_arrays[box];
        if (field_id < 0) {
            arrs[0](i, j, 0) += value;
            arrs[1](i, j, 0) += value;
        } else {
            arrs[field_id](i, j, 0) += value;
        }
    };
    if (route >= 0) {
        add_to_box(static_cast<std::size_t>(route));
        return;
    }
    if (route <= -2) {
        add_to_box(static_cast<std::size_t>(-(route + 2)));
        m_offrank_ghost_deposit_count += (field_id < 0) ? 2U : 1U;
        return;
    }
    // Beyond even the grown boxes (a deck whose c*dt exceeds n_grow cells): NEVER clamp the deposit
    // into a wrong local cell -- that moves charge/energy and makes results
    // decomposition-dependent.
    // Defer instead; FlushDeferredOffboxDeposits routes it exactly to the
    // owning cell during NormalizeAndSync via one deterministic global order.
    if (field_id < 0) {
        m_deferred_offbox.push_back(DeferredOffboxDeposit{1, i, j, value});
        m_deferred_offbox.push_back(DeferredOffboxDeposit{0, i, j, value});
        m_offrank_clamp_count += 2U;
    } else {
        m_deferred_offbox.push_back(DeferredOffboxDeposit{field_id, i, j, value});
        ++m_offrank_clamp_count;
    }
}

}  // namespace rrea
