#include "rrea/RreaFieldHandoff.H"

#include <AMReX.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MFIter.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <stdexcept>
#include <tuple>

namespace {

struct TestDomain {
    amrex::Geometry geom;
    amrex::BoxArray cells;
    amrex::DistributionMapping dm;
};

TestDomain make_domain()
{
    amrex::IntVect lo(0);
    amrex::IntVect hi(0);
    hi[0] = 7;
#if (AMREX_SPACEDIM >= 2)
    hi[1] = 7;
#endif
    amrex::Box domain(lo, hi);
    amrex::RealBox real_box;
    real_box.setLo(0, 0.0);
    real_box.setHi(0, 8.0);
#if (AMREX_SPACEDIM >= 2)
    real_box.setLo(1, 0.0);
    real_box.setHi(1, 8.0);
#endif
    amrex::Vector<int> periodic(AMREX_SPACEDIM, 0);
#if (AMREX_SPACEDIM >= 2)
    periodic[1] = 1;
#endif
    amrex::Geometry geom(domain, &real_box, 0, periodic.data());
    amrex::BoxArray cells(domain);
    cells.maxSize(4);
    amrex::DistributionMapping dm(cells);
    return {geom, cells, dm};
}

amrex::Real cell_value(int i, int j)
{
    return static_cast<amrex::Real>(100 * i + j);
}

int wrap(int index, int lo, int length)
{
    int shifted = (index - lo) % length;
    if (shifted < 0) {
        shifted += length;
    }
    return lo + shifted;
}

amrex::Real expected_value(
    int i,
    int j,
    amrex::IndexType const& type,
    amrex::Box const& domain)
{
    amrex::Real sum = amrex::Real(0.0);
    int count = 0;
    for (int di = type.nodeCentered(0) ? -1 : 0; di <= 0; ++di) {
        int const ii = std::max(
            domain.smallEnd(0), std::min(domain.bigEnd(0), i + di));
#if (AMREX_SPACEDIM >= 2)
        for (int dj = type.nodeCentered(1) ? -1 : 0; dj <= 0; ++dj) {
            int const jj = wrap(
                j + dj, domain.smallEnd(1), domain.length(1));
            sum += cell_value(ii, jj);
            ++count;
        }
#else
        amrex::ignore_unused(j);
        sum += cell_value(ii, 0);
        ++count;
#endif
    }
    return sum / static_cast<amrex::Real>(count);
}

void require(bool condition, char const* message)
{
    if (!condition) {
        throw std::runtime_error(message);
    }
}

void run_staggering_case(
    TestDomain const& test,
    amrex::IntVect const& nodal,
    char const* label)
{
    amrex::MultiFab cell(test.cells, test.dm, 1, 0);
    for (amrex::MFIter mfi(cell); mfi.isValid(); ++mfi) {
        auto const box = mfi.validbox();
        auto const values = cell.array(mfi);
        amrex::LoopOnCpu(box, [&](int i, int j, int k) noexcept {
            values(i, j, k) = cell_value(i, j);
        });
    }

    amrex::BoxArray native_boxes = amrex::convert(test.cells, nodal);
    amrex::MultiFab native(native_boxes, test.dm, 1, 1);
    native.setVal(-1234567.0);
    rrea::InterpolateCellCenteredToNative(cell, native, test.geom);

    amrex::Long mismatches = 0;
    amrex::Long seam_samples = 0;
    amrex::Long duplicate_samples = 0;
    std::map<std::tuple<int, int, int>, amrex::Real> first_values;
    auto const domain = test.geom.Domain();
    for (amrex::MFIter mfi(native); mfi.isValid(); ++mfi) {
        auto const box = mfi.validbox();
        auto const values = native.const_array(mfi);
        amrex::LoopOnCpu(box, [&](int i, int j, int k) noexcept {
            amrex::Real const expected = expected_value(
                i, j, native.ixType(), domain);
            amrex::Real const actual = values(i, j, k);
            if (actual != expected) {
                ++mismatches;
            }
#if (AMREX_SPACEDIM >= 2)
            if (native.ixType().nodeCentered(1)
                && (j == domain.smallEnd(1) || j == domain.bigEnd(1) + 1)) {
                ++seam_samples;
            }
#endif
            auto const key = std::make_tuple(i, j, k);
            auto const [it, inserted] = first_values.emplace(key, actual);
            if (!inserted) {
                ++duplicate_samples;
                if (it->second != actual) {
                    ++mismatches;
                }
            }
        });
    }
    amrex::ParallelDescriptor::ReduceLongSum(mismatches);
    amrex::ParallelDescriptor::ReduceLongSum(seam_samples);
    amrex::ParallelDescriptor::ReduceLongSum(duplicate_samples);
    require(mismatches == 0, label);
#if (AMREX_SPACEDIM >= 2)
    if (nodal[1] != 0) {
        require(seam_samples > 0, "periodic nodal seam was not exercised");
    }
#endif
    if (amrex::ParallelDescriptor::NProcs() == 1) {
        require(duplicate_samples > 0, "overlapping valid nodes were not exercised");
    }
}

}  // namespace

int main(int argc, char* argv[])
{
    amrex::Initialize(argc, argv);
    int status = 0;
    {
        try {
            auto const test = make_domain();
            amrex::IntVect phi_type(0);
            phi_type[0] = 1;
#if (AMREX_SPACEDIM >= 2)
            phi_type[1] = 1;
#endif
            run_staggering_case(
                test, phi_type, "node/node handoff mismatch or unsynchronized duplicate");

            amrex::IntVect er_type(0);
            er_type[0] = 1;
            run_staggering_case(
                test, er_type, "radial-face handoff mismatch or unsynchronized duplicate");

            amrex::IntVect ez_type(0);
#if (AMREX_SPACEDIM >= 2)
            ez_type[1] = 1;
#endif
            run_staggering_case(
                test, ez_type, "axial-face handoff mismatch or unsynchronized duplicate");

            if (amrex::ParallelDescriptor::IOProcessor()) {
                std::cout << "RREA field handoff smoke passed\n";
            }
        } catch (std::exception const& error) {
            std::cerr << "RREA field handoff smoke failed: " << error.what() << '\n';
            status = 1;
        }
    }
    amrex::Finalize();
    return status;
}
