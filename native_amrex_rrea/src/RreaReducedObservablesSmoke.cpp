#include "rrea/RreaSmokeDomain.H"
#include "rrea/RreaGpuSmoke.H"
// Analytic pin for the field-based reduced-CSV observables
// (rrea/RreaReducedObservables.H), exact by construction on a 4x4 RZ box
// with dr = dz = 1, where the cell volumes are pi(2i+1).

#include "rrea/RreaReducedObservables.H"

#include <AMReX.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MFIter.H>
#include <AMReX_MultiFab.H>

#include <cmath>
#include <iostream>
#include <string>

namespace {

using rrea::smoke::TestDomain;

TestDomain make_domain(int nr, int nz)
{
    return rrea::smoke::MakeRzDomain(nr, nz, nr, nz, /*max_box=*/0);
}

void check(bool ok, std::string const& what)
{
    if (!ok) {
        std::cerr << "FAIL " << what << "\n";
        amrex::Abort("rrea_reduced_observables_smoke: " + what);
    }
    std::cout << "PASS " << what << "\n";
}

bool close(double a, double b, double rel = 1.0e-12)
{
    double const scale = std::max({std::abs(a), std::abs(b), 1.0e-300});
    return std::abs(a - b) <= rel * scale;
}

template <typename F>
void fill(amrex::MultiFab& mf, F&& f)
{
    for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto arr = mf.array(mfi);
        rrea::GpuSynchronize();
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) {
            arr(i, j, k) = static_cast<amrex::Real>(f(i, j));
        });
    }
}

void run()
{
    auto const dom = make_domain(4, 4);
    amrex::MultiFab ez(dom.ba, dom.dm, 1, 0);
    amrex::MultiFab aux(dom.ba, dom.dm, 1, 0);
    // Two conduction rings of equal sigma|Ez| at (i, j) = (0, 1) and (2, 3):
    // their weights are the shell volumes pi and 5 pi, so <r^2> =
    // (0.25 + 5 * 6.25) / 6 = 5.25, <z> = 19/6 and var(z) = 5/9.
    auto const ring = [](int i, int j) {
        return (i == 0 && j == 1) || (i == 2 && j == 3);
    };
    fill(ez, [&](int i, int j) { return ring(i, j) ? -50.0 : 0.0; });
    fill(aux, [&](int i, int j) { return ring(i, j) ? 2.0 : 0.0; });
    auto const m = rrea::ohmic_discharge_metrics_rz(
        ez, aux, dom.geom, 0.0, 4.0, 1.0e9);
    check(close(m.fluid_current_rms_r_m, std::sqrt(5.25))
              && close(m.fluid_current_rms_z_m, std::sqrt(5.0) / 3.0),
          "ohmic rings: volume-weighted rms_r and rms_z");
}

}  // namespace

int main(int argc, char** argv)
{
    rrea::smoke::InitializeAmrexSmoke(argc, argv);
    run();
    std::cout << "rrea_reduced_observables_smoke: all pins passed\n";
    amrex::Finalize();
    return 0;
}
