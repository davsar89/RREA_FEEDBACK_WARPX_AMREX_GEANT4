#include "rrea/ConductivityPoissonSolver.H"
#include "rrea/RreaConstants.H"

#include <AMReX.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <iostream>

// cylindrical_metric_fix smoke: solve the vacuum Poisson problem for a long
// uniformly charged cylinder (radius a) on an RZ mesh and compare the
// mid-plane radial field against the analytic solution
//     Er(r) = rho r / (2 eps0)          for r <  a
//     Er(r) = rho a^2 / (2 eps0 r)      for r >= a.
// The WarpX-coupled path hands the solver a *Cartesian* Geometry (coord 0),
// which historically produced a 2-D slab solve; the solver's manual
// r-weighting must make Cartesian and CoordSys::RZ geometries produce the
// same, correct cylindrical answer.

namespace {

struct TestDomain {
    amrex::Geometry geom;
    amrex::BoxArray ba;
    amrex::DistributionMapping dm;
};

TestDomain make_domain(int nr, int nz, double r_max_m, double z_max_m, int coord)
{
    amrex::IntVect lo(0);
    amrex::IntVect hi(0);
    hi[0] = nr - 1;
#if (AMREX_SPACEDIM >= 2)
    hi[1] = nz - 1;
#endif
    amrex::Box domain(lo, hi);
    amrex::RealBox real_box;
    real_box.setLo(0, 0.0);
    real_box.setHi(0, r_max_m);
#if (AMREX_SPACEDIM >= 2)
    real_box.setLo(1, 0.0);
    real_box.setHi(1, z_max_m);
#endif
    amrex::Vector<int> periodic(AMREX_SPACEDIM, 0);
    amrex::Geometry geom(domain, &real_box, coord, periodic.data());
    amrex::BoxArray ba(domain);
    ba.maxSize(64);
    amrex::DistributionMapping dm(ba);
    return {geom, ba, dm};
}

int run_case(int coord, char const* label)
{
    constexpr int nr = 128;
    constexpr int nz = 1600;
    constexpr double r_max = 128.0;
    constexpr double z_max = 1600.0;
    constexpr double a_m = 32.0;
    constexpr double rho0 = 1.0e-9;  // C/m^3

    TestDomain dom = make_domain(nr, nz, r_max, z_max, coord);

    amrex::MultiFab rho(dom.ba, dom.dm, 1, 0);
    amrex::MultiFab sigma(dom.ba, dom.dm, 1, 1);
    amrex::MultiFab phi(dom.ba, dom.dm, 1, 1);
    amrex::MultiFab er(dom.ba, dom.dm, 1, 0);
    amrex::MultiFab ez(dom.ba, dom.dm, 1, 0);
    sigma.setVal(0.0);
    phi.setVal(0.0);
    er.setVal(0.0);
    ez.setVal(0.0);

    auto const dx = dom.geom.CellSizeArray();
    auto const plo = dom.geom.ProbLoArray();
    for (amrex::MFIter mfi(rho, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const arr = rho.array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            amrex::ignore_unused(j, k);
            double const r_center = plo[0] + (static_cast<double>(i) + 0.5) * dx[0];
            arr(i, j, k) = (r_center < a_m) ? rho0 : 0.0;
        });
    }

    rrea::ConductivityPoissonState state;
    state.geoms = {dom.geom};
    state.box_arrays = {dom.ba};
    state.distribution_maps = {dom.dm};
    state.phi = {&phi};
    state.rho_c_per_m3 = {&rho};
    state.sigma_s_per_m = {&sigma};
    state.efield_x = {&er};
    state.efield_z = {&ez};

    rrea::ConductivityPoissonConfig config;
    config.dt_s = 1.0e-9;
    config.relative_tolerance = 1.0e-11;
    config.absolute_tolerance = 0.0;
    config.max_mg_iterations = 200;
    config.verbose = 0;

    rrea::ConductivityPoissonSolver::Solve(state, config);

    int const j_mid = nz / 2;
    double max_rel_error = 0.0;
    double max_abs_er = 0.0;
    for (amrex::MFIter mfi(er, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const arr = er.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            if (j != j_mid) {
                return;
            }
            double const r_center = plo[0] + (static_cast<double>(i) + 0.5) * dx[0];
            // Skip the axis cell (the solver defines Er = 0 there by
            // convention), the two cells around the charge edge (second-order
            // central differences smear the kink), and the outer Dirichlet
            // boundary region.
            if (i == 0
                || std::abs(r_center - a_m) < 2.0 * dx[0]
                || r_center > 0.9 * r_max) {
                return;
            }
            double const analytic = (r_center < a_m)
                ? rho0 * r_center / (2.0 * rrea::eps0)
                : rho0 * a_m * a_m / (2.0 * rrea::eps0 * r_center);
            double const rel = std::abs(arr(i, j, k) - analytic) / std::abs(analytic);
            max_rel_error = std::max(max_rel_error, rel);
            max_abs_er = std::max(max_abs_er, std::abs(static_cast<double>(arr(i, j, k))));
        });
    }
    amrex::ParallelDescriptor::ReduceRealMax(max_rel_error);
    amrex::ParallelDescriptor::ReduceRealMax(max_abs_er);

    double const analytic_peak = rho0 * a_m / (2.0 * rrea::eps0);
    amrex::Print() << "ConductivityPoissonSolverSmoke[" << label << "]: "
                   << "max relative Er error = " << max_rel_error
                   << ", peak |Er| = " << max_abs_er
                   << " (analytic peak " << analytic_peak << ")\n";
    if (max_rel_error > 0.02) {
        amrex::Print() << "ConductivityPoissonSolverSmoke[" << label
                       << "]: FAIL (cylindrical metric missing or wrong)\n";
        return 1;
    }
    amrex::Print() << "ConductivityPoissonSolverSmoke[" << label << "]: PASS\n";
    return 0;
}

}  // namespace

int main(int argc, char* argv[])
{
    amrex::Initialize(argc, argv);
    int failures = 0;
    {
        // Cartesian geometry mirrors the WarpX-coupled path (coord_sys = 0).
        failures += run_case(0, "cartesian_geom");
#if (AMREX_SPACEDIM == 2)
        // RZ geometry mirrors the standalone driver; with the solver's manual
        // metric and setMetricTerm(false) both must agree.
        failures += run_case(1, "rz_geom");
#endif
    }
    amrex::Finalize();
    if (failures > 0) {
        std::cerr << "ConductivityPoissonSolverSmoke FAILED\n";
        return 1;
    }
    std::cout << "ConductivityPoissonSolverSmoke passed\n";
    return 0;
}
