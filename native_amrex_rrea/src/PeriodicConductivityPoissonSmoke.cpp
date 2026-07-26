#include "rrea/ConductivityPoissonSolver.H"
#include "rrea/RreaConstants.H"
#include "rrea/RreaFieldInitializer.H"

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
#include <stdexcept>

namespace {

constexpr double pi = 3.141592653589793238462643383279502884;

struct Domain {
    amrex::Geometry geom;
    amrex::BoxArray ba;
    amrex::DistributionMapping dm;
};

Domain make_domain(double r_lo = 0.0)
{
    amrex::IntVect lo(0);
    amrex::IntVect hi(0);
    hi[0] = 15;
#if (AMREX_SPACEDIM >= 2)
    hi[1] = 63;
#endif
    amrex::Box domain(lo, hi);
    amrex::RealBox real_box;
    real_box.setLo(0, r_lo);
    real_box.setHi(0, r_lo + 8.0);
#if (AMREX_SPACEDIM >= 2)
    real_box.setLo(1, 0.0);
    real_box.setHi(1, 2.0 * pi);
#endif
    amrex::Vector<int> periodic(AMREX_SPACEDIM, 0);
#if (AMREX_SPACEDIM >= 2)
    periodic[1] = 1;
#endif
    amrex::Geometry geom(domain, &real_box, 0, periodic.data());
    amrex::BoxArray ba(domain);
    ba.maxSize(8);
    return {geom, ba, amrex::DistributionMapping(ba)};
}

void require(bool condition, char const* message)
{
    if (!condition) {
        throw std::runtime_error(message);
    }
}

template <typename F>
void require_throws(F&& function, char const* message)
{
    bool threw = false;
    try {
        function();
    } catch (std::runtime_error const&) {
        threw = true;
    }
    require(threw, message);
}

int wrap(int j, int lo, int hi) noexcept
{
    int const count = hi - lo + 1;
    int offset = (j - lo) % count;
    if (offset < 0) {
        offset += count;
    }
    return lo + offset;
}

double phi_exact(int j, amrex::Geometry const& geom)
{
#if (AMREX_SPACEDIM >= 2)
    auto const domain = geom.Domain();
    int const jj = wrap(j, domain.smallEnd(1), domain.bigEnd(1));
    double const z = geom.ProbLo(1)
        + (static_cast<double>(jj) + 0.5) * geom.CellSize(1);
    return 37.0 * std::cos(z);
#else
    amrex::ignore_unused(j, geom);
    return 0.0;
#endif
}

void fill_periodic_phi(amrex::MultiFab& phi, amrex::Geometry const& geom)
{
    phi.setVal(0.0);
    for (amrex::MFIter mfi(phi, false); mfi.isValid(); ++mfi) {
        auto const bx = amrex::grow(mfi.validbox(), phi.nGrowVect());
        auto const value = phi.array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            value(i, j, k) = phi_exact(j, geom);
        });
    }
    phi.FillBoundary(geom.periodicity());
}

void fill_rho_for_target(
    amrex::MultiFab& rho,
    amrex::Geometry const& geom,
    double beta)
{
#if (AMREX_SPACEDIM >= 2)
    double const dz = geom.CellSize(1);
    double const lambda = 4.0 * std::pow(std::sin(0.5 * dz), 2) / (dz * dz);
#else
    double const lambda = 0.0;
#endif
    for (amrex::MFIter mfi(rho, false); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const value = rho.array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            value(i, j, k) = beta * lambda * phi_exact(j, geom);
        });
    }
}

rrea::ConductivityPoissonState make_state(
    Domain const& domain,
    amrex::MultiFab& phi,
    amrex::MultiFab const& rho,
    amrex::MultiFab const& sigma,
    amrex::MultiFab const& boundary,
    amrex::MultiFab& er,
    amrex::MultiFab& ez)
{
    rrea::ConductivityPoissonState state;
    state.geoms = {domain.geom};
    state.box_arrays = {domain.ba};
    state.distribution_maps = {domain.dm};
    state.phi = {&phi};
    state.rho_c_per_m3 = {&rho};
    state.sigma_s_per_m = {&sigma};
    state.phi_boundary = {&boundary};
    state.efield_x = {&er};
    state.efield_z = {&ez};
    return state;
}

void check_solution(
    amrex::MultiFab const& phi,
    amrex::MultiFab const& ez,
    amrex::Geometry const& geom,
    char const* label)
{
    double max_phi_error = 0.0;
    double max_ez_error = 0.0;
    double seam_ez_error = 0.0;
#if (AMREX_SPACEDIM >= 2)
    int const jlo = geom.Domain().smallEnd(1);
    int const jhi = geom.Domain().bigEnd(1);
    double const dz = geom.CellSize(1);
#endif
    for (amrex::MFIter mfi(phi, false); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const p = phi.const_array(mfi);
        auto const e = ez.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            max_phi_error = std::max(
                max_phi_error,
                std::abs(static_cast<double>(p(i, j, k)) - phi_exact(j, geom)));
#if (AMREX_SPACEDIM >= 2)
            double const z = geom.ProbLo(1)
                + (static_cast<double>(j) + 0.5) * dz;
            double const expected_ez = 37.0 * std::sin(z) * std::sin(dz) / dz;
            double const error =
                std::abs(static_cast<double>(e(i, j, k)) - expected_ez);
            max_ez_error = std::max(max_ez_error, error);
            if (j == jlo || j == jhi) {
                seam_ez_error = std::max(seam_ez_error, error);
            }
#endif
        });
    }
    amrex::ParallelDescriptor::ReduceRealMax(max_phi_error);
    amrex::ParallelDescriptor::ReduceRealMax(max_ez_error);
    amrex::ParallelDescriptor::ReduceRealMax(seam_ez_error);
    amrex::Print() << "PeriodicConductivityPoissonSmoke[" << label
                   << "]: phi_error=" << max_phi_error
                   << " Ez_error=" << max_ez_error
                   << " seam_Ez_error=" << seam_ez_error << "\n";
    require(max_phi_error < 1.0e-7, "periodic Poisson phi error is too large");
    require(max_ez_error < 1.0e-7, "periodic E-from-phi error is too large");
    require(seam_ez_error < 1.0e-7, "periodic seam used a clamped E stencil");
}

void run_periodic_solver_cases()
{
#if (AMREX_SPACEDIM < 2)
    return;
#else
    Domain domain = make_domain();
    amrex::MultiFab phi(domain.ba, domain.dm, 1, 1);
    amrex::MultiFab er(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab ez(domain.ba, domain.dm, 1, 0);
    er.setVal(0.0);
    ez.setVal(0.0);

    // First isolate the periodic E-from-phi stencil from the solve.  The
    // manufactured potential has unequal first/last cell values, so endpoint
    // clamping produces an O(1) seam error.
    fill_periodic_phi(phi, domain.geom);
    rrea::ConductivityPoissonSolver::ComputeElectricFieldFromPhi(
        er, ez, phi, domain.geom);
    check_solution(phi, ez, domain.geom, "periodic_derivative");
    phi.setVal(0.0);

    rrea::ConductivityPoissonSolver solver;
    rrea::ConductivityPoissonConfig config;
    config.relative_tolerance = 1.0e-12;
    config.absolute_tolerance = 0.0;
    config.static_relative_tolerance = 1.0e-12;
    config.static_absolute_tolerance = 0.0;
    config.max_mg_iterations = 200;
    config.max_bottom_iterations = 20;
    config.verbose = 0;

    // The background-charge constructor must use the same periodic seam
    // stencil as the Poisson operator.
    amrex::MultiFab phi_background(domain.ba, domain.dm, 1, 1);
    amrex::MultiFab rho_background(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab expected_background_rho(domain.ba, domain.dm, 1, 0);
    fill_periodic_phi(phi_background, domain.geom);
    fill_rho_for_target(expected_background_rho, domain.geom, rrea::eps0);
    rrea::RreaFieldInitializer::ComputeBackgroundChargeDensity(
        rho_background, phi_background, domain.geom);
    double max_rho_error = 0.0;
    for (amrex::MFIter mfi(rho_background, false); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const actual = rho_background.const_array(mfi);
        auto const expected = expected_background_rho.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            max_rho_error = std::max(
                max_rho_error,
                std::abs(
                    static_cast<double>(actual(i, j, k))
                    - static_cast<double>(expected(i, j, k))));
        });
    }
    amrex::ParallelDescriptor::ReduceRealMax(max_rho_error);
    require(max_rho_error < 1.0e-20,
            "periodic background-charge seam stencil disagrees with Poisson");

    rrea::FieldInitializerConfig incompatible;
    incompatible.ez_acceleration_v_per_m = -1000.0;
    incompatible.acceleration_z_max_m = domain.geom.ProbHi(1);
    require_throws(
        [&]() {
            rrea::RreaFieldInitializer::InitializePhi(
                phi, domain.geom, incompatible);
        },
        "non-single-valued periodic background potential was accepted");

    rrea::FieldInitializerConfig compatible = incompatible;
    compatible.ez_acceleration_v_per_m = 0.0;
    rrea::RreaFieldInitializer::InitializePhi(phi, domain.geom, compatible);
    require(phi.norm0(0, 0, true) == 0.0,
            "zero periodic background initializer did not remain zero");

    Domain annular = make_domain(1.0);
    amrex::MultiFab annular_phi(annular.ba, annular.dm, 1, 1);
    amrex::MultiFab annular_rho(annular.ba, annular.dm, 1, 0);
    amrex::MultiFab annular_sigma(annular.ba, annular.dm, 1, 1);
    amrex::MultiFab annular_boundary(annular.ba, annular.dm, 1, 1);
    amrex::MultiFab annular_er(annular.ba, annular.dm, 1, 0);
    amrex::MultiFab annular_ez(annular.ba, annular.dm, 1, 0);
    annular_phi.setVal(0.0);
    annular_rho.setVal(0.0);
    annular_sigma.setVal(0.0);
    annular_boundary.setVal(0.0);
    auto annular_state = make_state(
        annular,
        annular_phi,
        annular_rho,
        annular_sigma,
        annular_boundary,
        annular_er,
        annular_ez);
    require_throws(
        [&]() { solver.SolveStatic(annular_state, config); },
        "annular/nonzero ProbLo(r) Poisson domain was accepted");
#endif
}

}  // namespace

int main(int argc, char** argv)
{
    amrex::Initialize(argc, argv);
    int result = 0;
    try {
        run_periodic_solver_cases();
        amrex::Print() << "rrea_periodic_conductivity_poisson_smoke passed\n";
    } catch (std::exception const& exc) {
        result = 1;
        amrex::AllPrint()
            << "rrea_periodic_conductivity_poisson_smoke failed: "
            << exc.what() << "\n";
    }
    amrex::Finalize();
    return result;
}
