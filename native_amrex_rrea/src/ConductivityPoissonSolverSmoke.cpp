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
#include <limits>
#include <memory>
#include <stdexcept>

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

TestDomain make_domain(
    int nr,
    int nz,
    double r_max_m,
    double z_max_m,
    int coord,
    int index_offset = 0)
{
    amrex::IntVect lo(index_offset);
    amrex::IntVect hi(index_offset);
    hi[0] = index_offset + nr - 1;
#if (AMREX_SPACEDIM >= 2)
    hi[1] = index_offset + nz - 1;
#endif
#if (AMREX_SPACEDIM >= 3)
    lo[2] = 0;
    hi[2] = 0;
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

int run_invalid_face_sigma_case(double invalid_sigma, char const* label)
{
    TestDomain dom = make_domain(8, 8, 8.0, 8.0, 0);
    amrex::MultiFab rho(dom.ba, dom.dm, 1, 0);
    amrex::MultiFab phi(dom.ba, dom.dm, 1, 1);
    amrex::MultiFab er(dom.ba, dom.dm, 1, 0);
    amrex::MultiFab ez(dom.ba, dom.dm, 1, 0);
    rho.setVal(0.0);
    phi.setVal(0.0);
    er.setVal(0.0);
    ez.setVal(0.0);
    amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM> sigma_face;
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        amrex::BoxArray face_ba = dom.ba;
        face_ba.surroundingNodes(dir);
        sigma_face[dir] = std::make_unique<amrex::MultiFab>(
            face_ba, dom.dm, 1, 0);
        sigma_face[dir]->setVal(invalid_sigma);
    }

    rrea::ConductivityPoissonState state;
    state.geoms = {dom.geom};
    state.box_arrays = {dom.ba};
    state.distribution_maps = {dom.dm};
    state.phi = {&phi};
    state.rho_c_per_m3 = {&rho};
    state.sigma_face_s_per_m = {amrex::GetArrOfConstPtrs(sigma_face)};
    state.efield_x = {&er};
    state.efield_z = {&ez};
    rrea::ConductivityPoissonConfig config;
    config.dt_s = 1.0e-9;
    bool threw = false;
    try {
        rrea::ConductivityPoissonSolver solver;
        solver.Solve(state, config);
    } catch (std::runtime_error const&) {
        threw = true;
    }
    if (!threw) {
        amrex::Print() << "ConductivityPoissonSolverSmoke[" << label
                       << "]: FAIL (invalid face sigma was silently clamped)\n";
        return 1;
    }
    return 0;
}

int run_invalid_face_layout_case(bool invalid_sigma_layout, char const* label)
{
    TestDomain dom = make_domain(8, 8, 8.0, 8.0, 0);
    amrex::MultiFab rho(dom.ba, dom.dm, 1, 0);
    amrex::MultiFab sigma(dom.ba, dom.dm, 1, 1);
    amrex::MultiFab phi(dom.ba, dom.dm, 1, 1);
    amrex::MultiFab er(dom.ba, dom.dm, 1, 0);
    amrex::MultiFab ez(dom.ba, dom.dm, 1, 0);
    rho.setVal(0.0);
    sigma.setVal(0.0);
    phi.setVal(0.0);
    er.setVal(0.0);
    ez.setVal(0.0);

    amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM> sigma_face;
    amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM> efield_face;
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        amrex::BoxArray face_ba = dom.ba;
        face_ba.surroundingNodes(dir);
        sigma_face[dir] = std::make_unique<amrex::MultiFab>(
            face_ba, dom.dm, 1, 0);
        efield_face[dir] = std::make_unique<amrex::MultiFab>(
            face_ba, dom.dm, 1, 0);
        sigma_face[dir]->setVal(0.0);
        efield_face[dir]->setVal(0.0);
    }
    // A cell-centered array is a valid MultiFab but is not a valid face in
    // this interface.  Fail before MLMG can consume a mismatched layout.
    auto wrong = std::make_unique<amrex::MultiFab>(dom.ba, dom.dm, 1, 0);
    wrong->setVal(0.0);
    if (invalid_sigma_layout) {
        sigma_face[0] = std::move(wrong);
    } else {
        efield_face[0] = std::move(wrong);
    }

    rrea::ConductivityPoissonState state;
    state.geoms = {dom.geom};
    state.box_arrays = {dom.ba};
    state.distribution_maps = {dom.dm};
    state.phi = {&phi};
    state.rho_c_per_m3 = {&rho};
    if (invalid_sigma_layout) {
        state.sigma_face_s_per_m = {amrex::GetArrOfConstPtrs(sigma_face)};
    } else {
        state.sigma_s_per_m = {&sigma};
        state.efield_face = {amrex::GetArrOfPtrs(efield_face)};
    }
    state.efield_x = {&er};
    state.efield_z = {&ez};
    rrea::ConductivityPoissonConfig config;
    config.dt_s = 1.0e-9;
    bool threw = false;
    try {
        rrea::ConductivityPoissonSolver solver;
        solver.Solve(state, config);
    } catch (std::runtime_error const&) {
        threw = true;
    }
    if (!threw) {
        amrex::Print() << "ConductivityPoissonSolverSmoke[" << label
                       << "]: FAIL (mismatched face layout was accepted)\n";
        return 1;
    }
    return 0;
}

void fill_charged_cylinder(
    amrex::MultiFab& rho,
    amrex::Geometry const& geom,
    double a_m,
    double rho0)
{
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    auto const index_domain = geom.Domain();
    for (amrex::MFIter mfi(rho, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const arr = rho.array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            amrex::ignore_unused(j, k);
            double const r_center = plo[0]
                + (static_cast<double>(i - index_domain.smallEnd(0)) + 0.5)
                    * dx[0];
            arr(i, j, k) = (r_center < a_m) ? rho0 : 0.0;
        });
    }
}

int run_case(int coord, char const* label, int index_offset = 0)
{
    constexpr int nr = 128;
    constexpr int nz = 1600;
    constexpr double r_max = 128.0;
    constexpr double z_max = 1600.0;
    constexpr double a_m = 32.0;
    constexpr double rho0 = 1.0e-9;  // C/m^3

    TestDomain dom = make_domain(nr, nz, r_max, z_max, coord, index_offset);

    amrex::MultiFab rho(dom.ba, dom.dm, 1, 0);
    amrex::MultiFab sigma(dom.ba, dom.dm, 1, 1);
    amrex::MultiFab div_j(dom.ba, dom.dm, 1, 0);
    amrex::MultiFab phi(dom.ba, dom.dm, 1, 1);
    amrex::MultiFab er(dom.ba, dom.dm, 1, 0);
    amrex::MultiFab ez(dom.ba, dom.dm, 1, 0);
    // Static correction must not read conductivity or div(J), even when the
    // common evolution-state fields contain non-finite sentinels.
    sigma.setVal(std::numeric_limits<double>::quiet_NaN());
    div_j.setVal(std::numeric_limits<double>::quiet_NaN());
    phi.setVal(0.0);
    er.setVal(0.0);
    ez.setVal(0.0);

    auto const dx = dom.geom.CellSizeArray();
    auto const plo = dom.geom.ProbLoArray();
    auto const index_domain = dom.geom.Domain();
    fill_charged_cylinder(rho, dom.geom, a_m, rho0);

    rrea::ConductivityPoissonState state;
    state.geoms = {dom.geom};
    state.box_arrays = {dom.ba};
    state.distribution_maps = {dom.dm};
    state.phi = {&phi};
    state.rho_c_per_m3 = {&rho};
    state.div_j_pic_c_per_m3_s = {&div_j};
    state.sigma_s_per_m = {&sigma};
    state.efield_x = {&er};
    state.efield_z = {&ez};

    rrea::ConductivityPoissonConfig config;
    // SolveStatic must override an evolution dt and exercise the dt=0
    // beta=eps0/Gauss-correction path.
    config.dt_s = 1.0e-9;
    config.relative_tolerance = 1.0e-11;
    config.absolute_tolerance = 0.0;
    config.max_mg_iterations = 200;
    config.verbose = 0;

    rrea::ConductivityPoissonSolver solver;
    solver.SolveStatic(state, config);
    auto const& solve_diag = solver.LastSolveDiagnostics();
    if (!solve_diag.static_solve || solve_diag.dt_s != 0.0
        || !std::isfinite(solve_diag.normalized_final_residual)
        || solve_diag.normalized_final_residual > 1.0e-8
        || !std::isfinite(solve_diag.normalized_boundary_flux_mismatch)
        || solve_diag.normalized_boundary_flux_mismatch > 1.0e-8
        || std::abs(solve_diag.rhs_integral) <= 1.0e-12) {
        amrex::Print() << "ConductivityPoissonSolverSmoke[" << label
                       << "]: FAIL (static solve diagnostics invalid)\n";
        return 1;
    }

    int const j_mid = index_domain.smallEnd(1) + nz / 2;
    double max_rel_error = 0.0;
    double max_abs_er = 0.0;
    for (amrex::MFIter mfi(er, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const arr = er.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            if (j != j_mid) {
                return;
            }
            double const r_center = plo[0]
                + (static_cast<double>(i - index_domain.smallEnd(0)) + 0.5)
                    * dx[0];
            // Skip the axis cell (the solver defines Er = 0 there by
            // convention), the two cells around the charge edge (second-order
            // central differences smear the kink), and the outer Dirichlet
            // boundary region.
            if (i == index_domain.smallEnd(0)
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
                   << " (analytic peak " << analytic_peak << ")"
                   << ", normalized residual = "
                   << solve_diag.normalized_final_residual
                   << ", boundary-flux mismatch = "
                   << solve_diag.normalized_boundary_flux_mismatch
                   << ", integrated rhs = " << solve_diag.rhs_integral
                   << ", integrated boundary flux = "
                   << solve_diag.boundary_flux_integral << "\n";
    if (max_rel_error > 0.02) {
        amrex::Print() << "ConductivityPoissonSolverSmoke[" << label
                       << "]: FAIL (cylindrical metric missing or wrong)\n";
        return 1;
    }
    amrex::Print() << "ConductivityPoissonSolverSmoke[" << label << "]: PASS\n";
    return 0;
}

// beta_assembly_2026_07: with uniform sigma and fixed rho the implicit
// operator -div((eps0 + dt*sigma) grad phi) = rho scales the vacuum solution
// by exactly eps0/(eps0 + dt*sigma); at sigma = eps0/dt the factor is 1/2.
// This pins the beta ASSEMBLY only -- Maxwell relaxation is a coupled-loop
// property (rho advanced by the fluid current) and is not observable in a
// single solve.  The reference is the dt=0 solve of the SAME fixture, not
// the analytic curve: ComputeBeta's setBndry(eps0) leaves the outermost
// faces at 1.5*eps0, so the exact 1/2 holds only away from the boundary --
// the comparison uses the same masked region as run_case.  div_j is zeroed
// (BuildRhs subtracts dt*div_j whenever present; the static case's NaN
// sentinel would poison the RHS here).
int run_beta_assembly_case(int coord, char const* label)
{
    constexpr int nr = 128;
    constexpr int nz = 1600;
    constexpr double r_max = 128.0;
    constexpr double z_max = 1600.0;
    constexpr double a_m = 32.0;
    constexpr double rho0 = 1.0e-9;  // C/m^3
    constexpr double big_dt_s = 1.0e-9;

    TestDomain dom = make_domain(nr, nz, r_max, z_max, coord);

    amrex::MultiFab rho(dom.ba, dom.dm, 1, 0);
    amrex::MultiFab sigma(dom.ba, dom.dm, 1, 1);
    amrex::MultiFab div_j(dom.ba, dom.dm, 1, 0);
    amrex::MultiFab phi(dom.ba, dom.dm, 1, 1);
    amrex::MultiFab er(dom.ba, dom.dm, 1, 0);
    amrex::MultiFab er_static(dom.ba, dom.dm, 1, 0);
    amrex::MultiFab ez(dom.ba, dom.dm, 1, 0);
    sigma.setVal(rrea::eps0 / big_dt_s);
    div_j.setVal(0.0);
    phi.setVal(0.0);
    er.setVal(0.0);
    ez.setVal(0.0);
    fill_charged_cylinder(rho, dom.geom, a_m, rho0);

    rrea::ConductivityPoissonState state;
    state.geoms = {dom.geom};
    state.box_arrays = {dom.ba};
    state.distribution_maps = {dom.dm};
    state.phi = {&phi};
    state.rho_c_per_m3 = {&rho};
    state.div_j_pic_c_per_m3_s = {&div_j};
    state.sigma_s_per_m = {&sigma};
    state.efield_x = {&er};
    state.efield_z = {&ez};

    rrea::ConductivityPoissonConfig config;
    config.dt_s = big_dt_s;
    config.relative_tolerance = 1.0e-11;
    config.absolute_tolerance = 0.0;
    config.max_mg_iterations = 200;
    config.verbose = 0;

    rrea::ConductivityPoissonSolver solver;
    solver.SolveStatic(state, config);
    amrex::MultiFab::Copy(er_static, er, 0, 0, 1, 0);
    phi.setVal(0.0);
    er.setVal(0.0);
    ez.setVal(0.0);
    solver.Solve(state, config);
    auto const& solve_diag = solver.LastSolveDiagnostics();
    if (solve_diag.static_solve || solve_diag.dt_s != big_dt_s
        || !std::isfinite(solve_diag.normalized_final_residual)
        || solve_diag.normalized_final_residual > 1.0e-8) {
        amrex::Print() << "ConductivityPoissonSolverSmoke[" << label
                       << "]: FAIL (implicit solve diagnostics invalid)\n";
        return 1;
    }

    auto const dx = dom.geom.CellSizeArray();
    auto const plo = dom.geom.ProbLoArray();
    auto const index_domain = dom.geom.Domain();
    int const j_mid = index_domain.smallEnd(1) + nz / 2;
    double max_rel_error = 0.0;
    for (amrex::MFIter mfi(er, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const arr = er.const_array(mfi);
        auto const ref = er_static.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            if (j != j_mid) {
                return;
            }
            double const r_center = plo[0]
                + (static_cast<double>(i - index_domain.smallEnd(0)) + 0.5)
                    * dx[0];
            if (i == index_domain.smallEnd(0)
                || std::abs(r_center - a_m) < 2.0 * dx[0]
                || r_center > 0.9 * r_max) {
                return;
            }
            double const want = 0.5 * ref(i, j, k);
            if (want == 0.0) {
                return;
            }
            double const rel = std::abs(arr(i, j, k) - want) / std::abs(want);
            max_rel_error = std::max(max_rel_error, rel);
        });
    }
    amrex::ParallelDescriptor::ReduceRealMax(max_rel_error);
    amrex::Print() << "ConductivityPoissonSolverSmoke[" << label << "]: "
                   << "max |E_dt - 0.5 E_0| relative error = "
                   << max_rel_error << "\n";
    if (max_rel_error > 0.02) {
        amrex::Print() << "ConductivityPoissonSolverSmoke[" << label
                       << "]: FAIL (beta = eps0 + dt*sigma assembly wrong)\n";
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
        failures += run_invalid_face_sigma_case(-1.0, "negative_face_sigma");
        failures += run_invalid_face_sigma_case(
            std::numeric_limits<double>::quiet_NaN(), "nan_face_sigma");
        failures += run_invalid_face_layout_case(
            true, "wrong_sigma_face_layout");
        failures += run_invalid_face_layout_case(
            false, "wrong_efield_face_layout");
        // Cartesian geometry mirrors the WarpX-coupled path (coord_sys = 0).
        failures += run_case(0, "cartesian_geom_nonzero_index_domain", 7);
        failures += run_beta_assembly_case(0, "beta_assembly_uniform_sigma");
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
