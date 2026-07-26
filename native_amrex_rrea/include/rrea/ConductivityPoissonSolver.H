#ifndef RREA_CONDUCTIVITY_POISSON_SOLVER_H
#define RREA_CONDUCTIVITY_POISSON_SOLVER_H

#include <AMReX_Array.H>
#include <AMReX_BCRec.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MLABecLaplacian.H>
#include <AMReX_MLMG.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Vector.H>

#include <memory>
#include <string>

namespace rrea {

struct ConductivityPoissonConfig {
    double dt_s = 0.0;
    double relative_tolerance = 1.0e-10;
    double absolute_tolerance = 1.0e-12;
    // Static initialization/corrector tolerances are separate because a
    // fixed absolute evolution tolerance can exceed the complete Gauss-law
    // RHS in low-charge states and accept a normalized residual of one.
    // (static_corrector_noise_floor_2026_07 postmortem: a 1e-16 absolute
    // floor was briefly tried for the photon-absorption fixture's noise-RHS
    // divergence, but it silently truncated the direct-PIC-charge gate's
    // legitimately tiny ~8e-13 Gauss RHS at a normalized residual of 1e-4,
    // so the strict zero floor is certified and restored as the default.
    // static_corrector_divergence_2026_07 correction: the anisotropy
    // explanation for the absorption fixture did NOT hold — on its isotropic
    // 32-cell radial grid the V-cycle still diverges (x1.07/iter, verbose=2
    // trace, vs x1.56/iter at 4.25:1).  The manually r-weighted operator's
    // rediscretized coarse hierarchy is the amplifier — the same instability
    // class already documented below for the periodic axis case.  Affected
    // VALIDATION FIXTURES whose physics does not depend on the static
    // corrector may scope an absolute floor via the existing
    // rrea.poisson_static_absolute_tolerance input; never raise this
    // default above zero globally.)
    double static_relative_tolerance = 1.0e-10;
    double static_absolute_tolerance = 0.0;
    int max_mg_iterations = 200;
    int verbose = 0;
    // poisson_solver_reuse_2026_07: optional MLMG bottom-solver knobs.  The
    // defaults leave the AMReX built-in behavior completely untouched so the
    // production path stays bitwise-identical; they exist for tolerance /
    // bottom-solver sensitivity studies only.
    //   bottom_solver: "default" | "smoother" | "bicgstab" | "cg" | "bicgcg"
    //                  | "cgbicg"
    //   max_bottom_iterations / bottom_relative_tolerance: negative values
    //   mean "keep the AMReX default".
    std::string bottom_solver = "default";
    int max_bottom_iterations = -1;
    double bottom_relative_tolerance = -1.0;
    int bottom_verbose = 0;
};

struct ConductivityPoissonState {
    amrex::Vector<amrex::Geometry> geoms;
    amrex::Vector<amrex::BoxArray> box_arrays;
    amrex::Vector<amrex::DistributionMapping> distribution_maps;
    amrex::Vector<amrex::MultiFab*> phi;
    amrex::Vector<amrex::MultiFab const*> rho_c_per_m3;
    amrex::Vector<amrex::MultiFab const*> div_j_pic_c_per_m3_s;
    amrex::Vector<amrex::MultiFab const*> rho_external_c_per_m3;
    amrex::Vector<amrex::MultiFab const*> sigma_s_per_m;
    // Optional physical (unweighted) face conductivity.  When present for an
    // evolution solve, these coefficients are the authoritative carrier
    // current discretization; the solver forms eps0 + dt*sigma directly on
    // each face instead of averaging a cell-centered diagnostic sigma.
    amrex::Vector<amrex::Array<amrex::MultiFab const*, AMREX_SPACEDIM>>
        sigma_face_s_per_m;
    amrex::Vector<amrex::MultiFab const*> phi_boundary;
    amrex::Vector<amrex::MultiFab*> efield_x;
    amrex::Vector<amrex::MultiFab*> efield_z;
    // Optional physical face electric-field output.  MLABecLaplacian returns
    // -beta*grad(phi) with the private cylindrical metric already applied;
    // Solve divides by that exact weighted beta, synchronizes shared faces,
    // and then averages these authoritative face fields to efield_x/z.
    amrex::Vector<amrex::Array<amrex::MultiFab*, AMREX_SPACEDIM>> efield_face;
};

// Algebraic residual diagnostics from the exact discrete operator used by
// the solve.  For dt_s == 0 this is the operator-consistent Gauss-law
// residual of the static Poisson correction.
struct ConductivityPoissonSolveDiagnostics {
    double dt_s = 0.0;
    double rhs_norm_inf = 0.0;
    double initial_residual_norm_inf = 0.0;
    double final_residual_norm_inf = 0.0;
    double normalized_final_residual = 0.0;
    // Global finite-volume compatibility check for the exact face fluxes and
    // cylindrically weighted RHS used by MLABecLaplacian.  The integrals omit
    // the common 2*pi factor in RZ, which cancels in the normalized mismatch.
    // For a static solve, boundary_flux_integral is the net outward electric-
    // displacement flux and rhs_integral is the enclosed solved charge.
    double rhs_integral = 0.0;
    double rhs_l1_integral = 0.0;
    double boundary_flux_integral = 0.0;
    double normalized_boundary_flux_mismatch = 0.0;
    int iterations = 0;
    bool static_solve = true;
};

// poisson_solver_reuse_2026_07: Solve() is now an instance method so the MLMG
// hierarchy (linop MG levels, masks, communication metadata, scratch
// MultiFabs) is built once and reused across steps.  Coefficients still
// change every step; setBCoeffs marks the cached linop dirty and MLMG calls
// linop.update(), which performs the same applyMetricTermsCoeffs /
// applyRobinBCTermsCoeffs / averageDownCoeffs / update_singular_flags work as
// a fresh prepareForSolve(), so results are bitwise-identical to rebuilding
// the solver from scratch.  The cache auto-invalidates when the level layout
// (geometry, BoxArray, DistributionMapping) changes.
class ConductivityPoissonSolver {
public:
    // mpi_finalize_teardown_fix_2026_07: instances register themselves so an
    // amrex::ExecOnFinalize hook can drop the cached MLMG/MLABecLaplacian
    // (which owns a duplicated MPI communicator) BEFORE MPI_Finalize.  The
    // production solver lives inside the RreaWarpXCoupling function-local
    // static, which is destroyed only after main() returns -- without this
    // hook the linop destructor calls MPI_Comm_free after MPI_FINALIZE and
    // the run aborts with exit 14 at teardown.
    ConductivityPoissonSolver();
    ~ConductivityPoissonSolver();
    ConductivityPoissonSolver(ConductivityPoissonSolver const&) = delete;
    ConductivityPoissonSolver& operator=(ConductivityPoissonSolver const&) = delete;
    ConductivityPoissonSolver(ConductivityPoissonSolver&&) = delete;
    ConductivityPoissonSolver& operator=(ConductivityPoissonSolver&&) = delete;

    // Drops the cached MLMG hierarchy and scratch fabs.  Safe to call at any
    // time; the next Solve() rebuilds the cache (bitwise-identical results).
    void ResetCache() noexcept;

    void Solve(
        ConductivityPoissonState const& state,
        ConductivityPoissonConfig const& config);

    // Vacuum/static Poisson solve.  Conductivity and div(J) are present in
    // the common state for layout stability but have no effect at dt=0.
    void SolveStatic(
        ConductivityPoissonState const& state,
        ConductivityPoissonConfig const& config);

    ConductivityPoissonSolveDiagnostics const& LastSolveDiagnostics() const noexcept
    {
        return m_last_solve_diagnostics;
    }

    static void ComputeBeta(
        amrex::MultiFab& beta,
        amrex::MultiFab const& sigma,
        double dt_s);

    static void BuildRhs(
        amrex::MultiFab& rhs,
        amrex::MultiFab const& rho_c_per_m3,
        amrex::MultiFab const* div_j_pic_c_per_m3_s,
        amrex::MultiFab const* rho_external_c_per_m3,
        double dt_s);

    static void ComputeElectricFieldFromPhi(
        amrex::MultiFab& ex,
        amrex::MultiFab& ez,
        amrex::MultiFab const& phi,
        amrex::Geometry const& geom);

private:
    bool CacheMatches(ConductivityPoissonState const& state) const;
    void BuildCache(ConductivityPoissonState const& state);

    amrex::Vector<amrex::Geometry> m_cached_geoms;
    amrex::Vector<amrex::BoxArray> m_cached_box_arrays;
    amrex::Vector<amrex::DistributionMapping> m_cached_dmaps;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_beta_cell;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_rhs;
    amrex::Vector<amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM>>
        m_beta_face;
    // Reused exact operator face fluxes for the Gauss-law compatibility
    // diagnostic; keeping these in the layout cache avoids per-step Fab
    // allocation in production solves.
    amrex::Vector<amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM>>
        m_flux_face;
    std::unique_ptr<amrex::MLABecLaplacian> m_linop;
    std::unique_ptr<amrex::MLMG> m_mlmg;
    ConductivityPoissonSolveDiagnostics m_last_solve_diagnostics;
};

}  // namespace rrea

#endif
