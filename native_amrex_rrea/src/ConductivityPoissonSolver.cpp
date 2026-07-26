#include "rrea/ConductivityPoissonSolver.H"

#include "rrea/RreaConstants.H"

#include <AMReX.H>
#include <AMReX_Array4.H>
#include <AMReX_BLProfiler.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_MFIter.H>
#include <AMReX_Math.H>
#include <AMReX_MLABecLaplacian.H>
#include <AMReX_MLLinOp.H>
#include <AMReX_MLMG.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <string>
#include <vector>

namespace rrea {

namespace {

// mpi_finalize_teardown_fix_2026_07: registry of live solver instances whose
// caches must be dropped during amrex::Finalize (before MPI_Finalize), because
// the cached MLABecLaplacian owns a duplicated MPI communicator that must not
// be freed from a post-main static destructor.
std::mutex& live_solver_mutex()
{
    static std::mutex m;
    return m;
}

std::vector<ConductivityPoissonSolver*>& live_solvers()
{
    static std::vector<ConductivityPoissonSolver*> v;
    return v;
}

// Guarded by live_solver_mutex().  Reset by the hook itself because AMReX
// clears the finalize-function stack at every Finalize, so a later
// Initialize/Finalize cycle must re-register.
bool s_finalize_hook_installed = false;

void install_finalize_hook_locked()
{
    if (s_finalize_hook_installed) {
        return;
    }
    s_finalize_hook_installed = true;
    amrex::ExecOnFinalize([]() {
        std::lock_guard<std::mutex> lock(live_solver_mutex());
        for (auto* solver : live_solvers()) {
            solver->ResetCache();
        }
        s_finalize_hook_installed = false;
    });
}

}  // namespace

ConductivityPoissonSolver::ConductivityPoissonSolver()
{
    std::lock_guard<std::mutex> lock(live_solver_mutex());
    live_solvers().push_back(this);
}

ConductivityPoissonSolver::~ConductivityPoissonSolver()
{
    std::lock_guard<std::mutex> lock(live_solver_mutex());
    auto& v = live_solvers();
    v.erase(std::remove(v.begin(), v.end(), this), v.end());
}

void ConductivityPoissonSolver::ResetCache() noexcept
{
    m_mlmg.reset();
    m_linop.reset();
    m_beta_cell.clear();
    m_rhs.clear();
    m_beta_face.clear();
    m_flux_face.clear();
    m_cached_geoms.clear();
    m_cached_box_arrays.clear();
    m_cached_dmaps.clear();
}

namespace {

void validate_optional_level_vector(
    char const* name,
    std::size_t expected_size,
    amrex::Vector<amrex::MultiFab const*> const& values)
{
    if (!values.empty() && values.size() != expected_size) {
        throw std::runtime_error(std::string("ConductivityPoissonState optional vector has wrong size: ") + name);
    }
}

void validate_required_level_vector(
    char const* name,
    std::size_t expected_size,
    amrex::Vector<amrex::MultiFab const*> const& values)
{
    if (values.size() != expected_size) {
        throw std::runtime_error(std::string("ConductivityPoissonState vector has wrong size: ") + name);
    }
    for (auto const* value : values) {
        if (value == nullptr) {
            throw std::runtime_error(std::string("ConductivityPoissonState vector contains null pointer: ") + name);
        }
    }
}

template <typename Pointer>
void validate_optional_face_level_vector(
    char const* name,
    std::size_t expected_size,
    amrex::Vector<amrex::Array<Pointer, AMREX_SPACEDIM>> const& values,
    amrex::Vector<amrex::BoxArray> const& cell_box_arrays,
    amrex::Vector<amrex::DistributionMapping> const& distribution_maps)
{
    if (!values.empty() && values.size() != expected_size) {
        throw std::runtime_error(
            std::string("ConductivityPoissonState optional face vector has wrong size: ")
            + name);
    }
    for (std::size_t lev = 0; lev < values.size(); ++lev) {
        auto const& level = values[lev];
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            if (level[dir] == nullptr) {
                throw std::runtime_error(
                    std::string("ConductivityPoissonState face vector contains null pointer: ")
                    + name);
            }
            amrex::BoxArray expected_boxes = cell_box_arrays[lev];
            expected_boxes.surroundingNodes(dir);
            if (level[dir]->nComp() != 1
                || level[dir]->boxArray() != expected_boxes
                || level[dir]->DistributionMap() != distribution_maps[lev]) {
                throw std::runtime_error(
                    std::string(
                        "ConductivityPoissonState face vector layout does not "
                        "match the declared level/direction: ")
                    + name);
            }
        }
    }
}

void validate_required_level_vector(
    char const* name,
    std::size_t expected_size,
    amrex::Vector<amrex::MultiFab*> const& values)
{
    if (values.size() != expected_size) {
        throw std::runtime_error(std::string("ConductivityPoissonState vector has wrong size: ") + name);
    }
    for (auto* value : values) {
        if (value == nullptr) {
            throw std::runtime_error(std::string("ConductivityPoissonState vector contains null pointer: ") + name);
        }
    }
}

amrex::MultiFab const* optional_level_ptr(
    amrex::Vector<amrex::MultiFab const*> const& values,
    int lev) noexcept
{
    return values.empty() ? nullptr : values[lev];
}

#if (AMREX_SPACEDIM >= 2)
// cylindrical_metric_fix: the coupled-mode geometry from WarpX is Cartesian
// (coord_sys=0), so MLABecLaplacian would otherwise solve a 2-D slab problem
// while every charge density in this project is a genuine cylindrical
// density.  Multiplying the face coefficients by the face radius and the RHS
// by the cell-center radius turns
//     -(1/r) d/dr(r beta dphi/dr) - d/dz(beta dphi/dz) = rhs
// into the slab form the operator solves.  The axis face (r=0) coefficient
// becomes exactly zero, which is the natural cylindrical Neumann condition
// and is consistent with the explicit Neumann BC on the low-r side.
// LPInfo::setMetricTerm(false) in Solve() keeps this the single metric
// implementation in both the WarpX-coupled (Cartesian geom) and standalone
// (CoordSys::RZ geom) paths.
void apply_cylindrical_weighting(
    amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM>& face_beta,
    amrex::MultiFab& rhs,
    amrex::Geometry const& geom)
{
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    int const radial_lo = geom.Domain().smallEnd(0);
    for (amrex::MFIter mfi(*face_beta[0], amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const b = face_beta[0]->array(mfi);
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                double const r_face = plo[0]
                    + static_cast<double>(i - radial_lo) * dx[0];
                b(i, j, k) *= amrex::max(r_face, 0.0);
            });
    }
    for (amrex::MFIter mfi(*face_beta[1], amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const b = face_beta[1]->array(mfi);
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                double const r_center = plo[0]
                    + (static_cast<double>(i - radial_lo) + 0.5) * dx[0];
                b(i, j, k) *= r_center;
            });
    }
    for (amrex::MFIter mfi(rhs, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const value = rhs.array(mfi);
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                double const r_center = plo[0]
                    + (static_cast<double>(i - radial_lo) + 0.5) * dx[0];
                value(i, j, k) *= r_center;
            });
    }
}
#endif

amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM>
make_face_beta_fabs(
    amrex::BoxArray const& cell_ba,
    amrex::DistributionMapping const& dm)
{
    amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM> face_beta;
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        amrex::BoxArray fba = cell_ba;
        fba.surroundingNodes(dir);
        face_beta[dir] = std::make_unique<amrex::MultiFab>(fba, dm, 1, 0);
    }
    return face_beta;
}

void build_physical_face_beta(
    amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM>& beta_face,
    amrex::Array<amrex::MultiFab const*, AMREX_SPACEDIM> const& sigma_face,
    double dt_s)
{
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        auto& beta = *beta_face[dir];
        auto const& sigma = *sigma_face[dir];
        if (sigma.contains_nan(0, 1, 0)
            || sigma.contains_inf(0, 1, 0)
            || static_cast<double>(sigma.min(0, 0, false)) < 0.0) {
            throw std::runtime_error(
                "physical face conductivity must be finite and non-negative");
        }
        for (amrex::MFIter mfi(beta, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto const bx = mfi.tilebox();
            auto const b = beta.array(mfi);
            auto const s = sigma.const_array(mfi);
            amrex::ParallelFor(
                bx,
                [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                    // The caller supplies a validated physical coefficient.
                    // Form the backward-Euler beta exactly: silently clamping
                    // invalid sigma would hide a broken current discretization.
                    b(i, j, k) = eps0 + dt_s * s(i, j, k);
                });
        }
    }
}

void recover_physical_face_field(
    amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM> const& flux_face,
    amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM> const& weighted_beta_face,
    amrex::Array<amrex::MultiFab*, AMREX_SPACEDIM> const& efield_face,
    amrex::Geometry const& geom)
{
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        auto const& flux = *flux_face[dir];
        auto const& beta = *weighted_beta_face[dir];
        auto& efield = *efield_face[dir];
        for (amrex::MFIter mfi(efield, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto const bx = mfi.tilebox();
            auto const f = flux.const_array(mfi);
            auto const b = beta.const_array(mfi);
            auto const e = efield.array(mfi);
            amrex::ParallelFor(
                bx,
                [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                    // The manually RZ-weighted radial coefficient vanishes at
                    // the axis.  Symmetry fixes Er there; every other face can
                    // be recovered from the exact coefficient used by MLMG.
                    e(i, j, k) = amrex::Math::abs(b(i, j, k)) > 0.0
                        ? f(i, j, k) / b(i, j, k)
                        : 0.0;
                });
        }
        // Face-centered MultiFabs overlap on grid boundaries.  Make one owner
        // authoritative, including the periodic seam, before any cell update
        // reads a local duplicate.
        efield.OverrideSync(geom.periodicity());
    }
}

void average_physical_face_field_to_cells(
    amrex::MultiFab& er,
    amrex::MultiFab& ez,
    amrex::Array<amrex::MultiFab*, AMREX_SPACEDIM> const& efield_face)
{
    for (amrex::MFIter mfi(er, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const er_cell = er.array(mfi);
        auto const ez_cell = ez.array(mfi);
        auto const er_face = efield_face[0]->const_array(mfi);
#if (AMREX_SPACEDIM >= 2)
        auto const ez_face = efield_face[1]->const_array(mfi);
#endif
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                er_cell(i, j, k) = 0.5 * (
                    er_face(i, j, k) + er_face(i + 1, j, k));
#if (AMREX_SPACEDIM >= 2)
                ez_cell(i, j, k) = 0.5 * (
                    ez_face(i, j, k) + ez_face(i, j + 1, k));
#else
                ez_cell(i, j, k) = 0.0;
#endif
            });
    }
}

void compute_boundary_flux_diagnostics(
    amrex::Vector<amrex::Geometry> const& geoms,
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> const& rhs,
    amrex::Vector<amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM>>
        const& flux,
    ConductivityPoissonSolveDiagnostics& diagnostics)
{
    // MLABecLaplacian's face flux is -beta*grad(phi).  Summing its outward
    // physical-boundary values is therefore the finite-volume integral of
    // -div(beta*grad(phi)).  In 2-D RZ, apply_cylindrical_weighting has put
    // the same cell-center r factor into rhs and face-radius factor into beta,
    // so this is the exact discrete Gauss-law compatibility relation used by
    // the solve (with the common 2*pi factor intentionally omitted).
    double local_rhs_integral = 0.0;
    double local_rhs_l1_integral = 0.0;
    double local_boundary_flux_integral = 0.0;

    for (int lev = 0; lev < static_cast<int>(geoms.size()); ++lev) {
        auto const dx = geoms[lev].CellSizeArray();
        double cell_measure = 1.0;
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            cell_measure *= static_cast<double>(dx[dir]);
        }
        local_rhs_integral +=
            static_cast<double>(rhs[lev]->sum(0, true)) * cell_measure;
        local_rhs_l1_integral +=
            static_cast<double>(rhs[lev]->norm1(0, 0, true)) * cell_measure;

        auto const& domain = geoms[lev].Domain();
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            // A periodic pair is an internal seam, not a physical boundary.
            // Its two face fluxes cancel cell-by-cell in the finite-volume
            // divergence and therefore must not be counted as outward flux.
            if (geoms[lev].isPeriodic(dir)) {
                continue;
            }
            double face_measure = 1.0;
            for (int transverse = 0; transverse < AMREX_SPACEDIM; ++transverse) {
                if (transverse != dir) {
                    face_measure *= static_cast<double>(dx[transverse]);
                }
            }

            amrex::Box face_domain = amrex::surroundingNodes(domain, dir);
            amrex::Box low_face = face_domain;
            low_face.setBig(dir, face_domain.smallEnd(dir));
            amrex::Box high_face = face_domain;
            high_face.setSmall(dir, face_domain.bigEnd(dir));
            double const low_flux =
                static_cast<double>(flux[lev][dir]->sum(low_face, 0, true));
            double const high_flux =
                static_cast<double>(flux[lev][dir]->sum(high_face, 0, true));
            local_boundary_flux_integral +=
                (high_flux - low_flux) * face_measure;
        }
    }

    double global_integrals[3] = {
        local_rhs_integral,
        local_rhs_l1_integral,
        local_boundary_flux_integral};
    amrex::ParallelDescriptor::ReduceRealSum(global_integrals, 3);
    diagnostics.rhs_integral = global_integrals[0];
    diagnostics.rhs_l1_integral = global_integrals[1];
    diagnostics.boundary_flux_integral = global_integrals[2];
    double const scale = std::max(
        std::max(
            diagnostics.rhs_l1_integral,
            std::abs(diagnostics.boundary_flux_integral)),
        std::numeric_limits<double>::min());
    diagnostics.normalized_boundary_flux_mismatch =
        std::abs(diagnostics.boundary_flux_integral - diagnostics.rhs_integral)
        / scale;
}

bool geometry_matches(amrex::Geometry const& a, amrex::Geometry const& b) noexcept
{
    if (a.Domain() != b.Domain()) {
        return false;
    }
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        if (a.ProbLo(dir) != b.ProbLo(dir) || a.ProbHi(dir) != b.ProbHi(dir)
            || a.isPeriodic(dir) != b.isPeriodic(dir)) {
            return false;
        }
    }
    return true;
}

amrex::BottomSolver bottom_solver_from(std::string const& name)
{
    if (name == "smoother") { return amrex::BottomSolver::smoother; }
    if (name == "bicgstab") { return amrex::BottomSolver::bicgstab; }
    if (name == "cg") { return amrex::BottomSolver::cg; }
    if (name == "bicgcg") { return amrex::BottomSolver::bicgcg; }
    if (name == "cgbicg") { return amrex::BottomSolver::cgbicg; }
    throw std::runtime_error(
        std::string("ConductivityPoissonConfig has unknown bottom_solver: ") + name);
}

}  // namespace

void ConductivityPoissonSolver::ComputeBeta(
    amrex::MultiFab& beta,
    amrex::MultiFab const& sigma,
    double dt_s)
{
    if (dt_s == 0.0) {
        // A static correction is independent of conductivity.  Avoid even a
        // zero-times-sigma read so stale/diagnostic NaNs cannot contaminate
        // the vacuum Poisson operator.
        beta.setVal(eps0);
        return;
    }
    // poisson_setup_sweep_reduction_2026_07: the kernel below overwrites every
    // valid cell.  Only the one-cell ghost ring needs initialization before
    // FillBoundary, so avoid a redundant full valid-region setVal sweep.
    beta.setBndry(eps0);
    for (amrex::MFIter mfi(beta, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const b = beta.array(mfi);
        auto const s = sigma.const_array(mfi);
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                // sigma is clamped nonnegative, so eps0 is already the floor;
                // an outer max against it could never bind.
                b(i, j, k) = eps0 + dt_s * amrex::max(s(i, j, k), 0.0);
            });
    }
}

void ConductivityPoissonSolver::BuildRhs(
    amrex::MultiFab& rhs,
    amrex::MultiFab const& rho_c_per_m3,
    amrex::MultiFab const* div_j_pic_c_per_m3_s,
    amrex::MultiFab const* rho_external_c_per_m3,
    double dt_s)
{
    for (amrex::MFIter mfi(rhs, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const r = rhs.array(mfi);
        auto const rho = rho_c_per_m3.const_array(mfi);
        // Static solves are independent of current divergence.  Do not read
        // the field at dt=0 (0*NaN would otherwise poison the RHS).
        bool const has_div_j = div_j_pic_c_per_m3_s != nullptr && dt_s > 0.0;
        bool const has_external = rho_external_c_per_m3 != nullptr;
        auto const divj = has_div_j ? div_j_pic_c_per_m3_s->const_array(mfi) : rho_c_per_m3.const_array(mfi);
        auto const rho_external = has_external ? rho_external_c_per_m3->const_array(mfi) : rho_c_per_m3.const_array(mfi);
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                // MLABecLaplacian with setScalars(0, 1) solves
                //     -div(beta grad(phi)) = rhs.
                // rho is the new-time total charge (PIC + fluid) assembled in
                // RreaAmrexAdvance::AdvanceOneStep.  The div(J_pic) term is
                // kept for backward compatibility but is now always null: the
                // coupling no longer passes div_j to the solver because the
                // particle push already updated rho to the new time, so
                // subtracting dt*div(J_pic) would double-count the PIC charge
                // change by (rho_pic_now - rho_pic_old) each step.
                //     rhs = rho_new_total + rho_external.
                double value = rho(i, j, k);
                if (has_div_j) {
                    value -= dt_s * divj(i, j, k);
                }
                if (has_external) {
                    value += rho_external(i, j, k);
                }
                r(i, j, k) = value;
            });
    }
}

void ConductivityPoissonSolver::ComputeElectricFieldFromPhi(
    amrex::MultiFab& ex,
    amrex::MultiFab& ez,
    amrex::MultiFab const& phi,
    amrex::Geometry const& geom)
{
    auto const dx = geom.CellSizeArray();
    amrex::Box const domain = geom.Domain();

    for (amrex::MFIter mfi(phi, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const p = phi.const_array(mfi);
        auto const er = ex.array(mfi);
        auto const ezz = ez.array(mfi);
        int const ilo = domain.smallEnd(0);
        int const ihi = domain.bigEnd(0);
#if (AMREX_SPACEDIM >= 2)
        int const jlo = domain.smallEnd(1);
        int const jhi = domain.bigEnd(1);
        bool const periodic_z = geom.isPeriodic(1);
#endif
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                if (i == ilo) {
                    // axis_er_stencil_fix (EM/fluid review 2026-07): the first
                    // cell center sits at r = dr/2 where Er is not exactly 0.
                    // Axis symmetry makes phi even in r, so the mirrored ghost
                    // phi(-dr/2) = phi(dr/2) turns the central difference into
                    // (p(i+1) - p(i)) / (2 dr) -- exact for the quadratic
                    // near-axis potential (Er linear in r).
                    er(i, j, k) = (i < ihi)
                        ? -(p(i + 1, j, k) - p(i, j, k)) / (2.0 * dx[0])
                        : 0.0;
                } else {
                    int const im = amrex::max(i - 1, ilo);
                    int const ip = amrex::min(i + 1, ihi);
                    double const dr = (ip == im) ? dx[0] : (static_cast<double>(ip - im) * dx[0]);
                    er(i, j, k) = -(p(ip, j, k) - p(im, j, k)) / dr;
                }

#if (AMREX_SPACEDIM >= 2)
                // For a periodic z pair, FillBoundary has populated jlo-1
                // and jhi+1 from the opposite side.  Use those ghosts in the
                // same centered stencil as every interior cell.  Clamping a
                // periodic endpoint made the two seam cells use one-sided
                // derivatives and broke both field work and carrier drift.
                int const jm = periodic_z ? j - 1 : amrex::max(j - 1, jlo);
                int const jp = periodic_z ? j + 1 : amrex::min(j + 1, jhi);
                double const dz = periodic_z
                    ? 2.0 * dx[1]
                    : ((jp == jm) ? dx[1]
                                  : static_cast<double>(jp - jm) * dx[1]);
                ezz(i, j, k) = -(p(i, jp, k) - p(i, jm, k)) / dz;
#else
                ezz(i, j, k) = 0.0;
#endif
            });
    }
}

bool ConductivityPoissonSolver::CacheMatches(
    ConductivityPoissonState const& state) const
{
    if (!m_linop || !m_mlmg) {
        return false;
    }
    if (m_cached_geoms.size() != state.geoms.size()) {
        return false;
    }
    for (int lev = 0; lev < static_cast<int>(state.geoms.size()); ++lev) {
        if (!geometry_matches(m_cached_geoms[lev], state.geoms[lev])
            || m_cached_box_arrays[lev] != state.box_arrays[lev]
            || m_cached_dmaps[lev] != state.distribution_maps[lev]) {
            return false;
        }
    }
    return true;
}

void ConductivityPoissonSolver::BuildCache(ConductivityPoissonState const& state)
{
    m_cached_geoms = state.geoms;
    m_cached_box_arrays = state.box_arrays;
    m_cached_dmaps = state.distribution_maps;

    auto const n_levels = state.geoms.size();
    m_beta_cell.clear();
    m_rhs.clear();
    m_beta_face.clear();
    m_beta_cell.resize(n_levels);
    m_rhs.resize(n_levels);
    m_beta_face.resize(n_levels);
    m_flux_face.resize(n_levels);
    for (int lev = 0; lev < static_cast<int>(n_levels); ++lev) {
        m_beta_cell[lev] = std::make_unique<amrex::MultiFab>(
            state.box_arrays[lev],
            state.distribution_maps[lev],
            1,
            1);
        m_rhs[lev] = std::make_unique<amrex::MultiFab>(
            state.box_arrays[lev],
            state.distribution_maps[lev],
            1,
            0);
        m_beta_face[lev] = make_face_beta_fabs(
            state.box_arrays[lev], state.distribution_maps[lev]);
        m_flux_face[lev] = make_face_beta_fabs(
            state.box_arrays[lev], state.distribution_maps[lev]);
    }

    amrex::LPInfo info;
    // cylindrical_metric_fix: metrics are applied manually in Solve; disable
    // the AMReX automatic metric term so the standalone driver's CoordSys::RZ
    // geometry does not apply them a second time.
    info.setMetricTerm(false);
    bool has_periodic_direction = false;
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        has_periodic_direction =
            has_periodic_direction || state.geoms.front().isPeriodic(dir);
    }
    if (has_periodic_direction) {
        // The manually r-weighted operator has a zero coefficient on the
        // physical axis face.  AMReX 26.06's rediscretized coarse operator
        // is unstable for that axis coefficient combined with a periodic
        // transverse direction.  Keep the exact fine operator and use the
        // MLMG bottom solver on it for the certified periodic case.
        info.setMaxCoarseningLevel(0);
    }
    m_mlmg.reset();
    m_linop = std::make_unique<amrex::MLABecLaplacian>(
        state.geoms,
        state.box_arrays,
        state.distribution_maps,
        info);
    m_linop->setMaxOrder(2);
    m_linop->setScalars(0.0, 1.0);

    amrex::Array<amrex::LinOpBCType, AMREX_SPACEDIM> lobc;
    amrex::Array<amrex::LinOpBCType, AMREX_SPACEDIM> hibc;
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        if (state.geoms.front().isPeriodic(dir)) {
            lobc[dir] = amrex::LinOpBCType::Periodic;
            hibc[dir] = amrex::LinOpBCType::Periodic;
        } else {
            lobc[dir] = amrex::LinOpBCType::Dirichlet;
            hibc[dir] = amrex::LinOpBCType::Dirichlet;
        }
    }
    // RREA RZ always includes the physical r=0 axis (validated in Solve).
    // The low-r face is therefore the cylindrical symmetry face, never a
    // configurable annular-wall boundary.
    lobc[0] = amrex::LinOpBCType::Neumann;
    m_linop->setDomainBC(lobc, hibc);

    m_mlmg = std::make_unique<amrex::MLMG>(*m_linop);

    // mpi_finalize_teardown_fix_2026_07: make sure the cache above is dropped
    // during amrex::Finalize (see registry at the top of this file).
    {
        std::lock_guard<std::mutex> lock(live_solver_mutex());
        install_finalize_hook_locked();
    }
}

void ConductivityPoissonSolver::Solve(
    ConductivityPoissonState const& state,
    ConductivityPoissonConfig const& config)
{
    BL_PROFILE("ConductivityPoissonSolver::Solve");
    if (state.geoms.empty()) {
        throw std::runtime_error("ConductivityPoissonSolver requires at least one AMReX level");
    }
    if (!std::isfinite(config.dt_s) || config.dt_s < 0.0) {
        throw std::runtime_error("ConductivityPoissonSolver requires finite, non-negative dt_s");
    }
    if (!std::isfinite(config.relative_tolerance)
        || !std::isfinite(config.absolute_tolerance)
        || config.relative_tolerance < 0.0
        || config.absolute_tolerance < 0.0) {
        throw std::runtime_error(
            "ConductivityPoissonSolver requires finite, non-negative solve tolerances");
    }
    if (state.box_arrays.size() != state.geoms.size()
        || state.distribution_maps.size() != state.geoms.size()) {
        throw std::runtime_error("ConductivityPoissonState geometry, BoxArray, and DistributionMapping vectors must match");
    }
    for (int lev = 0; lev < static_cast<int>(state.geoms.size()); ++lev) {
        auto const& geom = state.geoms[lev];
        double const axis_tolerance = 64.0
            * static_cast<double>(std::numeric_limits<amrex::Real>::epsilon())
            * std::max(1.0, std::abs(static_cast<double>(geom.ProbHi(0))));
        if (std::abs(static_cast<double>(geom.ProbLo(0))) > axis_tolerance) {
            throw std::runtime_error(
                "ConductivityPoissonSolver requires an RZ domain whose low-r "
                "boundary is the physical r=0 axis; annular/nonzero ProbLo(r) "
                "domains are uncertified");
        }
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            if (geom.isPeriodic(dir) != state.geoms.front().isPeriodic(dir)) {
                throw std::runtime_error(
                    "ConductivityPoissonSolver requires identical periodicity on all AMReX levels");
            }
        }
    }
    validate_required_level_vector("rho_c_per_m3", state.geoms.size(), state.rho_c_per_m3);
    bool const has_face_sigma = !state.sigma_face_s_per_m.empty();
    if (!has_face_sigma) {
        validate_required_level_vector(
            "sigma_s_per_m", state.geoms.size(), state.sigma_s_per_m);
    } else {
        validate_optional_face_level_vector(
            "sigma_face_s_per_m",
            state.geoms.size(),
            state.sigma_face_s_per_m,
            state.box_arrays,
            state.distribution_maps);
    }
    validate_required_level_vector("phi", state.geoms.size(), state.phi);
    validate_required_level_vector("efield_x", state.geoms.size(), state.efield_x);
    validate_required_level_vector("efield_z", state.geoms.size(), state.efield_z);
    validate_optional_level_vector("div_j_pic_c_per_m3_s", state.geoms.size(), state.div_j_pic_c_per_m3_s);
    validate_optional_level_vector("rho_external_c_per_m3", state.geoms.size(), state.rho_external_c_per_m3);
    validate_optional_level_vector("phi_boundary", state.geoms.size(), state.phi_boundary);
    validate_optional_face_level_vector(
        "efield_face",
        state.geoms.size(),
        state.efield_face,
        state.box_arrays,
        state.distribution_maps);
    for (int lev = 0; lev < static_cast<int>(state.geoms.size()); ++lev) {
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            if (state.geoms[lev].isPeriodic(dir)
                && state.phi[lev]->nGrowVect()[dir] < 1) {
                throw std::runtime_error(
                    "ConductivityPoissonSolver periodic E-from-phi requires at least one phi ghost cell");
            }
        }
    }

    BL_PROFILE_VAR("ConductivityPoissonSolver::Setup", blp_setup);
    // poisson_solver_reuse_2026_07: the MG hierarchy and scratch MultiFabs
    // are built once per level layout and reused; only the coefficients and
    // RHS are recomputed every step.
    if (!CacheMatches(state)) {
        BuildCache(state);
    }

    amrex::Vector<amrex::MultiFab*> phi_ptrs(state.geoms.size());
    amrex::Vector<amrex::MultiFab const*> rhs_ptrs(state.geoms.size());

    for (int lev = 0; lev < static_cast<int>(state.geoms.size()); ++lev) {
        if (has_face_sigma && config.dt_s > 0.0) {
            build_physical_face_beta(
                m_beta_face[lev], state.sigma_face_s_per_m[lev], config.dt_s);
        } else {
            // Static solves deliberately ignore conductivity.  The legacy
            // cell-centered path remains available to standalone callers,
            // while RreaAmrexAdvance always supplies physical face sigma.
            if (state.sigma_s_per_m.empty()) {
                m_beta_cell[lev]->setVal(eps0);
            } else {
                ComputeBeta(
                    *m_beta_cell[lev], *state.sigma_s_per_m[lev], config.dt_s);
            }
            m_beta_cell[lev]->FillBoundary(state.geoms[lev].periodicity());
            amrex::average_cellcenter_to_face(
                amrex::GetArrOfPtrs(m_beta_face[lev]),
                *m_beta_cell[lev],
                state.geoms[lev],
                1);
        }
        BuildRhs(
            *m_rhs[lev],
            *state.rho_c_per_m3[lev],
            optional_level_ptr(state.div_j_pic_c_per_m3_s, lev),
            optional_level_ptr(state.rho_external_c_per_m3, lev),
            config.dt_s);
#if (AMREX_SPACEDIM >= 2)
        apply_cylindrical_weighting(m_beta_face[lev], *m_rhs[lev], state.geoms[lev]);
#endif
        phi_ptrs[lev] = state.phi[lev];
        rhs_ptrs[lev] = m_rhs[lev].get();
        m_linop->setBCoeffs(lev, amrex::GetArrOfConstPtrs(m_beta_face[lev]));
        m_linop->setLevelBC(lev, optional_level_ptr(state.phi_boundary, lev));
    }
    BL_PROFILE_VAR_STOP(blp_setup);

    m_mlmg->setVerbose(config.verbose);
    m_mlmg->setMaxIter(config.max_mg_iterations);
    m_mlmg->setBottomVerbose(config.bottom_verbose);
    if (config.bottom_solver != "default") {
        m_mlmg->setBottomSolver(bottom_solver_from(config.bottom_solver));
    }
    if (config.max_bottom_iterations >= 0) {
        m_mlmg->setBottomMaxIter(config.max_bottom_iterations);
    }
    if (config.bottom_relative_tolerance >= 0.0) {
        m_mlmg->setBottomTolerance(config.bottom_relative_tolerance);
    }
    // static_corrector_noise_floor_2026_07: the absolute tolerance floor for
    // noise-level RHS states lives in ConductivityPoissonConfig
    // (static_absolute_tolerance default 0.0, fixture-scoped overrides via
    // rrea.poisson_static_absolute_tolerance); see the header rationale.
    m_mlmg->solve(
        phi_ptrs,
        rhs_ptrs,
        config.relative_tolerance,
        config.absolute_tolerance);

    m_mlmg->getFluxes(
        amrex::GetVecOfArrOfPtrs(m_flux_face),
        phi_ptrs);

    m_last_solve_diagnostics.dt_s = config.dt_s;
    m_last_solve_diagnostics.rhs_norm_inf = m_mlmg->getInitRHS();
    m_last_solve_diagnostics.initial_residual_norm_inf =
        m_mlmg->getInitResidual();
    m_last_solve_diagnostics.final_residual_norm_inf =
        m_mlmg->getFinalResidual();
    double const residual_scale = std::max(
        std::max(
            m_last_solve_diagnostics.rhs_norm_inf,
            m_last_solve_diagnostics.initial_residual_norm_inf),
        std::numeric_limits<double>::min());
    m_last_solve_diagnostics.normalized_final_residual =
        m_last_solve_diagnostics.final_residual_norm_inf / residual_scale;
    compute_boundary_flux_diagnostics(
        state.geoms,
        m_rhs,
        m_flux_face,
        m_last_solve_diagnostics);
    m_last_solve_diagnostics.iterations = m_mlmg->getNumIters();
    m_last_solve_diagnostics.static_solve = config.dt_s == 0.0;

    for (int lev = 0; lev < static_cast<int>(state.geoms.size()); ++lev) {
        state.phi[lev]->FillBoundary(state.geoms[lev].periodicity());
        BL_PROFILE_VAR("ConductivityPoissonSolver::EFromPhi", blp_e_from_phi);
        if (!state.efield_face.empty()) {
            recover_physical_face_field(
                m_flux_face[lev],
                m_beta_face[lev],
                state.efield_face[lev],
                state.geoms[lev]);
            average_physical_face_field_to_cells(
                *state.efield_x[lev],
                *state.efield_z[lev],
                state.efield_face[lev]);
        } else {
            ComputeElectricFieldFromPhi(
                *state.efield_x[lev],
                *state.efield_z[lev],
                *state.phi[lev],
                state.geoms[lev]);
        }
        BL_PROFILE_VAR_STOP(blp_e_from_phi);
    }
}

void ConductivityPoissonSolver::SolveStatic(
    ConductivityPoissonState const& state,
    ConductivityPoissonConfig const& config)
{
    ConductivityPoissonConfig static_config = config;
    static_config.dt_s = 0.0;
    static_config.relative_tolerance = config.static_relative_tolerance;
    static_config.absolute_tolerance = config.static_absolute_tolerance;
    Solve(state, static_config);
}

}  // namespace rrea
