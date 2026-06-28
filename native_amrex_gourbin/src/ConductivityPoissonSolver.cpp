#include "gourbin/ConductivityPoissonSolver.H"

#include "gourbin/GourbinConstants.H"

#include <AMReX_Array4.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_MFIter.H>
#include <AMReX_MLABecLaplacian.H>
#include <AMReX_MLLinOp.H>
#include <AMReX_MLMG.H>
#include <AMReX_MultiFabUtil.H>

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <string>

namespace gourbin {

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

}  // namespace

void ConductivityPoissonSolver::ComputeBeta(
    amrex::MultiFab& beta,
    amrex::MultiFab const& sigma,
    double dt_s)
{
    beta.setVal(minimum_beta);
    for (amrex::MFIter mfi(beta, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const b = beta.array(mfi);
        auto const s = sigma.const_array(mfi);
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                b(i, j, k) = amrex::max(minimum_beta, eps0 + dt_s * amrex::max(s(i, j, k), 0.0));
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
        bool const has_div_j = div_j_pic_c_per_m3_s != nullptr;
        bool const has_external = rho_external_c_per_m3 != nullptr;
        auto const divj = has_div_j ? div_j_pic_c_per_m3_s->const_array(mfi) : rho_c_per_m3.const_array(mfi);
        auto const rho_external = has_external ? rho_external_c_per_m3->const_array(mfi) : rho_c_per_m3.const_array(mfi);
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                // MLABecLaplacian with setScalars(0, 1) solves
                //     -div(beta grad(phi)) = rhs.
                // Therefore the implicit-conductivity Poisson equation uses
                //     rhs = rho_old - dt*div(J_pic) + rho_external.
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

amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM>
ConductivityPoissonSolver::MakeFaceBeta(
    amrex::MultiFab const& cell_beta,
    amrex::Geometry const& geom)
{
    amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM> face_beta;
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        amrex::BoxArray fba = cell_beta.boxArray();
        fba.surroundingNodes(dir);
        face_beta[dir] = std::make_unique<amrex::MultiFab>(
            fba,
            cell_beta.DistributionMap(),
            1,
            0);
    }
    amrex::average_cellcenter_to_face(amrex::GetArrOfPtrs(face_beta), cell_beta, geom, 1);
    return face_beta;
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
#endif
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                if (i == ilo) {
                    er(i, j, k) = 0.0;
                } else {
                    int const im = amrex::max(i - 1, ilo);
                    int const ip = amrex::min(i + 1, ihi);
                    double const dr = (ip == im) ? dx[0] : (static_cast<double>(ip - im) * dx[0]);
                    er(i, j, k) = -(p(ip, j, k) - p(im, j, k)) / dr;
                }

#if (AMREX_SPACEDIM >= 2)
                int const jm = amrex::max(j - 1, jlo);
                int const jp = amrex::min(j + 1, jhi);
                double const dz = (jp == jm) ? dx[1] : (static_cast<double>(jp - jm) * dx[1]);
                ezz(i, j, k) = -(p(i, jp, k) - p(i, jm, k)) / dz;
#else
                ezz(i, j, k) = 0.0;
#endif
            });
    }
}

void ConductivityPoissonSolver::Solve(
    ConductivityPoissonState const& state,
    ConductivityPoissonConfig const& config)
{
    if (state.geoms.empty()) {
        throw std::runtime_error("ConductivityPoissonSolver requires at least one AMReX level");
    }
    if (config.dt_s <= 0.0) {
        throw std::runtime_error("ConductivityPoissonSolver requires positive dt_s");
    }
    if (state.box_arrays.size() != state.geoms.size()
        || state.distribution_maps.size() != state.geoms.size()) {
        throw std::runtime_error("ConductivityPoissonState geometry, BoxArray, and DistributionMapping vectors must match");
    }
    validate_required_level_vector("rho_c_per_m3", state.geoms.size(), state.rho_c_per_m3);
    validate_required_level_vector("sigma_s_per_m", state.geoms.size(), state.sigma_s_per_m);
    validate_required_level_vector("phi", state.geoms.size(), state.phi);
    validate_required_level_vector("efield_x", state.geoms.size(), state.efield_x);
    validate_required_level_vector("efield_z", state.geoms.size(), state.efield_z);
    validate_optional_level_vector("div_j_pic_c_per_m3_s", state.geoms.size(), state.div_j_pic_c_per_m3_s);
    validate_optional_level_vector("rho_external_c_per_m3", state.geoms.size(), state.rho_external_c_per_m3);
    validate_optional_level_vector("phi_boundary", state.geoms.size(), state.phi_boundary);

    amrex::Vector<std::unique_ptr<amrex::MultiFab>> beta_cell(state.geoms.size());
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> rhs(state.geoms.size());
    amrex::Vector<amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM>>
        beta_face(state.geoms.size());
    amrex::Vector<amrex::MultiFab*> phi_ptrs(state.geoms.size());
    amrex::Vector<amrex::MultiFab const*> rhs_ptrs(state.geoms.size());
    amrex::Vector<amrex::Array<amrex::MultiFab const*, AMREX_SPACEDIM>>
        beta_face_ptrs(state.geoms.size());

    for (int lev = 0; lev < static_cast<int>(state.geoms.size()); ++lev) {
        beta_cell[lev] = std::make_unique<amrex::MultiFab>(
            state.box_arrays[lev],
            state.distribution_maps[lev],
            1,
            1);
        rhs[lev] = std::make_unique<amrex::MultiFab>(
            state.box_arrays[lev],
            state.distribution_maps[lev],
            1,
            0);
        ComputeBeta(*beta_cell[lev], *state.sigma_s_per_m[lev], config.dt_s);
        BuildRhs(
            *rhs[lev],
            *state.rho_c_per_m3[lev],
            optional_level_ptr(state.div_j_pic_c_per_m3_s, lev),
            optional_level_ptr(state.rho_external_c_per_m3, lev),
            config.dt_s);
        beta_cell[lev]->FillBoundary(state.geoms[lev].periodicity());
        beta_face[lev] = MakeFaceBeta(*beta_cell[lev], state.geoms[lev]);
        phi_ptrs[lev] = state.phi[lev];
        rhs_ptrs[lev] = rhs[lev].get();
        beta_face_ptrs[lev] = amrex::GetArrOfConstPtrs(beta_face[lev]);
    }

    amrex::LPInfo info;
    amrex::MLABecLaplacian linop(
        state.geoms,
        state.box_arrays,
        state.distribution_maps,
        info);
    linop.setMaxOrder(2);
    linop.setScalars(0.0, 1.0);

    amrex::Array<amrex::LinOpBCType, AMREX_SPACEDIM> lobc;
    amrex::Array<amrex::LinOpBCType, AMREX_SPACEDIM> hibc;
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        lobc[dir] = amrex::LinOpBCType::Dirichlet;
        hibc[dir] = amrex::LinOpBCType::Dirichlet;
    }
    lobc[0] = amrex::LinOpBCType::Neumann;  // cylindrical axis symmetry.
    linop.setDomainBC(lobc, hibc);

    for (int lev = 0; lev < static_cast<int>(state.geoms.size()); ++lev) {
        linop.setBCoeffs(lev, beta_face_ptrs[lev]);
        linop.setLevelBC(lev, optional_level_ptr(state.phi_boundary, lev));
    }

    amrex::MLMG mlmg(linop);
    mlmg.setVerbose(config.verbose);
    mlmg.setMaxIter(config.max_mg_iterations);
    mlmg.solve(phi_ptrs, rhs_ptrs, config.relative_tolerance, config.absolute_tolerance);

    for (int lev = 0; lev < static_cast<int>(state.geoms.size()); ++lev) {
        state.phi[lev]->FillBoundary(state.geoms[lev].periodicity());
        ComputeElectricFieldFromPhi(
            *state.efield_x[lev],
            *state.efield_z[lev],
            *state.phi[lev],
            state.geoms[lev]);
    }
}

}  // namespace gourbin
