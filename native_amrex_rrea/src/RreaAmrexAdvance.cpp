#include "rrea/RreaAmrexAdvance.H"

#include <cstddef>
#include <stdexcept>
#include <utility>

namespace rrea {

RreaAmrexAdvance::RreaAmrexAdvance(
    amrex::Vector<RreaAmrexLevelBinding> level_bindings,
    int fluid_n_grow)
    : m_levels(std::move(level_bindings))
{
    ValidateLevelBindings();
    m_fluids.reserve(m_levels.size());
    m_phi_boundary.reserve(m_levels.size());
    m_rho_external.reserve(m_levels.size());
    m_rho_total.reserve(m_levels.size());
    for (auto const& level : m_levels) {
        m_fluids.push_back(std::make_unique<LowEnergyFluidState>(
            level.box_array,
            level.distribution_map,
            fluid_n_grow));
        m_phi_boundary.push_back(std::make_unique<amrex::MultiFab>(
            level.box_array,
            level.distribution_map,
            1,
            1));
        m_rho_external.push_back(std::make_unique<amrex::MultiFab>(
            level.box_array,
            level.distribution_map,
            1,
            0));
        m_rho_total.push_back(std::make_unique<amrex::MultiFab>(
            level.box_array,
            level.distribution_map,
            1,
            0));
        m_phi_boundary.back()->setVal(0.0);
        m_rho_external.back()->setVal(0.0);
        m_rho_total.back()->setVal(0.0);
    }
}

int RreaAmrexAdvance::FinestLevel() const noexcept
{
    return static_cast<int>(m_levels.size()) - 1;
}

LowEnergyFluidState& RreaAmrexAdvance::Fluid(int lev)
{
    return *m_fluids.at(static_cast<std::size_t>(lev));
}

LowEnergyFluidState const& RreaAmrexAdvance::Fluid(int lev) const
{
    return *m_fluids.at(static_cast<std::size_t>(lev));
}

void RreaAmrexAdvance::InitializeAccelerationField(
    FieldInitializerConfig const& config)
{
    for (int lev = 0; lev < static_cast<int>(m_levels.size()); ++lev) {
        auto const& level = m_levels[lev];
        RreaFieldInitializer::InitializeZero(*level.efield_x);
        RreaFieldInitializer::InitializeEz(*level.efield_z, level.geom, config);
        RreaFieldInitializer::InitializePhi(*level.phi, level.geom, config);
        RreaFieldInitializer::InitializePhi(*m_phi_boundary[lev], level.geom, config);
        RreaFieldInitializer::ComputeBackgroundChargeDensity(
            *m_rho_external[lev],
            *m_phi_boundary[lev],
            level.geom);
    }
    m_background_field_initialized = true;
}

void RreaAmrexAdvance::AdvanceOneStep(
    double dt_s,
    RreaAmrexAdvanceConfig const& config)
{
    if (dt_s <= 0.0) {
        throw std::runtime_error("RreaAmrexAdvance requires positive dt");
    }
    if (!m_background_field_initialized) {
        InitializeAccelerationField(config.field_initializer);
    }

    amrex::Vector<amrex::Geometry> geoms;
    amrex::Vector<amrex::BoxArray> box_arrays;
    amrex::Vector<amrex::DistributionMapping> distribution_maps;
    amrex::Vector<amrex::MultiFab*> phi;
    amrex::Vector<amrex::MultiFab const*> rho;
    amrex::Vector<amrex::MultiFab const*> div_j;
    amrex::Vector<amrex::MultiFab const*> rho_external;
    amrex::Vector<amrex::MultiFab const*> sigma;
    amrex::Vector<amrex::MultiFab const*> phi_boundary;
    amrex::Vector<amrex::MultiFab*> efield_x;
    amrex::Vector<amrex::MultiFab*> efield_z;

    geoms.reserve(m_levels.size());
    box_arrays.reserve(m_levels.size());
    distribution_maps.reserve(m_levels.size());
    phi.reserve(m_levels.size());
    rho.reserve(m_levels.size());
    rho_external.reserve(m_levels.size());
    sigma.reserve(m_levels.size());
    phi_boundary.reserve(m_levels.size());
    efield_x.reserve(m_levels.size());
    efield_z.reserve(m_levels.size());

    // div_j_pic_c_per_m3_s is now always nullptr: the coupling stopped
    // passing div(J_pic) to the solver because rho already holds new-time
    // charge.  The has_div_j branch below is retained for backward
    // compatibility but is never taken.
    bool const has_div_j = m_levels.front().div_j_pic_c_per_m3_s != nullptr;
    if (has_div_j) {
        div_j.reserve(m_levels.size());
    }

    for (int lev = 0; lev < static_cast<int>(m_levels.size()); ++lev) {
        auto& fluid = *m_fluids[lev];
        auto const& level = m_levels[lev];
        // density_scaled_fluid_coefficients: the attachment update needs the
        // per-cell density ratio when attachment_model = density_scaled.
        fluid.UpdateFromIonizationSource(dt_s, config.fluid, level.density_ratio);

        fluid.ComputeConductivity(config.fluid, level.density_ratio);

        if (lev < static_cast<int>(config.cloud_sigma_enhancement.size())
            && config.cloud_sigma_enhancement[lev] != nullptr) {
            amrex::MultiFab::Add(
                fluid.Conductivity(),
                *config.cloud_sigma_enhancement[lev],
                0, 0, 1, 0);
        }

        if ((level.div_j_pic_c_per_m3_s != nullptr) != has_div_j) {
            throw std::runtime_error("RreaAmrexAdvance requires div(J) on either all levels or none");
        }

        geoms.push_back(level.geom);
        box_arrays.push_back(level.box_array);
        distribution_maps.push_back(level.distribution_map);
        phi.push_back(level.phi);
        amrex::MultiFab::Copy(*m_rho_total[lev], *level.rho_c_per_m3, 0, 0, 1, 0);
        amrex::MultiFab::Add(*m_rho_total[lev], fluid.FluidChargeDensity(), 0, 0, 1, 0);
        rho.push_back(m_rho_total[lev].get());
        if (has_div_j) {
            div_j.push_back(level.div_j_pic_c_per_m3_s);
        }
        rho_external.push_back(m_rho_external[lev].get());
        sigma.push_back(&fluid.Conductivity());
        phi_boundary.push_back(m_phi_boundary[lev].get());
        efield_x.push_back(level.efield_x);
        efield_z.push_back(level.efield_z);
    }

    auto poisson_config = config.poisson;
    poisson_config.dt_s = dt_s;
    ConductivityPoissonState state{
        geoms,
        box_arrays,
        distribution_maps,
        phi,
        rho,
        div_j,
        rho_external,
        sigma,
        phi_boundary,
        efield_x,
        efield_z,
    };
    ConductivityPoissonSolver::Solve(state, poisson_config);

    // conduction_charge_persistence_fix: the implicit solve above makes
    // E^{n+1} consistent with end-of-step charge via beta = eps0 + dt*sigma;
    // persisting that conduction charge requires moving the charged fluids
    // with the SAME post-solve field.  Drift therefore runs after the solve
    // (backward-Euler companion update: rho^{n+1} = rho^n - dt div(sigma
    // E^{n+1})), for ions and low-energy electrons alike.  The pre-solve
    // rho_total assembly above intentionally used the pre-drift densities.
    for (int lev = 0; lev < static_cast<int>(m_levels.size()); ++lev) {
        auto& fluid = *m_fluids[lev];
        auto const& level = m_levels[lev];
        fluid.UpdateIonDriftFiniteVolume(
            dt_s,
            level.geom,
            *level.efield_x,
            *level.efield_z,
            config.fluid,
            level.density_ratio);
        fluid.ComputeFluidChargeDensity();
    }
}

void RreaAmrexAdvance::ValidateLevelBindings() const
{
    if (m_levels.empty()) {
        throw std::runtime_error("RreaAmrexAdvance requires at least one AMReX level");
    }
    for (int lev = 0; lev < static_cast<int>(m_levels.size()); ++lev) {
        auto const& level = m_levels[lev];
        if (level.phi == nullptr || level.rho_c_per_m3 == nullptr
            || level.efield_x == nullptr || level.efield_z == nullptr) {
            throw std::runtime_error("RreaAmrexAdvance level has null field binding");
        }
        if (level.box_array.empty()) {
            throw std::runtime_error("RreaAmrexAdvance level has empty BoxArray");
        }
    }
}

}  // namespace rrea
