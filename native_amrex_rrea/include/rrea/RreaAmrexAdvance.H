#ifndef RREA_AMREX_ADVANCE_H
#define RREA_AMREX_ADVANCE_H

#include "rrea/ConductivityPoissonSolver.H"
#include "rrea/RreaFieldInitializer.H"
#include "rrea/LowEnergyFluidState.H"

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Vector.H>

#include <memory>

namespace rrea {

struct RreaAmrexLevelBinding {
    amrex::Geometry geom;
    amrex::BoxArray box_array;
    amrex::DistributionMapping distribution_map;
    amrex::MultiFab* phi = nullptr;
    amrex::MultiFab const* rho_c_per_m3 = nullptr;
    amrex::MultiFab const* div_j_pic_c_per_m3_s = nullptr;
    amrex::MultiFab* efield_x = nullptr;
    amrex::MultiFab* efield_z = nullptr;
    amrex::MultiFab const* density_ratio = nullptr;
};

struct RreaAmrexAdvanceConfig {
    LowEnergyFluidConfig fluid;
    ConductivityPoissonConfig poisson;
    FieldInitializerConfig field_initializer;
    amrex::Vector<amrex::MultiFab const*> cloud_sigma_enhancement;
};

class RreaAmrexAdvance {
public:
    RreaAmrexAdvance(
        amrex::Vector<RreaAmrexLevelBinding> level_bindings,
        int fluid_n_grow = 1);

    int FinestLevel() const noexcept;

    LowEnergyFluidState& Fluid(int lev);
    LowEnergyFluidState const& Fluid(int lev) const;

    void InitializeAccelerationField(
        FieldInitializerConfig const& config = FieldInitializerConfig{});

    void AdvanceOneStep(
        double dt_s,
        RreaAmrexAdvanceConfig const& config);

private:
    void ValidateLevelBindings() const;

    amrex::Vector<RreaAmrexLevelBinding> m_levels;
    amrex::Vector<std::unique_ptr<LowEnergyFluidState>> m_fluids;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_phi_boundary;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_rho_external;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_rho_total;
    bool m_background_field_initialized = false;
};

}  // namespace rrea

#endif
