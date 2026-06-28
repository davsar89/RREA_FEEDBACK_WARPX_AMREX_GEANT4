#ifndef GOURBIN_AMREX_ADVANCE_H
#define GOURBIN_AMREX_ADVANCE_H

#include "gourbin/ConductivityPoissonSolver.H"
#include "gourbin/GourbinFieldInitializer.H"
#include "gourbin/LowEnergyFluidState.H"

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Vector.H>

#include <memory>

namespace gourbin {

struct GourbinAmrexLevelBinding {
    amrex::Geometry geom;
    amrex::BoxArray box_array;
    amrex::DistributionMapping distribution_map;
    amrex::MultiFab* phi = nullptr;
    amrex::MultiFab const* rho_c_per_m3 = nullptr;
    amrex::MultiFab const* div_j_pic_c_per_m3_s = nullptr;
    amrex::MultiFab* efield_x = nullptr;
    amrex::MultiFab* efield_z = nullptr;
};

struct GourbinAmrexAdvanceConfig {
    LowEnergyFluidConfig fluid;
    ConductivityPoissonConfig poisson;
    FieldInitializerConfig field_initializer;
};

class GourbinAmrexAdvance {
public:
    GourbinAmrexAdvance(
        amrex::Vector<GourbinAmrexLevelBinding> level_bindings,
        int fluid_n_grow = 1);

    int FinestLevel() const noexcept;

    LowEnergyFluidState& Fluid(int lev);
    LowEnergyFluidState const& Fluid(int lev) const;

    void InitializeAccelerationField(
        FieldInitializerConfig const& config = FieldInitializerConfig{});

    void AdvanceOneStep(
        double dt_s,
        GourbinAmrexAdvanceConfig config);

private:
    void ValidateLevelBindings() const;

    amrex::Vector<GourbinAmrexLevelBinding> m_levels;
    amrex::Vector<std::unique_ptr<LowEnergyFluidState>> m_fluids;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_phi_boundary;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_rho_external;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_rho_total;
    bool m_background_field_initialized = false;
};

}  // namespace gourbin

#endif
