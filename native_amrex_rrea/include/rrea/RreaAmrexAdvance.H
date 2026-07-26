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

enum class BackgroundFieldInitializationMode {
    // Construct the analytic background and make it the initial bound
    // phi/Er/Ez state for a fresh run.
    InitializeAnalyticField,
    // Reconstruct only immutable background boundary/external-charge data.
    // The bound phi/Er/Ez fields are preserved exactly (checkpoint restart).
    PreserveBoundField
};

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
    // fluid_hot_loop_opt_2026_07: the ion-drift center-of-mass sweep is pure
    // diagnostics; the coupling sets this true only on reduced-CSV diag steps.
    bool collect_ion_drift_center_diagnostics = true;
    // Charge integrals require full-mesh sweeps plus global reductions.  Keep
    // them off between diagnostic steps; solver residual diagnostics remain
    // available after every solve.
    bool collect_electrostatic_charge_diagnostics = false;
};

struct RreaLevelChargeDiagnostics {
    double particle_charge_c = 0.0;
    double fluid_charge_c = 0.0;
    double external_charge_c = 0.0;
    double solved_charge_c = 0.0;
};

struct RreaAmrexAdvanceDiagnostics {
    amrex::Vector<RreaLevelChargeDiagnostics> level_charge;
    ConductivityPoissonSolveDiagnostics implicit_solve;
    ConductivityPoissonSolveDiagnostics static_solve;
    bool has_implicit_solve = false;
    bool has_static_solve = false;
    int carrier_picard_iterations = 0;
    double carrier_picard_normalized_current_change = 0.0;
    long carrier_picard_donor_changes = 0;
    long carrier_picard_total_donor_changes = 0;
    double max_normalized_reaction_charge_residual = 0.0;
    double max_normalized_face_current_residual = 0.0;
    double max_normalized_charge_continuity_residual = 0.0;
    double charge_continuity_absolute_residual_at_max = 0.0;
    double charge_continuity_scale_at_max = 0.0;
    double max_weighted_post_drift_gauss_residual = 0.0;
    double post_drift_gauss_residual_scale = 0.0;
};

class RreaAmrexAdvance {
public:
    RreaAmrexAdvance(
        amrex::Vector<RreaAmrexLevelBinding> level_bindings,
        int fluid_n_grow = 1);

    int FinestLevel() const noexcept;

    LowEnergyFluidState& Fluid(int lev);
    LowEnergyFluidState const& Fluid(int lev) const;

    void InitializeBackgroundState(
        FieldInitializerConfig const& config,
        BackgroundFieldInitializationMode mode);

    // Static initialization does not consume sources, run chemistry/drift, or
    // advance any evolution state.  Background initialization must have been
    // selected explicitly first.
    void SolveInitialElectrostaticState(
        RreaAmrexAdvanceConfig const& config);

    void AdvanceOneStep(
        double dt_s,
        RreaAmrexAdvanceConfig const& config);

    RreaAmrexAdvanceDiagnostics const& LastDiagnostics() const noexcept
    {
        return m_last_diagnostics;
    }

private:
    void ValidateLevelBindings() const;
    void ValidateEvolutionConfig(RreaAmrexAdvanceConfig const& config) const;
    void AssembleTotalCharge(bool collect_diagnostics);
    void SolveStatic(RreaAmrexAdvanceConfig const& config);

    amrex::Vector<RreaAmrexLevelBinding> m_levels;
    amrex::Vector<std::unique_ptr<LowEnergyFluidState>> m_fluids;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_phi_boundary;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_zero_phi_boundary;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_rho_external;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_rho_total;
    using FaceFabArray =
        amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM>;
    amrex::Vector<FaceFabArray> m_face_sigma;
    amrex::Vector<FaceFabArray> m_face_sigma_trial;
    amrex::Vector<FaceFabArray> m_face_efield;
    amrex::Vector<FaceFabArray> m_face_number_flux;
    amrex::Vector<FaceFabArray> m_face_number_flux_trial;
    amrex::Vector<FaceFabArray> m_face_donor;
    amrex::Vector<FaceFabArray> m_face_donor_trial;
    // fluid_marshalling_cache_2026_07: the grid layout and all field objects
    // bound into the Poisson state stay fixed for this advance object's
    // lifetime.  Build these vectors once instead of copying Geometry,
    // BoxArray, DistributionMapping, and pointer vectors every time step.
    ConductivityPoissonState m_poisson_state;
    // Same fixed bindings for the background-shifted dt=0 solve.  It omits
    // external charge/current and uses homogeneous boundary data.
    ConductivityPoissonState m_static_poisson_state;
    // poisson_solver_reuse_2026_07: persistent solver instance so the MLMG
    // hierarchy is reused across steps (rebuilt automatically on rebinding
    // because RreaAmrexAdvance itself is recreated then).
    ConductivityPoissonSolver m_poisson_solver;
    bool m_background_field_initialized = false;
    RreaAmrexAdvanceDiagnostics m_last_diagnostics;
};

}  // namespace rrea

#endif
