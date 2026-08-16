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
    // Non-owning binding for the en_table_* fluid models; must outlive the
    // advance and be Loaded() whenever either table model is selected.
    LowEnergyElectronClosure const* electron_closure = nullptr;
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
    // Realized-E/N accounting when an en_table_* closure evaluated this call:
    // min/max span every evaluation (beginning-of-step chemistry field and
    // every Picard trial field -- all realized states the closure consumed);
    // held_below_cells is the LAST evaluation's count of the declared
    // hold-lowest-node policy.  Above-range or invalid states abort before
    // any commit, so they never appear here.
    bool closure_evaluated = false;
    double closure_min_en_td = 0.0;
    double closure_max_en_td = 0.0;
    long closure_held_below_cells = 0;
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
    // en_table closure support: evaluate the closure cell fields for every
    // level from the CURRENT bound cell fields, then collectively reduce the
    // range diagnostics and abort on any above-range/invalid state before it
    // can be committed.  Called before chemistry (attachment), before the
    // first face transport, and after every Picard field solve (mobility).
    void EvaluateClosureFields(
        RreaAmrexAdvanceConfig const& config,
        bool build_mobility,
        bool build_attachment,
        char const* stage);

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
    // en_table closure cell fields (1 ghost for the face stencil), allocated
    // lazily on the first step that selects a table model.
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_mu_e_cell;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_nu_att_cell;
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
