#ifndef RREA_AMREX_ADVANCE_H
#define RREA_AMREX_ADVANCE_H

#include "rrea/RreaFieldInitializer.H"
#include "rrea/LowEnergyFluidState.H"
#include "rrea/RreaMaxwellTMRZ.H"

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Vector.H>

#include <cmath>
#include <limits>
#include <memory>

namespace rrea {

inline constexpr double kMaterialContinuityRelativeTolerance = 1.0e-10;
// Eightfold binary64 cancellation floor for the six-term material identity;
// the runtime, not a copied run parameter, supplies its charge scale.
inline const double kMaterialContinuityAbsoluteMacroFraction =
    8.0 * std::sqrt(std::numeric_limits<double>::epsilon());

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
    FieldInitializerConfig field_initializer;
    // Accuracy targets select equal material substeps; hard guards certify
    // every realized substep.  All are dimensionless: dt*sigma/eps0,
    // explicit tensor-diffusion number, and dt*reaction spectral rate.
    double material_conduction_target = 0.08;
    double material_conduction_guard = 0.1;
    double material_diffusion_target = 0.8;
    double material_diffusion_guard = 1.0;
    double material_reaction_target = 0.08;
    double material_reaction_guard = 0.1;
    int material_min_substeps = 2;
    int material_max_substeps = 64;
    // Non-owning binding for the en_table_* fluid models; must outlive the
    // advance and be Loaded() whenever either table model is selected.
    LowEnergyElectronClosure const* electron_closure = nullptr;
    // Smallest represented charged macro weight in physical electrons.
    // The continuity gate permits at most
    // kMaterialContinuityAbsoluteMacroFraction of this charge per cell as an
    // absolute binary64 accumulation residual.
    double minimum_represented_charge_e =
        std::numeric_limits<double>::quiet_NaN();
    // The ion-drift center-of-mass sweep is pure
    // diagnostics; the coupling sets this true only on reduced-CSV diag steps.
    bool collect_ion_drift_center_diagnostics = true;
};

struct RreaAmrexAdvanceDiagnostics {
    double max_normalized_reaction_charge_residual = 0.0;
    // Realized-E/N accounting when an en_table_* closure evaluated this call:
    // min/max span the chemistry field and all fluid/Maxwell substeps;
    // there is no Picard loop;
    // held_below_cells is the LAST evaluation's count of the declared
    // hold-lowest-node policy.  Above-range or invalid states abort before
    // any commit, so they never appear here.
    bool closure_evaluated = false;
    double closure_min_en_td = 0.0;
    double closure_max_en_td = 0.0;
    long closure_held_below_cells = 0;
    // Maximum over every closure evaluation in the step.  Each category is
    // itself max(volume-integrated held/total, held peak/global peak), so a
    // compact but locally dominant screened core cannot hide in a whole-
    // domain integral.
    double closure_max_held_below_electron_fraction = 0.0;
    double closure_max_held_below_source_fraction = 0.0;
    double closure_max_held_below_conductivity_fraction = 0.0;
    // Maxwell TM branch: eps0-Gauss residual is MONITORED, never gated.
    // The fail-closed material-continuity check below preserves the initial
    // residual because discrete div(curl) vanishes.  The accepted seed
    // injection is a fixed baseline defect, so this normalized number remains
    // a monitor rather than a direct bound on longitudinal field error.
    bool maxwell_active = false;
    double maxwell_gauss_residual_normalized = 0.0;
    // Before the outer step is published, persisted particle + fluid charge
    // at both time levels is checked against the time-averaged face currents
    // already handed to the Maxwell substeps. Unlike the Gauss monitor, this
    // is a fail-closed material-continuity invariant.
    double maxwell_charge_continuity_max_relative = 0.0;
    double maxwell_charge_continuity_max_abs_e_per_cell = 0.0;
    double maxwell_btheta_max_t = 0.0;
    double maxwell_scattered_energy_j = 0.0;
    // Maximum actual-substep material-centering parameter, formed from the
    // face conductivity used to build the shared carrier/Ampere current.
    // Values << 1 bound the forward material response independently of how
    // many orders of magnitude sigma grew from its ambient value.
    double maxwell_max_dt_sigma_face_over_eps0 = 0.0;
    // Maximum actual-substep tensor-diffusion stability number
    // 2*dt_sub*lambda_max(D)*(dr^-2+dz^-2); required < 1.
    double fluid_max_explicit_diffusion_number = 0.0;
    int material_substeps = 0;
    double fluid_max_reaction_number = 0.0;
    // Total-field energy change relative to the immutable ambient, including
    // eps0 integral(Eambient.Escattered) dV.  Unlike scattered-only energy,
    // this is the quantity that can close a Joule/Poynting energy balance.
    double maxwell_energy_change_from_ambient_j = 0.0;
    double maxwell_joule_work_j = 0.0;
    double maxwell_poynting_out_j = 0.0;
    double maxwell_energy_balance_residual_j = 0.0;
    double maxwell_jz_moment_a_m = 0.0;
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

    void AdvanceOneStep(
        double dt_s,
        RreaAmrexAdvanceConfig const& config);

    // Maxwell TM branch: rank-local kinetic net-chord face currents for THIS
    // step, in the padded index-space layout of the coupling's segment
    // deposit (converted to physical A/m^2 and Allreduced inside).  Must be
    // bound before AdvanceOneStep on every Maxwell step; cleared after use.
    void BindKineticCurrent(
        std::vector<double> const* jr_index,
        std::vector<double> const* jz_index,
        int pad_cells,
        double charge_per_index_flux_c);

    // Capture the actual bound particle + fluid charge as rho^n for the next
    // Maxwell continuity check.  The coupling calls this after initialization
    // and again after any explicit scheduled injection, before particles move.
    void PrimeMaxwellContinuityReference();

    // Maxwell TM state persistence (replicated scattered field + Btheta).
    // Rank 0 writes; every rank reads the identical state.
    void WriteMaxwellState(std::string const& checkpoint_dir) const;
    void ReadMaxwellState(std::string const& checkpoint_dir);
    bool MaxwellActive() const noexcept { return m_maxwell_initialized; }
    [[nodiscard]] double MaxwellBthetaAt(double r_m, double z_m) const noexcept;

    // EM near-to-far data: per-step scattered tangential/normal fields on an
    // inset closed surface, appended by rank 0 to <dir>/rrea_em_boundary.bin.
    // An off-axis vector surface integral is required for a radio observable;
    // exact-axis m=0 output is longitudinal only.  Empty path disables
    // recording.
    void SetMaxwellBoundaryRecordDir(std::string dir)
    {
        m_maxwell_boundary_dir = std::move(dir);
    }
    void AppendMaxwellBoundaryRecord(double time_s) const;

    RreaAmrexAdvanceDiagnostics const& LastDiagnostics() const noexcept
    {
        return m_last_diagnostics;
    }

private:
    void ValidateLevelBindings() const;
    void ValidateEvolutionConfig(RreaAmrexAdvanceConfig const& config) const;
    void AssembleTotalCharge(bool collect_diagnostics);
    // en_table closure support: evaluate the closure cell fields for every
    // level from the CURRENT bound cell fields, then collectively reduce the
    // range diagnostics and abort on any above-range/invalid state before it
    // can be committed.  Called from the current field at each explicit
    // fluid/Maxwell substep; there is no Picard loop.
    void EvaluateClosureFields(
        RreaAmrexAdvanceConfig const& config,
        bool build_mobility,
        bool build_attachment,
        char const* stage);
    // J_total on the physical faces: the fluid's committed species currents
    // (qe * [Gamma+ - Gamma- - Gamma_e], components 0/1/2) plus the kinetic
    // net-chord deposit converted from index space -- the ONE current that
    // enters Ampere's law, the continuity gate, and the Joule ledger.
    void AssembleTotalFaceCurrent(
        std::vector<double>& jr_total, std::vector<double>& jz_total);
    // Fail-closed MATERIAL continuity before the outer step is committed:
    // rho^{n+1} - rho^n + dt div J = 0 per cell in the physical RZ metric,
    // at 1e-10 relative with an absolute binary64 cancellation floor times
    // one minimum-represented macro charge per cell (denormal/empty-cell
    // tails; a one-macro bookkeeping leak stays millions of times larger).
    // rho^n is the primed previous total; rho^{n+1} is reassembled from the same bound
    // objects, so the identity covers survival, birth, kinetic/fluid
    // transfer, annihilation, resampling and absorbing escape.  Throws
    // collectively on violation.
    void VerifyMaterialContinuity(
        RreaAmrexAdvanceConfig const& config,
        double dt_s,
        std::vector<double> const& jr_total,
        std::vector<double> const& jz_total);
    // Boundary Poynting power of the TOTAL field, (E x B)/mu0 . dA over the
    // open faces (outer radial ring + top/bottom annuli), trapezoid-centred
    // on the staggered samples.
    [[nodiscard]] double MaxwellBoundaryPoyntingPower() const;
    // Joule power Sum J . E_total dV over both face families (dual volumes;
    // z-face endpoints carry half cells).  Calls bracketing MaxwellStep form
    // J.(E^m+E^{m+1})/2; only the first accumulates the shared Jz moment.
    [[nodiscard]] double MaxwellJoulePowerAndJzMoment(
        std::vector<double> const& jr_total,
        std::vector<double> const& jz_total,
        bool accumulate_jz_moment = true);
    // eps0-Gauss MONITOR (never a gate): eps0 div E_scattered tracks the free
    // charge; the fail-closed continuity identity keeps the initial seed
    // defect invariant, so the residual is that accepted baseline plus
    // round-off.  Records the normalized maximum.
    void RecordGaussMonitor();

    amrex::Vector<RreaAmrexLevelBinding> m_levels;
    amrex::Vector<std::unique_ptr<LowEnergyFluidState>> m_fluids;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_rho_total;
    using FaceFabArray =
        amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM>;
    amrex::Vector<FaceFabArray> m_face_efield;
    amrex::Vector<FaceFabArray> m_face_number_flux;
    // en_table closure cell fields (1 ghost for the face stencil), allocated
    // lazily on the first step that selects a table model.
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_mu_e_cell;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_nu_att_cell;
    // Components (Drr, Drz, Dzz), built from the closure's D_L/D_T and the
    // current cell-centered field.  The identical face flux derived from this
    // tensor advances electron density and supplies Maxwell current.
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_diffusion_tensor_e_cell;
    bool m_background_field_initialized = false;
    RreaAmrexAdvanceDiagnostics m_last_diagnostics;

    // ---- Maxwell TM branch (field_model = maxwell_rz_yee_material_coupled)
    // Physics: d(scattered E)/dt = c^2 curl B - J_total/eps0 with the static
    // ambient profile carried separately; conduction enters through the
    // fluid's own committed face currents (which respond to E_total), so
    // there is no sigma term to double count and fluid continuity and the
    // field share one current exactly. State is replicated on every rank;
    // each fluid/Maxwell substep Allreduces the shared J vectors.
    // Persistent B keeps the outer E(t),B(t-dt/2) checkpoint/radio staggering;
    // the advance re-staggers it temporarily when the internal count changes.
    void InitializeMaxwellState();
    void InitializeMaxwellAmbient(RreaAmrexAdvanceConfig const& config);
    void CommitMaxwellTotalField();
    void AdvanceOneStepMaxwell(
        double dt_s, RreaAmrexAdvanceConfig const& config);
    std::string m_maxwell_boundary_dir;
    MaxwellTMRZ m_maxwell;                     // scattered Er/Ez/Btheta
    std::vector<double> m_maxwell_er_ambient;  // static ambient, Er faces
    std::vector<double> m_maxwell_ez_ambient;  // static ambient, Ez faces
    bool m_maxwell_initialized = false;
    std::unique_ptr<amrex::MultiFab> m_maxwell_rho_previous;
    bool m_maxwell_continuity_primed = false;
    // Ambient is analytic/reconstructible and therefore not checkpointed.
    // Track it separately so a restored scattered state rebuilds the ambient
    // before the first restarted current evaluation.
    bool m_maxwell_ambient_initialized = false;
    int m_maxwell_coupling_substeps = 0;  // log count changes, no physics state
    std::vector<double> const* m_kinetic_jr_index = nullptr;
    std::vector<double> const* m_kinetic_jz_index = nullptr;
    int m_kinetic_pad_cells = 0;
    double m_kinetic_charge_per_index_flux_c = 0.0;
};

}  // namespace rrea

#endif
