#ifndef RREA_LOW_ENERGY_FLUID_STATE_H
#define RREA_LOW_ENERGY_FLUID_STATE_H

#include <AMReX_Array.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <limits>
#include <memory>
#include <string>

namespace rrea {

class LowEnergyElectronClosure;

struct LowEnergyFluidConfig {
    double electron_mobility_m2_per_vs = 0.1;
    double positive_ion_mobility_m2_per_vs = 2.0e-4;
    double negative_ion_mobility_m2_per_vs = 2.0e-4;
    bool ion_drift_enable = false;
    // conduction_charge_persistence_fix: low-energy electrons must advect so
    // the conduction (screening) charge accumulates in rho_fluid; the implicit
    // beta = eps0 + dt*sigma field solve alone is memoryless.  Enabled by
    // default because without it the self-consistent field never relaxes
    // cumulatively.
    bool electron_drift_enable = true;
    // Electron models: "absolute", "reduced_stp_density_scaled", or
    // "en_table_flux_v1" (field-dependent flux mobility from the
    // authenticated closure bundle; the caller supplies the evaluated cell
    // mobility field, and this struct's scalar is unused).
    std::string electron_mobility_model = "absolute";
    // Fail-closed scientific defaults (closure review 2026-08-16): the three
    // fluid coefficients that carry the closure physics default to NaN so a
    // direct engine invocation cannot silently acquire a stale historical
    // pair; every deck that selects a model consuming one of them must state
    // it, and validation only inspects the constants the selected model
    // actually uses.
    double electron_reduced_mobility_stp_m2_per_vs =
        std::numeric_limits<double>::quiet_NaN();
    std::string ion_mobility_model = "absolute";
    double positive_ion_reduced_mobility_stp_m2_per_vs = 1.4e-4;
    double negative_ion_reduced_mobility_stp_m2_per_vs = 1.9e-4;
    double ion_mobility_density_ratio_floor = 0.05;
    double ion_drift_cfl = 0.5;
    double transport_density_ratio = 1.0;
    double attachment_frequency_s = 2.0e6;
    // density_scaled_fluid_coefficients (EM/fluid review 2026-07): with
    // attachment_model = "density_scaled" the per-cell attachment frequency is
    //     nu(rho) = attachment_nu2_stp_s * rho + attachment_nu3_stp_s * rho^2
    // (two-body dissociative + three-body, both quoted at STP), replacing the
    // constant attachment_frequency_s.  "constant" keeps the legacy behavior
    // bit-exactly.  "en_table_attachment_v1" consumes a caller-evaluated
    // field-dependent frequency field instead and bypasses both scalars and
    // the density-only attachment cache.
    std::string attachment_model = "constant";
    double attachment_nu2_stp_s = std::numeric_limits<double>::quiet_NaN();
    double attachment_nu3_stp_s = std::numeric_limits<double>::quiet_NaN();
    double recombination_coefficient_m3_per_s = 0.0;
    // thread_transport_2026_07: OpenMP thread count for the ion-drift
    // finite-volume substep only (0 = follow the global OpenMP setting).
    // The substep is a pure stencil update with tile-disjoint writes and no
    // reductions, so the result is bitwise-identical for any value.
    int omp_threads = 0;
};

// Rank-local realized-E/N accounting from one closure cell-field build.
// Callers reduce across ranks and must abort on above_range/invalid before
// committing any state; held_below counts the declared hold-lowest-node
// policy in action and is reporting, not an error.
struct LowEnergyClosureFieldDiagnostics {
    double min_en_td = std::numeric_limits<double>::max();
    double max_en_td = 0.0;
    long held_below_cells = 0;
    long above_range_cells = 0;
    long invalid_cells = 0;
};

// Phase-1/2/3 closure evaluation (external review 2026-08-16): from the
// complete cell-centered field magnitude |E| = hypot(Er, Ez) and the
// Loschmidt-relative density ratio chi, evaluate E/N = |E|*1e21/(chi*N0) and
// write the LOCAL coefficients mu_e = K0(E/N)/chi [m^2/Vs] and
// nu_att = nu3_ref(E/N)*chi^2 [1/s] into cell fields (either output may be
// null when its model is inactive).  No mobility floor enters E/N: chi is
// validated positive and a nonpositive/nonfinite chi or field is counted in
// diagnostics.invalid_cells.  Outputs need >= 1 ghost cell; valid cells are
// written and FillBoundary supplies the rest, so the face-transport stencil
// never reads fabricated out-of-domain physics.
void BuildElectronClosureCellFields(
    amrex::Geometry const& geom,
    amrex::MultiFab const& efield_x_cell,
    amrex::MultiFab const& efield_z_cell,
    amrex::MultiFab const* density_ratio,
    double scalar_density_ratio,
    LowEnergyElectronClosure const& closure,
    amrex::MultiFab* mu_e_cell,
    amrex::MultiFab* nu_att_cell,
    LowEnergyClosureFieldDiagnostics& diagnostics);

struct LowEnergyCarrierDriftDiagnostics {
    double max_drift_speed_m_per_s = 0.0;
    double cfl_dt_s = 1.0e300;
    int substeps = 0;
    double max_outgoing_cfl = 0.0;
    double max_normalized_continuity_residual = 0.0;
    double positive_ion_center_r_m = 0.0;
    double positive_ion_center_z_m = 0.0;
    double positive_ion_initial_center_z_m = 0.0;
    double positive_ion_drift_z_m = 0.0;
    double negative_ion_center_r_m = 0.0;
    double negative_ion_center_z_m = 0.0;
    double density_ratio_at_positive_ion_center = 1.0;
    double mu_pos_at_positive_ion_center_m2_per_vs = 0.0;
};

struct LowEnergyFluidHistoricalState {
    LowEnergyCarrierDriftDiagnostics last_carrier_drift;
    bool positive_ion_initial_center_set = false;
    double positive_ion_initial_center_z_m = 0.0;
};

class LowEnergyFluidState {
public:
    LowEnergyFluidState(
        amrex::BoxArray const& ba,
        amrex::DistributionMapping const& dm,
        int n_grow);

    amrex::MultiFab& LowElectronDensity() noexcept { return *m_ne_low; }
    amrex::MultiFab& PositiveIonDensity() noexcept { return *m_n_pos; }
    amrex::MultiFab& NegativeIonDensity() noexcept { return *m_n_neg; }
    amrex::MultiFab& LowElectronSourceRate() noexcept { return *m_s_low_electron; }
    amrex::MultiFab& PositiveIonSourceRate() noexcept { return *m_s_positive_ion; }
    amrex::MultiFab& DirectNegativeIonSourceRate() noexcept { return *m_s_direct_negative_ion; }
    amrex::MultiFab& Conductivity() noexcept { return *m_sigma; }
    amrex::MultiFab& MaxwellTime() noexcept { return *m_tau_m; }
    amrex::MultiFab& FluidChargeDensity() noexcept { return *m_rho_fluid; }
    amrex::MultiFab const& LowElectronDensity() const noexcept { return *m_ne_low; }
    amrex::MultiFab const& PositiveIonDensity() const noexcept { return *m_n_pos; }
    amrex::MultiFab const& NegativeIonDensity() const noexcept { return *m_n_neg; }
    amrex::MultiFab const& LowElectronSourceRate() const noexcept { return *m_s_low_electron; }
    amrex::MultiFab const& PositiveIonSourceRate() const noexcept { return *m_s_positive_ion; }
    amrex::MultiFab const& DirectNegativeIonSourceRate() const noexcept { return *m_s_direct_negative_ion; }
    amrex::MultiFab const& Conductivity() const noexcept { return *m_sigma; }
    amrex::MultiFab const& MaxwellTime() const noexcept { return *m_tau_m; }
    amrex::MultiFab const& FluidChargeDensity() const noexcept { return *m_rho_fluid; }

    void SetVal(double value);
    // attachment_frequency_cell is the en_table_attachment_v1 binding: the
    // caller owns evaluation, range policy, and finite/nonnegative
    // validation of the field (BuildElectronClosureCellFields), it must be
    // non-null exactly when that model is selected, and the table path never
    // reads the density-only attachment cache.
    void UpdateFromIonizationSource(
        double dt,
        LowEnergyFluidConfig const& config,
        amrex::MultiFab const* density_ratio = nullptr,
        amrex::MultiFab const* attachment_frequency_cell = nullptr);
    // FluidChargeDensity is an independently persisted conservative variable.
    // After a caller directly changes any carrier density, call
    // ComputeFluidChargeDensity once before the next chemistry/production
    // advance.  Chemistry and drift then update charge from their exact
    // source/current balance instead of reconstructing a near-cancellation.
    // collect_center_diagnostics gates the
    // post-drift center-of-mass sweep (a pure-diagnostic full-mesh pass with
    // global reductions, consumed only by the reduced CSV on diag steps).
    // The initial-center latch always runs until it is set so
    // positive_ion_initial_center_z_m keeps its historical first-step value.
    // Freeze the post-chemistry carrier state used by the full-step implicit
    // field/current pair.  Every Picard trial is built from this same state.
    void PrepareImplicitCarrierDrift(
        amrex::Geometry const& geom,
        LowEnergyFluidConfig const& config,
        amrex::MultiFab const* density_ratio = nullptr);
    // Build physical face conductivity, per-species number flux (components
    // +ion, -ion, electron), and donor markers from a physical face E field.
    // The same number flux is later consumed by ApplyImplicitCarrierDrift.
    // electron_mobility_cell is the en_table_flux_v1 binding (non-null
    // exactly when that model is selected, >= 1 filled ghost cell, finite
    // and nonnegative): the same evaluated cell mobility feeds the face
    // average used by BOTH the number flux and the face conductivity, so the
    // transport-current/elliptic-current identity survives the table model.
    void BuildImplicitFaceTransport(
        amrex::Geometry const& geom,
        amrex::Array<amrex::MultiFab const*, AMREX_SPACEDIM> const& face_efield,
        LowEnergyFluidConfig const& config,
        amrex::Array<amrex::MultiFab*, AMREX_SPACEDIM> const& face_sigma,
        amrex::Array<amrex::MultiFab*, AMREX_SPACEDIM> const& face_number_flux,
        amrex::Array<amrex::MultiFab*, AMREX_SPACEDIM> const& face_donor,
        amrex::MultiFab const* electron_mobility_cell = nullptr);
    // Apply one finite-volume update from the exact converged face fluxes.
    // This routine never subcycles: an excessive multidimensional outgoing
    // CFL is a consistency error and fails closed before modifying densities.
    void ApplyImplicitCarrierDrift(
        double dt,
        amrex::Geometry const& geom,
        amrex::Array<amrex::MultiFab const*, AMREX_SPACEDIM> const& face_number_flux,
        LowEnergyFluidConfig const& config,
        amrex::MultiFab const* density_ratio = nullptr,
        bool collect_center_diagnostics = true);
    // Cell sigma/tau_m stay diagnostic (only FACE sigma enters the solve),
    // but they must describe the same closure: the en_table_flux_v1 model
    // passes the same evaluated cell mobility here as the face build uses.
    void ComputeConductivity(
        LowEnergyFluidConfig const& config,
        amrex::MultiFab const* density_ratio = nullptr,
        amrex::MultiFab const* electron_mobility_cell = nullptr);
    void ComputeFluidChargeDensity();
    LowEnergyCarrierDriftDiagnostics const& LastCarrierDriftDiagnostics() const noexcept
    {
        return m_last_carrier_drift;
    }
    double LastReactionChargeConservationResidual() const noexcept
    {
        return m_last_reaction_charge_residual;
    }
    [[nodiscard]] LowEnergyFluidHistoricalState SnapshotHistoricalState() const noexcept
    {
        return LowEnergyFluidHistoricalState{
            m_last_carrier_drift,
            m_positive_ion_initial_center_set,
            m_positive_ion_initial_center_z_m};
    }
    void RestoreHistoricalState(LowEnergyFluidHistoricalState const& state) noexcept
    {
        m_last_carrier_drift = state.last_carrier_drift;
        m_positive_ion_initial_center_set = state.positive_ion_initial_center_set;
        m_positive_ion_initial_center_z_m = state.positive_ion_initial_center_z_m;
    }

private:
    static void ValidateCarrierTransportConfig(
        LowEnergyFluidConfig const& config,
        bool require_drift_cfl);
    void CollectCarrierDriftCenterDiagnostics(
        amrex::Geometry const& geom,
        LowEnergyFluidConfig const& config,
        amrex::MultiFab const* density_ratio,
        bool collect_center_diagnostics);
    std::unique_ptr<amrex::MultiFab> m_ne_low;
    std::unique_ptr<amrex::MultiFab> m_n_pos;
    std::unique_ptr<amrex::MultiFab> m_n_neg;
    std::unique_ptr<amrex::MultiFab> m_s_low_electron;
    std::unique_ptr<amrex::MultiFab> m_s_positive_ion;
    std::unique_ptr<amrex::MultiFab> m_s_direct_negative_ion;
    std::unique_ptr<amrex::MultiFab> m_sigma;
    std::unique_ptr<amrex::MultiFab> m_tau_m;
    std::unique_ptr<amrex::MultiFab> m_rho_fluid;
    // Scratch used only to audit that attachment/recombination preserve the
    // species-derived charge.  The authoritative conservative rho field is
    // never overwritten with a normalized residual.
    std::unique_ptr<amrex::MultiFab> m_charge_residual;
    LowEnergyCarrierDriftDiagnostics m_last_carrier_drift;
    double m_last_reaction_charge_residual = 0.0;
    bool m_positive_ion_initial_center_set = false;
    double m_positive_ion_initial_center_z_m = 0.0;
    // Persist only the frozen carrier/density state used by production
    // Picard iterations.  The compatibility cell-field wrapper owns its
    // temporary cell-to-face interpolation storage locally.
    std::unique_ptr<amrex::MultiFab> m_drift_old_pos;
    std::unique_ptr<amrex::MultiFab> m_drift_old_neg;
    std::unique_ptr<amrex::MultiFab> m_drift_old_ele;
    std::unique_ptr<amrex::MultiFab> m_drift_den_g;
    bool m_implicit_drift_prepared = false;
    // Cached density-scaled attachment factors (components: 0 = decay,
    // 1 = source factor); valid while (dt, density-ratio field) are unchanged.
    std::unique_ptr<amrex::MultiFab> m_attach_factors;
    double m_attach_cache_dt = -1.0;
    amrex::MultiFab const* m_attach_cache_density = nullptr;
    double m_attach_cache_nu2 = -1.0;
    double m_attach_cache_nu3 = -1.0;
    double m_attach_cache_scalar_ratio = -1.0;
};

}  // namespace rrea

#endif
