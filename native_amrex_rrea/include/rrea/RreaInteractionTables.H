#ifndef RREA_INTERACTION_TABLES_H
#define RREA_INTERACTION_TABLES_H

#include <AMReX_REAL.H>
#include <AMReX_Vector.H>

#include <map>
#include <string>

namespace rrea {

struct RreaInteractionTable {
    std::string name;
    std::string path;
    std::string sha256;
    std::string value_column;
    std::string units;
    std::string interpolation = "loglog_linear";
    std::string extrapolation = "forbidden";
    amrex::Vector<amrex::Real> energy_eV;
    amrex::Vector<amrex::Real> values;

    [[nodiscard]] amrex::Real Interpolate(amrex::Real energy_eV_query) const;
};

struct RreaMollerCdfGroup {
    amrex::Real primary_energy_eV = 0.0;
    amrex::Vector<amrex::Real> cdf_u;
    amrex::Vector<amrex::Real> secondary_energy_eV;
};

struct RreaConditionalCdfGroup {
    amrex::Real primary_energy_eV = 0.0;
    amrex::Vector<amrex::Real> cdf_u;
    amrex::Vector<amrex::Real> values;
};

// Schema-5 Goudsmit-Saunderson elastic tables.
// Per-energy elastic mean free path, effective screening eta (few-collision
// analytic single-scatter branch), and 1/G_1 transport MFP audit anchor.
struct RreaElasticMfpTable {
    amrex::Vector<amrex::Real> energy_eV;
    amrex::Vector<amrex::Real> elastic_mfp_m_stp;
    amrex::Vector<amrex::Real> screening_eta;
    amrex::Vector<amrex::Real> transport_mfp_m_stp;
};

// 2D conditional inverse-CDF cos(theta)(u) over (energy, path n = s/lambda_el).
// Stored value is one_minus_cos = 1 - cos, interpolated in log space over
// (log E, log n); index = (ie*n_path + ip)*n_u + iu.
struct RreaGsAngleTable {
    amrex::Vector<amrex::Real> energy_eV;   // sorted grid
    amrex::Vector<amrex::Real> path_n;      // sorted grid (s/lambda_el)
    amrex::Vector<amrex::Real> cdf_u;       // shared CDF nodes (strictly increasing)
    amrex::Vector<amrex::Real> one_minus_cos;  // flattened (energy, path, u)
};

struct RreaPhotonChannelProbabilities {
    amrex::Vector<amrex::Real> energy_eV;
    amrex::Vector<amrex::Real> p_compton;
    amrex::Vector<amrex::Real> p_photoelectric;
    amrex::Vector<amrex::Real> p_pair;
    amrex::Vector<amrex::Real> p_pair_nuclear;
    amrex::Vector<amrex::Real> p_pair_triplet;
    bool charged_feedback_split_pair_channels = false;
};

struct RreaComptonFinalState {
    amrex::Real recoil_electron_energy_eV = 0.0;
    amrex::Real scattered_photon_energy_eV = 0.0;
    amrex::Real cos_theta = 1.0;
};

struct RreaPhotoelectricSubshellCdfRow {
    amrex::Real cdf_u = 0.0;
    amrex::Real subshell_probability = 0.0;
    int element_Z = 0;
    std::string element_symbol;
    std::string shell_id;
    amrex::Real binding_energy_eV = 0.0;
    amrex::Real relaxation_energy_eV = 0.0;
};

struct RreaPhotoelectricSubshellCdfGroup {
    amrex::Real primary_energy_eV = 0.0;
    amrex::Vector<RreaPhotoelectricSubshellCdfRow> rows;
};

struct RreaPhotoelectricFinalState {
    amrex::Real photoelectron_energy_eV = 0.0;
    amrex::Real binding_energy_eV = 0.0;
    amrex::Real relaxation_energy_eV = 0.0;
    int element_Z = 0;
    std::string element_symbol;
    std::string shell_id;
};

enum class RreaPhotonChannel {
    Compton,
    Photoelectric,
    PairProduction,
    PairNuclear,
    PairTriplet,
};

struct RreaPositronAnnihilationFinalState {
    amrex::Real photon1_energy_eV = 0.0;
    amrex::Real photon2_energy_eV = 0.0;
    amrex::Real photon1_cos_theta = 1.0;
    amrex::Real photon1_azimuth_u = 0.0;
    bool valid = false;
    bool at_rest = false;
};

struct RreaPairFinalState {
    bool valid = false;
    RreaPhotonChannel channel = RreaPhotonChannel::PairProduction;
    amrex::Real electron_energy_eV = 0.0;
    amrex::Real positron_energy_eV = 0.0;
    amrex::Real recoil_electron_energy_eV = 0.0;
    amrex::Real local_deposit_energy_eV = 0.0;
    amrex::Real energy_residual_eV = 0.0;
    amrex::Real electron_dir_x = 0.0;
    amrex::Real electron_dir_y = 0.0;
    amrex::Real electron_dir_z = 1.0;
    amrex::Real positron_dir_x = 0.0;
    amrex::Real positron_dir_y = 0.0;
    amrex::Real positron_dir_z = 1.0;
    amrex::Real recoil_dir_x = 0.0;
    amrex::Real recoil_dir_y = 0.0;
    amrex::Real recoil_dir_z = 1.0;
    bool creates_target_ion = false;
    bool has_recoil_electron = false;
};

class RreaInteractionTables {
public:
    void Load(std::string const& manifest_path);

    [[nodiscard]] bool Loaded() const noexcept { return m_loaded; }
    [[nodiscard]] std::string const& TableClass() const noexcept { return m_table_class; }
    [[nodiscard]] std::string const& TransportModel() const noexcept { return m_transport_model; }
    [[nodiscard]] std::string const& PhysicsValidationStatus() const noexcept
    {
        return m_physics_validation_status;
    }
    [[nodiscard]] amrex::Real GsFewCollisionThreshold() const noexcept { return m_gs_few_collision_threshold; }
    [[nodiscard]] amrex::Real GsIsotropicAboveN() const noexcept { return m_gs_isotropic_above_n; }
    [[nodiscard]] bool PhotonFeedbackEnabled() const noexcept
    {
        return m_photon_feedback_enabled;
    }
    [[nodiscard]] bool HasTable(std::string const& name) const noexcept;
    // Energy-range accessors (photon_transport_fix_2026_07/table_range_startup_guard).
    // Each returns false and leaves the outputs unchanged when the container is
    // absent or empty, so a caller can skip a check for a table a given schema does
    // not load.  Named-table grids are sorted ascending (RreaInteractionTable::
    // Interpolate relies on it), so min/max come from front()/back().
    [[nodiscard]] bool TableEnergyRangeEv(
        std::string const& name, amrex::Real& min_eV, amrex::Real& max_eV) const noexcept;
    // Minimum tabulated value over the energy window [lo_eV, hi_eV]: grid points
    // inside the window plus the interpolated values at both (clamped) window
    // edges.  Returns false when the table is absent/empty or the window is
    // degenerate.  Used by the startup worst-case optical-depth guard
    // (photon review 2026-07).
    [[nodiscard]] bool MinTableValueInRange(
        std::string const& name,
        amrex::Real lo_eV,
        amrex::Real hi_eV,
        amrex::Real& min_value) const noexcept;
    [[nodiscard]] bool ConditionalCdfEnergyRangeEv(
        std::string const& name, amrex::Real& min_eV, amrex::Real& max_eV) const noexcept;
    [[nodiscard]] bool PhotonChannelEnergyRangeEv(
        amrex::Real& min_eV, amrex::Real& max_eV) const noexcept;
    [[nodiscard]] bool PhotoelectricSubshellEnergyRangeEv(
        amrex::Real& min_eV, amrex::Real& max_eV) const noexcept;
    [[nodiscard]] std::string const& ManifestPath() const noexcept { return m_manifest_path; }
    [[nodiscard]] std::string const& ManifestSha256() const noexcept { return m_manifest_sha256; }
    [[nodiscard]] std::map<std::string, std::string> const& TableSha256s() const noexcept
    {
        return m_table_sha256s;
    }

    [[nodiscard]] amrex::Real ElectronStoppingPower(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real PositronStoppingPower(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real ElectronIonizationMeanFreePath(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real BremsstrahlungMeanFreePath(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real PhotonInteractionMeanFreePath(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real WAirEvPerIonPair() const noexcept { return m_w_air_eV_per_ion_pair; }
    [[nodiscard]] amrex::Real ElectronCollisionLoss(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real ElectronEffectiveDrag(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real ElectronIonPairMeanFreePath(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real ElectronHardMollerMeanFreePath(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real ElectronHardMollerEnergyLoss(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real HardMollerSecondaryThresholdEv() const noexcept
    {
        return m_hard_moller_secondary_threshold_eV;
    }
    [[nodiscard]] amrex::Real HardMollerMfpScale() const noexcept
    {
        return m_hard_moller_mfp_scale;
    }
    [[nodiscard]] amrex::Real ElectronCollisionLossScale() const noexcept
    {
        return m_electron_collision_loss_scale;
    }
    [[nodiscard]] amrex::Real ElectronScatteringThetaScale() const noexcept
    {
        return m_electron_scattering_theta_scale;
    }
    [[nodiscard]] amrex::Real ElectronElasticTransportMeanFreePath(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real ElectronMultipleScatteringThetaRms(
        amrex::Real energy_eV,
        amrex::Real ds_m,
        amrex::Real density_ratio) const;
    // --- Schema-5 Goudsmit-Saunderson elastic (is_positron selects the table) ---
    [[nodiscard]] amrex::Real ElasticMeanFreePath(
        bool is_positron,
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real ScreeningEta(bool is_positron, amrex::Real energy_eV) const;
    // GS multiple-scattering cos(theta) draw at path n = s/lambda_el (n >= n_few).
    [[nodiscard]] amrex::Real SampleGsCosTheta(
        bool is_positron,
        amrex::Real energy_eV,
        amrex::Real path_n,
        amrex::Real cdf_u) const;
    // Analytic screened-Rutherford single-scatter cos(theta) (few-collision branch).
    [[nodiscard]] amrex::Real SampleSingleElasticCosTheta(
        bool is_positron,
        amrex::Real energy_eV,
        amrex::Real cdf_u) const;
    [[nodiscard]] amrex::Real SamplePositronBremsstrahlungPhotonEnergy(
        amrex::Real primary_energy_eV,
        amrex::Real cdf_u) const;
    [[nodiscard]] amrex::Real RunawayThresholdField(amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real SampleMollerSecondaryEnergy(
        amrex::Real primary_energy_eV,
        amrex::Real cdf_u) const;
    [[nodiscard]] amrex::Real ElectronRadiativeLoss(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real ElectronSoftRadiativeDrag(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real ElectronBremsstrahlungMeanFreePath(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real SampleBremsstrahlungPhotonEnergy(
        amrex::Real primary_energy_eV,
        amrex::Real cdf_u) const;
    [[nodiscard]] amrex::Real SampleBremsstrahlungCosTheta(
        amrex::Real primary_energy_eV,
        amrex::Real cdf_u) const;
    [[nodiscard]] amrex::Real PhotonFeedbackMeanFreePath(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] RreaPhotonChannel SamplePhotonChannel(
        amrex::Real energy_eV,
        amrex::Real cdf_u) const;
    [[nodiscard]] RreaComptonFinalState SampleComptonKleinNishinaFinalState(
        amrex::Real primary_energy_eV,
        amrex::Real draw_mu,
        amrex::Real draw_accept) const;
    [[nodiscard]] RreaPhotoelectricFinalState SamplePhotoelectricFinalState(
        amrex::Real photon_energy_eV,
        amrex::Real cdf_u) const;
    [[nodiscard]] amrex::Real PhotoelectricElectronEnergy(amrex::Real photon_energy_eV) const;
    // Sauter-Gavrila photoelectron polar cos(theta) relative to the incident
    // photon direction (sauter_gavrila_photoelectron_angle_2026_07).  draw_polar
    // (PhotoelectricAngle) drives the round-0 proposal; draw_azimuth
    // (PhotoelectricAzimuth) seeds the rejection stream and is reused at the call
    // site for the cone azimuth.
    [[nodiscard]] amrex::Real SamplePhotoelectronCosTheta(
        amrex::Real photoelectron_energy_eV,
        amrex::Real draw_polar,
        amrex::Real draw_azimuth) const;
    [[nodiscard]] RreaPairFinalState SamplePairFinalState(
        amrex::Real photon_energy_eV,
        RreaPhotonChannel channel,
        amrex::Real draw_invariant,
        amrex::Real draw_pair_polar,
        amrex::Real draw_pair_azimuth,
        amrex::Real draw_lepton_polar,
        amrex::Real draw_lepton_azimuth) const;
    [[nodiscard]] amrex::Real PositronCollisionLoss(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real PositronEffectiveDrag(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real PositronRadiativeLoss(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real PositronSoftRadiativeDrag(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real PositronBremsstrahlungMeanFreePath(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real PositronHardBhabhaMeanFreePath(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real PositronHardBhabhaEnergyLoss(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real SamplePositronBhabhaSecondaryEnergy(
        amrex::Real primary_energy_eV,
        amrex::Real cdf_u) const;
    [[nodiscard]] amrex::Real PositronAnnihilationMeanFreePath(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] RreaPositronAnnihilationFinalState SamplePositronAnnihilationFinalState(
        amrex::Real positron_kinetic_energy_eV,
        amrex::Real draw_energy,
        amrex::Real draw_accept,
        amrex::Real draw_azimuth) const;
    [[nodiscard]] amrex::Real PositronTransportMeanFreePath(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real PositronElasticTransportMeanFreePath(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real PositronMultipleScatteringThetaRms(
        amrex::Real energy_eV,
        amrex::Real ds_m,
        amrex::Real density_ratio) const;

private:
    [[nodiscard]] RreaInteractionTable const& Require(std::string const& name) const;

    bool m_loaded = false;
    bool m_photon_feedback_enabled = false;
    bool m_positron_transport_enabled = false;
    std::string m_table_class;
    std::string m_transport_model;
    std::string m_physics_validation_status;
    std::string m_manifest_path;
    std::string m_manifest_sha256;
    amrex::Real m_w_air_eV_per_ion_pair = 33.97;
    amrex::Real m_hard_moller_secondary_threshold_eV = 0.0;
    amrex::Real m_hard_moller_mfp_scale = 1.0;
    amrex::Real m_electron_collision_loss_scale = 1.0;
    amrex::Real m_electron_scattering_theta_scale = 1.0;
    std::map<std::string, RreaInteractionTable> m_tables;
    std::map<std::string, std::string> m_table_sha256s;
    amrex::Vector<RreaMollerCdfGroup> m_moller_cdf;
    std::map<std::string, amrex::Vector<RreaConditionalCdfGroup>> m_conditional_cdfs;
    RreaPhotonChannelProbabilities m_photon_channels;
    amrex::Vector<RreaPhotoelectricSubshellCdfGroup> m_photoelectric_subshell_cdf;
    // Schema-5 Goudsmit-Saunderson elastic tables.
    RreaElasticMfpTable m_electron_elastic_mfp;
    RreaElasticMfpTable m_positron_elastic_mfp;
    RreaGsAngleTable m_electron_gs_angle;
    RreaGsAngleTable m_positron_gs_angle;
    amrex::Real m_gs_few_collision_threshold = 10.0;
    amrex::Real m_gs_isotropic_above_n = 1.0e5;
};

std::string RreaSha256File(std::string const& path);

}  // namespace rrea

#endif
