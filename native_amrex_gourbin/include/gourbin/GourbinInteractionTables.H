#ifndef GOURBIN_INTERACTION_TABLES_H
#define GOURBIN_INTERACTION_TABLES_H

#include <AMReX_REAL.H>
#include <AMReX_Vector.H>

#include <map>
#include <string>

namespace gourbin {

struct GourbinInteractionTable {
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

struct GourbinMollerCdfGroup {
    amrex::Real primary_energy_eV = 0.0;
    amrex::Vector<amrex::Real> cdf_u;
    amrex::Vector<amrex::Real> secondary_energy_eV;
};

struct GourbinConditionalCdfGroup {
    amrex::Real primary_energy_eV = 0.0;
    amrex::Vector<amrex::Real> cdf_u;
    amrex::Vector<amrex::Real> values;
};

struct GourbinPhotonChannelProbabilities {
    amrex::Vector<amrex::Real> energy_eV;
    amrex::Vector<amrex::Real> p_compton;
    amrex::Vector<amrex::Real> p_photoelectric;
    amrex::Vector<amrex::Real> p_pair;
    amrex::Vector<amrex::Real> p_pair_nuclear;
    amrex::Vector<amrex::Real> p_pair_triplet;
    bool charged_feedback_split_pair_channels = false;
};

struct GourbinComptonFinalState {
    amrex::Real recoil_electron_energy_eV = 0.0;
    amrex::Real scattered_photon_energy_eV = 0.0;
    amrex::Real cos_theta = 1.0;
};

struct GourbinPhotoelectricSubshellCdfRow {
    amrex::Real cdf_u = 0.0;
    amrex::Real subshell_probability = 0.0;
    int element_Z = 0;
    std::string element_symbol;
    std::string shell_id;
    amrex::Real binding_energy_eV = 0.0;
    amrex::Real relaxation_energy_eV = 0.0;
};

struct GourbinPhotoelectricSubshellCdfGroup {
    amrex::Real primary_energy_eV = 0.0;
    amrex::Vector<GourbinPhotoelectricSubshellCdfRow> rows;
};

struct GourbinPhotoelectricFinalState {
    amrex::Real photoelectron_energy_eV = 0.0;
    amrex::Real binding_energy_eV = 0.0;
    amrex::Real relaxation_energy_eV = 0.0;
    int element_Z = 0;
    std::string element_symbol;
    std::string shell_id;
};

enum class GourbinPhotonChannel {
    Compton,
    Photoelectric,
    PairProduction,
    PairNuclear,
    PairTriplet,
};

struct GourbinPositronAnnihilationFinalState {
    amrex::Real photon1_energy_eV = 0.0;
    amrex::Real photon2_energy_eV = 0.0;
    amrex::Real photon1_cos_theta = 1.0;
    amrex::Real photon1_azimuth_u = 0.0;
    bool valid = false;
    bool at_rest = false;
};

struct GourbinPairFinalState {
    bool valid = false;
    GourbinPhotonChannel channel = GourbinPhotonChannel::PairProduction;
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

class GourbinInteractionTables {
public:
    void Load(std::string const& manifest_path);

    [[nodiscard]] bool Loaded() const noexcept { return m_loaded; }
    [[nodiscard]] int SchemaVersion() const noexcept { return m_schema_version; }
    [[nodiscard]] std::string const& TableClass() const noexcept { return m_table_class; }
    [[nodiscard]] std::string const& TransportModel() const noexcept { return m_transport_model; }
    [[nodiscard]] std::string const& PhysicsValidationStatus() const noexcept
    {
        return m_physics_validation_status;
    }
    [[nodiscard]] bool IsRreaMcPicV2() const noexcept { return m_schema_version == 2; }
    [[nodiscard]] bool IsRreaMcPicV3PhotonFeedback() const noexcept
    {
        return m_schema_version == 3 && m_photon_feedback_enabled;
    }
    [[nodiscard]] bool IsRreaMcPicV4FullTransport() const noexcept
    {
        return m_schema_version == 4 && m_photon_feedback_enabled;
    }
    [[nodiscard]] bool PhotonFeedbackEnabled() const noexcept
    {
        return m_photon_feedback_enabled;
    }
    [[nodiscard]] bool V4FinalProductionReady() const noexcept
    {
        return m_v4_final_production_ready;
    }
    [[nodiscard]] bool V4HasIncompleteFinalPhysics() const noexcept
    {
        return m_v4_has_incomplete_final_physics;
    }
    [[nodiscard]] bool HasTable(std::string const& name) const noexcept;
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
    [[nodiscard]] amrex::Real ElectronElasticTransportMeanFreePath(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real ElectronMultipleScatteringThetaRms(
        amrex::Real energy_eV,
        amrex::Real ds_m,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real ElectronWentzelLargeAngleMeanFreePath(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real RunawayThresholdField(amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real SampleMollerSecondaryEnergy(
        amrex::Real primary_energy_eV,
        amrex::Real cdf_u) const;
    [[nodiscard]] amrex::Real ElectronRadiativeLoss(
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
    [[nodiscard]] GourbinPhotonChannel SamplePhotonChannel(
        amrex::Real energy_eV,
        amrex::Real cdf_u) const;
    [[nodiscard]] amrex::Real SampleComptonRecoilEnergy(
        amrex::Real primary_energy_eV,
        amrex::Real cdf_u) const;
    [[nodiscard]] amrex::Real SampleComptonScatterCosTheta(
        amrex::Real primary_energy_eV,
        amrex::Real cdf_u) const;
    [[nodiscard]] GourbinComptonFinalState SampleComptonKleinNishinaFinalState(
        amrex::Real primary_energy_eV,
        amrex::Real draw_mu,
        amrex::Real draw_accept) const;
    [[nodiscard]] GourbinPhotoelectricFinalState SamplePhotoelectricFinalState(
        amrex::Real photon_energy_eV,
        amrex::Real cdf_u) const;
    [[nodiscard]] amrex::Real PhotoelectricElectronEnergy(amrex::Real photon_energy_eV) const;
    [[nodiscard]] GourbinPairFinalState SamplePairFinalState(
        amrex::Real photon_energy_eV,
        GourbinPhotonChannel channel,
        amrex::Real draw_invariant,
        amrex::Real draw_pair_polar,
        amrex::Real draw_pair_azimuth,
        amrex::Real draw_lepton_polar,
        amrex::Real draw_lepton_azimuth) const;
    [[nodiscard]] amrex::Real SamplePairElectronShare(
        amrex::Real primary_energy_eV,
        amrex::Real cdf_u) const;
    [[nodiscard]] amrex::Real SamplePairCosTheta(
        amrex::Real primary_energy_eV,
        amrex::Real cdf_u) const;
    [[nodiscard]] amrex::Real PositronCollisionLoss(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real PositronEffectiveDrag(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real PositronRadiativeLoss(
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
    [[nodiscard]] GourbinPositronAnnihilationFinalState SamplePositronAnnihilationFinalState(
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
    [[nodiscard]] amrex::Real PositronWentzelLargeAngleMeanFreePath(
        amrex::Real energy_eV,
        amrex::Real density_ratio) const;
    [[nodiscard]] amrex::Real SampleWentzelLargeAngleCosTheta(
        amrex::Real energy_eV,
        amrex::Real cdf_u) const;

private:
    [[nodiscard]] GourbinInteractionTable const& Require(std::string const& name) const;

    bool m_loaded = false;
    bool m_photon_feedback_enabled = false;
    bool m_positron_transport_enabled = false;
    bool m_v4_final_production_ready = false;
    bool m_v4_has_incomplete_final_physics = false;
    int m_schema_version = 1;
    std::string m_table_class;
    std::string m_transport_model;
    std::string m_physics_validation_status;
    std::string m_manifest_path;
    std::string m_manifest_sha256;
    amrex::Real m_w_air_eV_per_ion_pair = 33.97;
    amrex::Real m_hard_moller_secondary_threshold_eV = 0.0;
    amrex::Real m_hard_moller_mfp_scale = 1.0;
    amrex::Real m_electron_collision_loss_scale = 1.0;
    std::map<std::string, GourbinInteractionTable> m_tables;
    std::map<std::string, std::string> m_table_sha256s;
    amrex::Vector<GourbinMollerCdfGroup> m_moller_cdf;
    std::map<std::string, amrex::Vector<GourbinConditionalCdfGroup>> m_conditional_cdfs;
    GourbinPhotonChannelProbabilities m_photon_channels;
    amrex::Vector<GourbinPhotoelectricSubshellCdfGroup> m_photoelectric_subshell_cdf;
};

std::string GourbinSha256File(std::string const& path);

}  // namespace gourbin

#endif
