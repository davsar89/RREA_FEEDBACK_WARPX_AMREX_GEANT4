#include "gourbin/GourbinInteractionTables.H"

#include <AMReX.H>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

void require_close(double actual, double expected, double reltol, std::string const& label)
{
    double const denom = std::max(std::abs(expected), 1.0);
    if (std::abs(actual - expected) / denom > reltol) {
        throw std::runtime_error(
            label + " mismatch: expected " + std::to_string(expected)
            + " got " + std::to_string(actual));
    }
}

void require_unit_vector(double x, double y, double z, std::string const& label)
{
    double const norm = std::sqrt(x * x + y * y + z * z);
    require_close(norm, 1.0, 1.0e-12, label);
}

}  // namespace

int main(int argc, char** argv)
{
    if (argc != 2) {
        std::cerr << "usage: gourbin_interaction_tables_smoke <manifest.json>\n";
        return EXIT_FAILURE;
    }
    try {
        gourbin::GourbinInteractionTables tables;
        tables.Load(argv[1]);
        if (!tables.Loaded()) {
            throw std::runtime_error("tables did not report loaded");
        }
        if (tables.ManifestSha256().empty()) {
            throw std::runtime_error("manifest SHA256 is empty");
        }
        if (tables.IsRreaMcPicV4FullTransport()) {
            if (!tables.PhotonFeedbackEnabled()) {
                throw std::runtime_error("schema-v4 photon feedback not enabled");
            }
            if (std::abs(tables.HardMollerMfpScale() - 80.0) > 1.0e-12) {
                throw std::runtime_error("schema-v4 hard-Moller MFP scale should use calibrated default 80.0");
            }
            if (std::abs(tables.ElectronCollisionLossScale() - 1.642) > 1.0e-12) {
                throw std::runtime_error(
                    "schema-v4 electron collision-loss scale should use calibrated default 1.642");
            }
            if (!tables.V4FinalProductionReady()) {
                throw std::runtime_error("schema-v4 final-candidate manifest should report runtime contracts complete");
            }
            if (tables.TableClass() != "rrea_per_particle_mc_pic_v4_full_transport") {
                throw std::runtime_error("unexpected schema-v4 table class");
            }
            if (tables.TransportModel() != "rrea_mc_pic_v4_full_transport") {
                throw std::runtime_error("unexpected schema-v4 transport model");
            }
            if (tables.TableSha256s().size() != 27U) {
                throw std::runtime_error("expected twenty-seven schema-v4 loader table SHA256 entries after positron completion");
            }
            double const collision = tables.ElectronCollisionLoss(1.0e6, 1.0);
            double const hard_loss = tables.ElectronHardMollerEnergyLoss(1.0e6, 1.0);
            double const restricted = tables.ElectronEffectiveDrag(1.0e6, 1.0);
            if (!(collision > 0.0 && hard_loss > 0.0 && restricted > 0.0 && restricted < collision)) {
                throw std::runtime_error("schema-v4 restricted hard-Moller-subtracted drag sanity failed");
            }
            double const brems_mfp = tables.ElectronBremsstrahlungMeanFreePath(1.0e6, 1.0);
            if (brems_mfp <= 0.0) {
                throw std::runtime_error("schema-v4 brems MFP must be positive");
            }
            double const photon_energy = tables.SampleBremsstrahlungPhotonEnergy(1.0e6, 0.5);
            if (photon_energy <= 0.0 || photon_energy >= 1.0e6) {
                throw std::runtime_error("schema-v4 brems photon energy outside physical range");
            }
            double const photon_mfp = tables.PhotonFeedbackMeanFreePath(1.0e6, 1.0);
            if (photon_mfp <= 0.0) {
                throw std::runtime_error("schema-v4 photon MFP must be positive");
            }
            auto const channel = tables.SamplePhotonChannel(1.0e6, 0.5);
            if (channel != gourbin::GourbinPhotonChannel::Compton
                && channel != gourbin::GourbinPhotonChannel::Photoelectric) {
                throw std::runtime_error("schema-v4 1 MeV photon channel should not be pair");
            }
            auto const compton = tables.SampleComptonKleinNishinaFinalState(1.0e6, 0.5, 0.25);
            require_close(
                compton.recoil_electron_energy_eV + compton.scattered_photon_energy_eV,
                1.0e6,
                1.0e-10,
                "schema-v4 Compton energy conservation");
            if (compton.cos_theta < -1.0 || compton.cos_theta > 1.0) {
                throw std::runtime_error("schema-v4 Compton cos(theta) outside bounds");
            }
            auto const photo = tables.SamplePhotoelectricFinalState(1.0e5, 0.5);
            require_close(
                photo.photoelectron_energy_eV + photo.binding_energy_eV,
                1.0e5,
                1.0e-10,
                "schema-v4 photoelectric energy conservation");
            if (photo.element_Z <= 0 || photo.binding_energy_eV <= 0.0) {
                throw std::runtime_error("schema-v4 photoelectric subshell sample invalid");
            }
            auto const pair = tables.SamplePairFinalState(
                2.0e6,
                gourbin::GourbinPhotonChannel::PairNuclear,
                0.35,
                0.25,
                0.1,
                0.6,
                0.3);
            if (!pair.valid || pair.electron_energy_eV <= 0.0 || pair.positron_energy_eV <= 0.0) {
                throw std::runtime_error("schema-v4 pair nuclear final state invalid");
            }
            require_close(
                pair.electron_energy_eV + pair.positron_energy_eV + pair.local_deposit_energy_eV,
                2.0e6 - 2.0 * 510998.95,
                1.0e-9,
                "schema-v4 nuclear pair energy conservation");
            require_unit_vector(pair.electron_dir_x, pair.electron_dir_y, pair.electron_dir_z, "schema-v4 pair electron direction");
            require_unit_vector(pair.positron_dir_x, pair.positron_dir_y, pair.positron_dir_z, "schema-v4 pair positron direction");
            auto const triplet = tables.SamplePairFinalState(
                3.0e6,
                gourbin::GourbinPhotonChannel::PairTriplet,
                0.2,
                0.4,
                0.7,
                0.3,
                0.9);
            if (!triplet.valid || !triplet.creates_target_ion || !triplet.has_recoil_electron) {
                throw std::runtime_error("schema-v4 triplet pair final state invalid");
            }
            require_close(
                triplet.electron_energy_eV + triplet.positron_energy_eV + triplet.recoil_electron_energy_eV,
                3.0e6 - 2.0 * 510998.95,
                1.0e-9,
                "schema-v4 triplet pair energy conservation");
            require_unit_vector(triplet.recoil_dir_x, triplet.recoil_dir_y, triplet.recoil_dir_z, "schema-v4 triplet recoil direction");
            double const ann_mfp = tables.PositronAnnihilationMeanFreePath(1.0e6, 1.0);
            if (ann_mfp <= 0.0) {
                throw std::runtime_error("schema-v4 positron annihilation MFP must be positive");
            }
        } else if (tables.IsRreaMcPicV3PhotonFeedback()) {
            if (!tables.PhotonFeedbackEnabled()) {
                throw std::runtime_error("schema-v3 photon feedback not enabled");
            }
            if (tables.TableSha256s().size() != 23U) {
                throw std::runtime_error("expected twenty-three schema-v3 table SHA256 entries");
            }
            if (tables.TableClass() != "rrea_per_particle_mc_pic_photon_feedback") {
                throw std::runtime_error("unexpected schema-v3 table class");
            }
            double const brems_mfp = tables.ElectronBremsstrahlungMeanFreePath(1.0e6, 1.0);
            if (brems_mfp <= 0.0) {
                throw std::runtime_error("schema-v3 brems MFP must be positive");
            }
            double const legacy_ionization_mfp =
                tables.ElectronIonizationMeanFreePath(1.0e6, 1.0);
            if (legacy_ionization_mfp <= 0.0) {
                throw std::runtime_error("schema-v3 legacy ionization MFP wrapper must be positive");
            }
            double const photon_mfp = tables.PhotonFeedbackMeanFreePath(1.0e6, 1.0);
            if (photon_mfp <= 0.0) {
                throw std::runtime_error("schema-v3 photon MFP must be positive");
            }
            double const photon_energy = tables.SampleBremsstrahlungPhotonEnergy(1.0e6, 0.5);
            if (photon_energy <= 0.0 || photon_energy >= 1.0e6) {
                throw std::runtime_error("schema-v3 brems photon energy outside physical range");
            }
            double const recoil = tables.SampleComptonRecoilEnergy(1.0e6, 0.5);
            if (recoil <= 0.0 || recoil >= 1.0e6) {
                throw std::runtime_error("schema-v3 Compton recoil outside physical range");
            }
            double const pair_share = tables.SamplePairElectronShare(2.0e6, 0.5);
            if (pair_share <= 0.0 || pair_share >= 1.0) {
                throw std::runtime_error("schema-v3 pair share outside physical range");
            }
            double const positron_drag = tables.PositronEffectiveDrag(1.0e6, 1.0);
            if (positron_drag <= 0.0) {
                throw std::runtime_error("schema-v3 positron drag must be positive");
            }
        } else if (tables.IsRreaMcPicV2()) {
            if (tables.TableSha256s().size() != 8U) {
                throw std::runtime_error("expected eight schema-v2 table SHA256 entries");
            }
            if (tables.TableClass() != "rrea_per_particle_mc_pic_no_photon_feedback") {
                throw std::runtime_error("unexpected schema-v2 table class");
            }
            if (tables.WAirEvPerIonPair() <= 0.0) {
                throw std::runtime_error("W_air must be positive");
            }
            require_close(
                tables.ElectronEffectiveDrag(1.0e6, 1.0),
                289000.0,
                1.0e-12,
                "schema-v2 effective drag table point");
            require_close(
                tables.ElectronEffectiveDrag(1.0e6, 0.25),
                72250.0,
                1.0e-12,
                "schema-v2 effective drag density scaling");
            double const secondary =
                tables.SampleMollerSecondaryEnergy(1.0e6, 0.5);
            if (secondary <= 0.0 || secondary >= 1.0e6) {
                throw std::runtime_error("schema-v2 Moller secondary outside physical range");
            }
        } else {
            if (tables.TableSha256s().size() != 5U) {
                throw std::runtime_error("expected five table SHA256 entries");
            }
            require_close(
                tables.ElectronStoppingPower(1.0e6, 1.0),
                5.0e4,
                1.0e-12,
                "electron stopping table point");
            require_close(
                tables.ElectronStoppingPower(1.0e6, 0.25),
                1.25e4,
                1.0e-12,
                "electron stopping density scaling");
            require_close(
                tables.ElectronIonizationMeanFreePath(1.0e6, 0.25),
                40.0,
                1.0e-12,
                "ionization mean free path density scaling");
            double const midpoint = std::sqrt(1.0e5 * 1.0e6);
            double const expected = std::sqrt(3.0e4 * 5.0e4);
            require_close(
                tables.ElectronStoppingPower(midpoint, 1.0),
                expected,
                1.0e-12,
                "electron stopping log-log midpoint");
        }
        std::cout << "gourbin_interaction_tables_smoke passed manifest_sha256="
                  << tables.ManifestSha256() << "\n";
    } catch (std::exception const& exc) {
        std::cerr << "gourbin_interaction_tables_smoke failed: " << exc.what() << "\n";
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
