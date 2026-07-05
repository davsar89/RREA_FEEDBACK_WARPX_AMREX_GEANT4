#include "rrea/RreaInteractionTables.H"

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
        std::cerr << "usage: rrea_interaction_tables_smoke <manifest.json>\n";
        return EXIT_FAILURE;
    }
    try {
        rrea::RreaInteractionTables tables;
        tables.Load(argv[1]);
        if (!tables.Loaded()) {
            throw std::runtime_error("tables did not report loaded");
        }
        if (tables.ManifestSha256().empty()) {
            throw std::runtime_error("manifest SHA256 is empty");
        }
        // Schema-5 Goudsmit-Saunderson elastic + positron brems load test.
        if (std::abs(tables.ElectronCollisionLossScale() - 1.0) > 1.0e-12
            || std::abs(tables.ElectronScatteringThetaScale() - 1.0) > 1.0e-12) {
            throw std::runtime_error("schema-5 transport scales must be physical 1.0");
        }
        double const lam_e = tables.ElasticMeanFreePath(false, 1.0e6, 1.0);
        double const lam_p = tables.ElasticMeanFreePath(true, 1.0e6, 1.0);
        double const eta = tables.ScreeningEta(false, 1.0e6);
        if (!(lam_e > 0.0 && lam_p > 0.0 && eta > 0.0 && eta < 1.0)) {
            throw std::runtime_error("schema-5 GS elastic MFP/eta not sane");
        }
        double const c_lo = tables.SampleGsCosTheta(false, 1.0e6, 100.0, 0.01);
        double const c_hi = tables.SampleGsCosTheta(false, 1.0e6, 100.0, 0.99);
        if (!(c_hi >= c_lo && c_hi <= 1.0 && c_lo >= -1.0)) {
            throw std::runtime_error("schema-5 GS angle CDF not monotone in u");
        }
        double const c_ss = tables.SampleSingleElasticCosTheta(false, 1.0e6, 0.5);
        if (!(c_ss >= -1.0 && c_ss <= 1.0)) {
            throw std::runtime_error("schema-5 single-scatter cos out of range");
        }
        double const pk_lo = tables.SamplePositronBremsstrahlungPhotonEnergy(1.0e7, 0.1);
        double const pk_hi = tables.SamplePositronBremsstrahlungPhotonEnergy(1.0e7, 0.9);
        if (!(pk_hi >= pk_lo && pk_lo > 0.0)) {
            throw std::runtime_error("schema-5 positron brems CDF not increasing");
        }
        if (tables.TableSha256s().size() < 30U) {
            throw std::runtime_error("schema-5 loader table SHA256 count too small");
        }
        // triplet_spectator_recoil_fix (photon review 2026-07): the pair final
        // state must close the kinetic ledger at E_gamma - 2*m_e*c^2 for BOTH
        // pair channels, and the triplet atomic recoil must be a soft spectator
        // (~0 kinetic), not the former systematic +m_e*c^2 artifact.
        {
            double const me_c2 = 510998.95;
            for (double e_gamma : {5.0e6, 2.0e7, 1.0e8}) {
                for (double u : {0.25, 0.5, 0.9}) {
                    for (bool triplet : {false, true}) {
                        auto const channel = triplet
                            ? rrea::RreaPhotonChannel::PairTriplet
                            : rrea::RreaPhotonChannel::PairNuclear;
                        auto const state = tables.SamplePairFinalState(
                            e_gamma, channel, u, 0.3, 0.7, 0.6, 0.4);
                        if (!state.valid) {
                            throw std::runtime_error("pair final state invalid above threshold");
                        }
                        double const kinetic_sum = state.electron_energy_eV
                            + state.positron_energy_eV
                            + state.recoil_electron_energy_eV
                            + state.local_deposit_energy_eV;
                        require_close(
                            kinetic_sum, e_gamma - 2.0 * me_c2, 1.0e-9,
                            triplet ? "triplet pair kinetic closure"
                                    : "nuclear pair kinetic closure");
                        if (triplet && state.recoil_electron_energy_eV > 1.0) {
                            throw std::runtime_error(
                                "triplet recoil electron is not a soft spectator: "
                                + std::to_string(state.recoil_electron_energy_eV) + " eV");
                        }
                    }
                }
            }
        }
        // MinTableValueInRange (startup tau guard helper): the photon MFP
        // minimum over the transported window must be positive and no larger
        // than the value at the 1 keV production cutoff.
        {
            double min_mfp = 0.0;
            if (!tables.MinTableValueInRange(
                    "photon_interaction_mfp_air", 1.0e3, 1.0e11, min_mfp)) {
                throw std::runtime_error("MinTableValueInRange failed for photon MFP");
            }
            double const mfp_at_cutoff = tables.PhotonFeedbackMeanFreePath(1.0e3, 1.0);
            if (!(min_mfp > 0.0 && min_mfp <= mfp_at_cutoff * (1.0 + 1.0e-12))) {
                throw std::runtime_error("photon MFP window minimum not sane");
            }
        }
        std::cout << "rrea_interaction_tables_smoke passed manifest_sha256="
                  << tables.ManifestSha256() << "\n";
    } catch (std::exception const& exc) {
        std::cerr << "rrea_interaction_tables_smoke failed: " << exc.what() << "\n";
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
