#include "rrea/RreaInteractionTables.H"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {

constexpr double kElectronRestEv = 510998.95;

template <typename F>
void require_rejected(F&& operation, std::string const& label)
{
    bool rejected = false;
    try {
        operation();
    } catch (std::runtime_error const&) {
        rejected = true;
    }
    if (!rejected) {
        throw std::runtime_error("pair contract accepted mutation: " + label);
    }
}

rrea::RreaPairEmpiricalRecord nuclear_record()
{
    rrea::RreaPairEmpiricalRecord record;
    record.target_Z = 7;
    record.channel = rrea::RreaPhotonChannel::PairNuclear;
    record.primary_energy_eV = 3.0e8;
    record.local_recoil_fraction = 0.5;
    record.lepton_count = 2;
    record.particles[0] = {11, 0.25, 0.6, 0.0, 0.8};
    record.particles[1] = {-11, 0.25, 0.0, 0.8, 0.6};
    record.particles[2] = {0, 0.0, 0.0, 0.0, 0.0};
    return record;
}

rrea::RreaPairEmpiricalRecord triplet_record()
{
    rrea::RreaPairEmpiricalRecord record;
    record.target_Z = 7;
    record.channel = rrea::RreaPhotonChannel::PairTriplet;
    record.primary_energy_eV = 1.0e11;
    record.local_recoil_fraction = 0.1;
    record.lepton_count = 3;
    record.particles[0] = {11, 0.3, 0.6, 0.0, 0.8};
    record.particles[1] = {-11, 0.4, 0.0, 0.8, 0.6};
    record.particles[2] = {11, 0.2, -0.8, 0.0, 0.6};
    return record;
}

// Pins the builder's fraction -> energy mapping against this test's own
// record literals.  The producer already aborts on negative energies and on
// its 64-epsilon closure, so restating those here could never fail; a wrong
// share, a swapped lepton, or a lost recoil fraction fails these instead.
void require_state_closure(
    rrea::RreaPairFinalState const& state,
    rrea::RreaPairEmpiricalRecord const& record,
    double photon_energy_eV)
{
    if (!state.valid) {
        throw std::runtime_error("pair sampler returned an invalid state");
    }
    double const available = photon_energy_eV - 2.0 * kElectronRestEv;
    auto require_share =
        [&](double actual, double fraction, char const* label) {
            double const expected = fraction * available;
            double const tolerance =
                1.0e-12 * std::max(1.0, std::abs(expected));
            if (std::abs(actual - expected) > tolerance) {
                throw std::runtime_error(
                    std::string("pair final state broke the record share: ")
                    + label);
            }
        };
    require_share(
        state.electron_energy_eV, record.particles[0].kinetic_fraction,
        "electron");
    require_share(
        state.positron_energy_eV, record.particles[1].kinetic_fraction,
        "positron");
    require_share(
        state.recoil_electron_energy_eV, record.particles[2].kinetic_fraction,
        "recoil");
    require_share(
        state.local_deposit_energy_eV, record.local_recoil_fraction,
        "local deposit");
}

double dot(
    double ax, double ay, double az,
    double bx, double by, double bz)
{
    return ax * bx + ay * by + az * bz;
}

}  // namespace

int main()
{
    try {
        std::array<std::uint32_t, 3> reserved{{0U, 0U, 0U}};
        auto valid = nuclear_record();
        rrea::ValidateRreaPairEmpiricalRecordContract(
            valid, valid.channel, valid.primary_energy_eV, 1U, reserved);

        double const epsilon = std::numeric_limits<double>::epsilon();
        auto closure_64 = valid;
        closure_64.particles[1].kinetic_fraction = 0.25 + 64.0 * epsilon;
        rrea::ValidateRreaPairEmpiricalRecordContract(
            closure_64, closure_64.channel, closure_64.primary_energy_eV, 3U, reserved);
        auto closure_65 = valid;
        closure_65.particles[1].kinetic_fraction = 0.25 + 65.0 * epsilon;
        require_rejected(
            [&] {
                rrea::ValidateRreaPairEmpiricalRecordContract(
                    closure_65, closure_65.channel, closure_65.primary_energy_eV, 3U,
                    reserved);
            },
            "65-epsilon fraction closure");
        require_rejected(
            [&] {
                rrea::ValidateRreaPairEmpiricalRecordContract(
                    valid, valid.channel, valid.primary_energy_eV, 1U | 4U, reserved);
            },
            "unknown flag bit");
        auto bad_reserved = reserved;
        bad_reserved[1] = 9U;
        require_rejected(
            [&] {
                rrea::ValidateRreaPairEmpiricalRecordContract(
                    valid, valid.channel, valid.primary_energy_eV, 1U, bad_reserved);
            },
            "nonzero reserved word");
        auto bad_unused = valid;
        bad_unused.particles[2].dir_z = 1.0;
        require_rejected(
            [&] {
                rrea::ValidateRreaPairEmpiricalRecordContract(
                    bad_unused, bad_unused.channel, bad_unused.primary_energy_eV, 1U,
                    reserved);
            },
            "nonzero unused-slot direction");
        auto bad_target = valid;
        bad_target.target_Z = 5;
        require_rejected(
            [&] {
                rrea::ValidateRreaPairEmpiricalRecordContract(
                    bad_target, bad_target.channel, bad_target.primary_energy_eV, 1U,
                    reserved);
            },
            "non-air target element");

        double const nuclear_threshold = 2.0 * kElectronRestEv;
        double const triplet_threshold = 4.0 * kElectronRestEv;
        if (rrea::RreaPairChannelHasPhaseSpace(
                nuclear_threshold, rrea::RreaPhotonChannel::PairNuclear)
            || rrea::RreaPairChannelHasPhaseSpace(
                triplet_threshold, rrea::RreaPhotonChannel::PairTriplet)
            || !rrea::RreaPairChannelHasPhaseSpace(
                std::nextafter(nuclear_threshold, std::numeric_limits<double>::infinity()),
                rrea::RreaPhotonChannel::PairNuclear)
            || !rrea::RreaPairChannelHasPhaseSpace(
                std::nextafter(triplet_threshold, std::numeric_limits<double>::infinity()),
                rrea::RreaPhotonChannel::PairTriplet)) {
            throw std::runtime_error("pair exact-threshold phase-space contract failed");
        }
        auto threshold_state = rrea::BuildRreaPairEmpiricalFinalState(
            valid, nuclear_threshold, rrea::RreaPhotonChannel::PairNuclear, 0.0);
        if (threshold_state.valid) {
            throw std::runtime_error("exact threshold sampled an empirical record");
        }
        double const just_above_nuclear = std::nextafter(
            nuclear_threshold, std::numeric_limits<double>::infinity());
        auto just_above_state = rrea::BuildRreaPairEmpiricalFinalState(
            valid, just_above_nuclear, rrea::RreaPhotonChannel::PairNuclear, 0.0);
        require_state_closure(just_above_state, valid, just_above_nuclear);

        auto endpoint = rrea::BuildRreaPairEmpiricalFinalState(
            valid, 1.0e11, rrea::RreaPhotonChannel::PairNuclear, 0.25);
        require_state_closure(endpoint, valid, 1.0e11);

        auto triplet = triplet_record();
        rrea::ValidateRreaPairEmpiricalRecordContract(
            triplet, triplet.channel, triplet.primary_energy_eV, 1U, reserved);
        auto unrotated = rrea::BuildRreaPairEmpiricalFinalState(
            triplet, 1.0e11, rrea::RreaPhotonChannel::PairTriplet, 0.0);
        auto rotated = rrea::BuildRreaPairEmpiricalFinalState(
            triplet, 1.0e11, rrea::RreaPhotonChannel::PairTriplet, 0.371);
        require_state_closure(unrotated, triplet, 1.0e11);
        require_state_closure(rotated, triplet, 1.0e11);
        if (!rotated.creates_target_ion || !rotated.has_recoil_electron) {
            throw std::runtime_error("triplet endpoint omitted recoil electron/target ion");
        }
        std::array<double, 3> before{{
            dot(unrotated.electron_dir_x, unrotated.electron_dir_y, unrotated.electron_dir_z,
                unrotated.positron_dir_x, unrotated.positron_dir_y, unrotated.positron_dir_z),
            dot(unrotated.electron_dir_x, unrotated.electron_dir_y, unrotated.electron_dir_z,
                unrotated.recoil_dir_x, unrotated.recoil_dir_y, unrotated.recoil_dir_z),
            dot(unrotated.positron_dir_x, unrotated.positron_dir_y, unrotated.positron_dir_z,
                unrotated.recoil_dir_x, unrotated.recoil_dir_y, unrotated.recoil_dir_z),
        }};
        std::array<double, 3> after{{
            dot(rotated.electron_dir_x, rotated.electron_dir_y, rotated.electron_dir_z,
                rotated.positron_dir_x, rotated.positron_dir_y, rotated.positron_dir_z),
            dot(rotated.electron_dir_x, rotated.electron_dir_y, rotated.electron_dir_z,
                rotated.recoil_dir_x, rotated.recoil_dir_y, rotated.recoil_dir_z),
            dot(rotated.positron_dir_x, rotated.positron_dir_y, rotated.positron_dir_z,
                rotated.recoil_dir_x, rotated.recoil_dir_y, rotated.recoil_dir_z),
        }};
        for (std::size_t index = 0; index < before.size(); ++index) {
            if (std::abs(before[index] - after[index]) > 64.0 * epsilon) {
                throw std::runtime_error("common azimuth rotation changed pairwise dot product");
            }
        }
        std::cout << "rrea_pair_empirical_contract_smoke passed\n";
    } catch (std::exception const& exc) {
        std::cerr << "rrea_pair_empirical_contract_smoke failed: " << exc.what() << "\n";
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
