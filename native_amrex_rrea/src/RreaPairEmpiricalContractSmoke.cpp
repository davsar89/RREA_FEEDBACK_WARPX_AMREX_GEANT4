#include "rrea/RreaInteractionTables.H"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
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

std::string replace_once(
    std::string value, std::string const& needle, std::string const& replacement)
{
    std::size_t const pos = value.find(needle);
    if (pos == std::string::npos) {
        throw std::runtime_error("test fixture mutation token is missing: " + needle);
    }
    value.replace(pos, needle.size(), replacement);
    return value;
}

std::string valid_schema2_index(
    std::string const& binary_sha256,
    std::string const& payload_sha256)
{
    // Canonical decimal-literal threshold nodes (NOT 2*me/1e6 -- that
    // division rounds one ulp high); must match kPair*NodesMeV in
    // RreaInteractionTables.cpp and the table builder's node lists.
    constexpr std::array<double, 19> nuclear_nodes{{
        1.0219979,
        1.025, 1.03, 1.05, 1.1, 1.2, 1.5, 2.0, 3.0, 5.0,
        10.0, 30.0, 100.0, 300.0, 1.0e3, 3.0e3, 1.0e4, 3.0e4, 1.0e5}};
    constexpr std::array<double, 16> triplet_nodes{{
        2.0439958,
        2.05, 2.1, 2.2, 2.5, 3.0, 5.0, 10.0, 30.0, 100.0,
        300.0, 1.0e3, 3.0e3, 1.0e4, 3.0e4, 1.0e5}};
    constexpr std::uint64_t records_per_split = 4096U;
    constexpr std::uint64_t record_count = 270336U;

    std::ostringstream json;
    json << std::setprecision(17);
    json << '{'
         << "\"schema_version\":2,"
         << "\"binary_magic\":\"RREAPAIR\","
         << "\"binary_version\":1,"
         << "\"endian\":\"little\","
         << "\"endian_marker\":16909060,"
         << "\"header_bytes\":64,"
         << "\"record_bytes\":144,"
         << "\"record_count\":" << record_count << ','
         << "\"binary_sha256\":\"" << binary_sha256 << "\","
         << "\"payload_sha256\":\"" << payload_sha256 << "\","
         << "\"training_records_per_node\":4096,"
         << "\"holdout_records_per_node\":4096,"
         << "\"threshold_policy\":\"analytic zero-phase-space endpoint; no empirical record\","
         << "\"sampling_mode\":\"pair_conditional\","
         << "\"promotion_eligible\":true,"
         << "\"target_z_resolved_records\":" << record_count << ','
         << "\"target_z_unresolved_records\":0,";

    auto append_nodes = [&](char const* key, auto const& nodes) {
        json << '\"' << key << "\":[";
        for (std::size_t i = 0; i < nodes.size(); ++i) {
            json << (i == 0U ? "" : ",") << nodes[i];
        }
        json << "],";
    };
    append_nodes("nuclear_nodes_MeV", nuclear_nodes);
    append_nodes("triplet_nodes_MeV", triplet_nodes);

    json << "\"final_state_models\":{"
         << "\"nuclear\":\"option4_G4BetheHeitler5DModel_conversion_type_1\","
         << "\"triplet\":\"option4_G4BetheHeitler5DModel_conversion_type_2_extension\"},"
         << "\"rate_authorities\":{"
         << "\"nuclear\":\"canonical-air number density times option4 G4GammaConversion/"
            "G4BetheHeitler5DModel total per-atom cross section minus "
            "G4BoldyshevTripletModel per-atom cross section\","
         << "\"triplet\":\"canonical-air number density times G4BoldyshevTripletModel "
            "per-atom cross section with G4EMLOW7.13 livermore/tripdata\"},"
         << "\"source_energy_contract\":{\"contract\":\"present\"},"
         << "\"source_energy_audit\":{\"event_count\":" << record_count << "},"
         << "\"target_selector_contract\":{"
         << "\"schema_version\":1,"
         << "\"policy\":\"channel_specific_external_target_z_v1\","
         << "\"atomic_numbers_in_canonical_air_order\":[6,7,8,18],"
         << "\"rate_authorities\":{"
         << "\"nuclear\":\"canonical-air number density times max(option4 per-atom total "
            "conversion cross section - G4BoldyshevTripletModel per-atom cross section, 0)\","
         << "\"triplet\":\"canonical-air number density times G4BoldyshevTripletModel "
            "per-atom cross section\"},"
         << "\"probability_definition\":\"normalize the four channel-specific C/N/O/Ar "
            "rate weights once per energy/topology task, then draw one target with G4UniformRand\","
         << "\"forced_target_validation\":\"single_element_couple_then_GetCurrentElement_Z_match_v1\","
         << "\"rng\":\"HepJamesRandom_seed_reset_target_draw_then_BH5D_v1\","
         << "\"statistics\":\"per_task_abs_count_le_max_10_6sigma_0p5pct_v1\","
         << "\"statistics_tolerance_definition\":\"for every task and Z, abs(observed - N*p) "
            "<= max(10, 6*sqrt(N*p*(1-p)), 0.005*N)\","
         << "\"rejected_legacy_policy\":\"drawing target Z from the unsplit option4 total-conversion "
            "rate for both conditional channels\"},"
         << "\"source_inputs\":[{\"path\":\"campaign.csv\",\"sha256\":\""
         << std::string(64U, 'c') << "\"}],"
         << "\"target_selector_audits\":[{\"passed\":true}],"
         << "\"blocks\":[";

    bool first_block = true;
    std::uint64_t record_offset = 0U;
    auto append_blocks = [&](auto const& nodes, char const* channel, int channel_code) {
        for (std::size_t i = 1U; i < nodes.size(); ++i) {
            for (char const* split : {"training", "holdout"}) {
                json << (first_block ? "" : ",") << '{'
                     << "\"byte_offset\":" << (64U + record_offset * 144U) << ','
                     << "\"channel\":\"" << channel << "\","
                     << "\"channel_code\":" << channel_code << ','
                     << "\"count\":" << records_per_split << ','
                     << "\"primary_energy_eV\":" << nodes[i] * 1.0e6 << ','
                     << "\"record_offset\":" << record_offset << ','
                     << "\"split\":\"" << split << "\"}";
                first_block = false;
                record_offset += records_per_split;
            }
        }
    };
    append_blocks(nuclear_nodes, "nuclear", 1);
    append_blocks(triplet_nodes, "triplet", 2);
    json << "]}";
    if (record_offset != record_count) {
        throw std::runtime_error("schema-2 test fixture record-count mismatch");
    }
    return json.str();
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

        std::string const binary_sha256(64U, 'a');
        std::string const payload_sha256(64U, 'b');
        std::string const schema2_index =
            valid_schema2_index(binary_sha256, payload_sha256);
        rrea::ValidateRreaPairEmpiricalIndexContract(
            schema2_index, 270336U, binary_sha256, payload_sha256);
        require_rejected(
            [&] {
                rrea::ValidateRreaPairEmpiricalIndexContract(
                    replace_once(
                        schema2_index, "\"schema_version\":2",
                        "\"schema_version\":1"),
                    270336U, binary_sha256, payload_sha256);
            },
            "obsolete schema-1 pair index");
        require_rejected(
            [&] {
                rrea::ValidateRreaPairEmpiricalIndexContract(
                    replace_once(
                        schema2_index,
                        "channel_specific_external_target_z_v1",
                        "obsolete_unsplit_target_z"),
                    270336U, binary_sha256, payload_sha256);
            },
            "obsolete target-selector policy");
        require_rejected(
            [&] {
                rrea::ValidateRreaPairEmpiricalIndexContract(
                    replace_once(
                        schema2_index,
                        "\"holdout_records_per_node\":4096",
                        "\"holdout_records_per_node\":4095"),
                    270336U, binary_sha256, payload_sha256);
            },
            "short holdout contract");
        std::ostringstream threshold_token;
        std::ostringstream threshold_next_token;
        double const nuclear_threshold_MeV = 1.0219979;
        threshold_token << std::setprecision(17) << nuclear_threshold_MeV;
        threshold_next_token << std::setprecision(17)
                             << std::nextafter(
                                    nuclear_threshold_MeV,
                                    std::numeric_limits<double>::infinity());
        require_rejected(
            [&] {
                rrea::ValidateRreaPairEmpiricalIndexContract(
                    replace_once(
                        schema2_index, threshold_token.str(),
                        threshold_next_token.str()),
                    270336U, binary_sha256, payload_sha256);
            },
            "one-ULP nuclear node mutation");
        require_rejected(
            [&] {
                rrea::ValidateRreaPairEmpiricalIndexContract(
                    replace_once(
                        schema2_index,
                        "\"promotion_eligible\":true",
                        "\"promotion_eligible\":false"),
                    270336U, binary_sha256, payload_sha256);
            },
            "non-promotable index");
        require_rejected(
            [&] {
                rrea::ValidateRreaPairEmpiricalIndexContract(
                    schema2_index, 270336U, std::string(64U, 'd'), payload_sha256);
            },
            "binary hash mismatch");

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
