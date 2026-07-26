#include "RreaParticleInteraction.H"

#include "rrea/RreaTransportPath.H"

#include <array>
#include <cmath>
#include <cstdint>
#include <deque>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {

using namespace rrea::warpx;

constexpr amrex::Real kCutoffEv = amrex::Real(1000.0);

void require(bool condition, char const* message)
{
    if (!condition) {
        throw std::runtime_error(message);
    }
}

void require_close(
    amrex::Real actual,
    amrex::Real expected,
    amrex::Real tolerance,
    char const* message)
{
    if (std::abs(actual - expected) > tolerance) {
        throw std::runtime_error(message);
    }
}

[[nodiscard]] amrex::Real draw_for_optical_depth(amrex::Real tau)
{
    return amrex::Real(1.0) - std::exp(-tau);
}

[[nodiscard]] RreaSecondaryParticle particle(
    RreaSecondarySpecies species,
    amrex::Real x_m,
    amrex::Real y_m,
    amrex::Real z_m,
    amrex::Real energy_eV,
    amrex::Real birth_elapsed_fraction = amrex::Real(1.0))
{
    RreaSecondaryParticle result;
    result.species = species;
    result.x_m = x_m;
    result.y_m = y_m;
    result.z_m = z_m;
    result.dir_z = amrex::Real(1.0);
    result.weight = amrex::Real(1.0);
    result.kinetic_or_photon_energy_eV = energy_eV;
    result.birth_elapsed_step_fraction = birth_elapsed_fraction;
    return result;
}

void set_detailed_closure(
    RreaSecondaryGroup& group,
    amrex::Real before_eV,
    amrex::Real after_eV,
    amrex::Real local_eV = amrex::Real(0.0),
    amrex::Real escaped_eV = amrex::Real(0.0))
{
    group.conservation.mode = RreaConservationClosureMode::Detailed;
    group.conservation.parent_weight = amrex::Real(1.0);
    group.conservation.parent_energy_before_eV = before_eV;
    group.conservation.parent_energy_after_eV = after_eV;
    group.conservation.parent_survives = !group.remove_parent;
    group.conservation.local_recoil_binding_subcutoff_energy_eV = local_eV;
    group.conservation.escaped_energy_eV = escaped_eV;
}

void append_material_source(
    RreaSecondaryGroup& group,
    RreaMaterialSourceKind kind,
    amrex::Real r_m,
    amrex::Real z_m,
    amrex::Real secondary_energy_eV = amrex::Real(0.0),
    amrex::Real energy_loss_eV = amrex::Real(0.0))
{
    RreaMaterialSource source;
    source.kind = kind;
    source.r_m = r_m;
    source.z_m = z_m;
    source.event_weight = amrex::Real(1.0);
    source.secondary_energy_eV = secondary_energy_eV;
    source.energy_loss_eV = energy_loss_eV;
    group.material_sources.push_back(source);

    RreaLedgerEntry op;
    op.lev = 0;
    op.a[0] = r_m;
    op.a[1] = z_m;
    op.a[2] = amrex::Real(1.0);
    if (kind == RreaMaterialSourceKind::IonizationEvent) {
        op.kind = RreaLedgerOpKind::AccumulateIonizationEvent;
        op.a[3] = secondary_energy_eV;
        op.a[4] = energy_loss_eV;
    } else if (kind == RreaMaterialSourceKind::LowEnergyElectron) {
        op.kind = RreaLedgerOpKind::AccumulateLowEnergyElectron;
        op.a[3] = energy_loss_eV;
    } else {
        op.kind = RreaLedgerOpKind::AccumulatePositiveIonSourceOnly;
        op.a[3] = energy_loss_eV;
    }
    group.ledger_entries.push_back(op);
}

void require_group_valid(RreaSecondaryGroup const& group, char const* message)
{
    auto const conservation =
        RreaValidateSecondaryGroupConservation(group, kCutoffEv);
    require(
        conservation.required && conservation.present
            && conservation.finite && conservation.valid,
        message);
    for (auto const& source : group.material_sources) {
        std::size_t matches = 0;
        for (auto const& op : group.ledger_entries) {
            matches += RreaMaterialSourceMatchesLedgerEntry(source, op) ? 1U : 0U;
        }
        require(matches == 1U, "material source was not represented exactly once in ledger");
    }
}

struct Population {
    std::array<std::uint64_t, 3> count{};
};

[[nodiscard]] std::size_t species_index(RreaSecondarySpecies species)
{
    switch (species) {
    case RreaSecondarySpecies::Electron: return 0U;
    case RreaSecondarySpecies::Photon: return 1U;
    case RreaSecondarySpecies::Positron: return 2U;
    }
    throw std::runtime_error("unknown species in work-graph smoke");
}

void commit_native_group(Population& population, RreaSecondaryGroup const& group)
{
    if (RreaSecondaryGroupRemovesNativeParent(group)) {
        auto const index = species_index(group.parent_species);
        require(population.count[index] > 0U, "fixture removed an absent native parent");
        --population.count[index];
    }
    for (auto const& product : group.particles) {
        ++population.count[species_index(product.species)];
    }
}

[[nodiscard]] amrex::Real constant_rate_event_fraction(
    amrex::Real begin_fraction,
    amrex::Real end_fraction,
    amrex::Real rate_per_fraction,
    amrex::Real sampled_tau,
    int open_channel,
    RreaSecondarySpecies species,
    std::uint64_t event_ordinal)
{
    std::array<amrex::Real, 3> tau{};
    tau[static_cast<std::size_t>(open_channel)] =
        rate_per_fraction * (end_fraction - begin_fraction);
    auto const hazard = RreaResolveRemainingSegmentHazard(
        tau,
        3,
        begin_fraction,
        end_fraction,
        draw_for_optical_depth(sampled_tau),
        amrex::Real(0.5),
        [&](amrex::Real optical_depth) {
            return begin_fraction + optical_depth / rate_per_fraction;
        });
    require(hazard.selection.valid && hazard.selection.event
            && hazard.selection.channel == open_channel,
        "deterministic competing hazard did not select the requested event");
    auto const rng_index = RreaTryLiveHazardRngIndex(
        species, 0U, event_ordinal);
    require(rng_index.valid, "live repeated-hazard RNG index was invalid");
    require(hazard.segments.valid
            && hazard.segments.before_end_fraction
                == hazard.segments.after_begin_fraction,
        "event split left a gap or overlap");
    return hazard.event_fraction;
}

void exercise_shared_remaining_segment_hazard_core()
{
    int locator_calls = 0;
    auto const photon = RreaResolveRemainingSegmentHazard(
        {amrex::Real(4.0), amrex::Real(0.0), amrex::Real(0.0)},
        1,
        amrex::Real(0.25),
        amrex::Real(0.75),
        draw_for_optical_depth(amrex::Real(1.0)),
        amrex::Real(0.0),
        [&](amrex::Real optical_depth) {
            ++locator_calls;
            return amrex::Real(0.25) + optical_depth / amrex::Real(4.0);
        });
    require(photon.selection.valid && photon.selection.event
            && photon.selection.channel == 0 && photon.segments.valid,
        "shared single-channel photon hazard did not resolve");
    require_close(photon.event_fraction, amrex::Real(0.5),
        amrex::Real(2.0e-14),
        "shared photon hazard changed the exponential event depth");

    auto const positron = RreaResolveRemainingSegmentHazard(
        {amrex::Real(1.0), amrex::Real(2.0), amrex::Real(3.0)},
        3,
        amrex::Real(0.0),
        amrex::Real(1.0),
        draw_for_optical_depth(amrex::Real(1.5)),
        amrex::Real(0.9),
        [&](amrex::Real optical_depth) {
            ++locator_calls;
            return optical_depth / amrex::Real(6.0);
        });
    require(positron.selection.valid && positron.selection.event
            && positron.selection.channel == 2 && positron.segments.valid,
        "shared three-channel charged hazard selected the wrong policy channel");
    require_close(positron.event_fraction, amrex::Real(0.25),
        amrex::Real(2.0e-14),
        "shared charged hazard changed the exponential event depth");

    auto const no_event = RreaResolveRemainingSegmentHazard(
        {amrex::Real(0.8), amrex::Real(0.0), amrex::Real(0.0)},
        1,
        amrex::Real(0.0),
        amrex::Real(1.0),
        draw_for_optical_depth(amrex::Real(1.0)),
        amrex::Real(0.0),
        [&](amrex::Real) {
            ++locator_calls;
            return amrex::Real(0.5);
        });
    require(no_event.selection.valid && !no_event.selection.event
            && !no_event.segments.valid && locator_calls == 2,
        "shared no-event remainder invoked event placement");
}

void exercise_two_live_parent_events()
{
    Population population{{1U, 0U, 0U}};
    amrex::Real kinetic_energy_eV = amrex::Real(5.0e6);
    amrex::Real brems_created_eV = amrex::Real(0.0);
    amrex::Real begin_fraction = amrex::Real(0.0);
    std::array<amrex::Real, 2> const rates{
        amrex::Real(10.0), amrex::Real(5.0)};
    std::array<amrex::Real, 2> const photon_energy_eV{
        amrex::Real(0.75e6), amrex::Real(0.5e6)};
    std::array<amrex::Real, 2> event_fraction{};

    for (std::uint64_t ordinal = 0; ordinal < 2U; ++ordinal) {
        event_fraction[ordinal] = constant_rate_event_fraction(
            begin_fraction,
            amrex::Real(1.0),
            rates[ordinal],
            amrex::Real(2.0),
            1,
            RreaSecondarySpecies::Electron,
            ordinal);
        amrex::Real const before_drag_eV = kinetic_energy_eV;
        auto const limit = RreaLimitContinuousSegmentAtCutoff(
            begin_fraction,
            event_fraction[ordinal],
            kinetic_energy_eV,
            kCutoffEv,
            [&](amrex::Real end_fraction) {
                return amrex::Real(0.1e6)
                    * (end_fraction - begin_fraction);
            });
        require(limit.valid && !limit.reaches_cutoff,
            "live repeated-event fixture stopped before an event");
        amrex::Real const drag_eV = amrex::Real(0.1e6)
            * (event_fraction[ordinal] - begin_fraction);
        kinetic_energy_eV -= drag_eV;
        require(kinetic_energy_eV < before_drag_eV,
            "live repeated-event fixture omitted pre-event drag");

        RreaSecondaryGroup brems;
        brems.parent_key = 17U;
        brems.parent_species = RreaSecondarySpecies::Electron;
        brems.process = RreaSecondaryProcess::Bremsstrahlung;
        brems.particles.push_back(particle(
            RreaSecondarySpecies::Photon,
            amrex::Real(0.0),
            amrex::Real(0.0),
            event_fraction[ordinal],
            photon_energy_eV[ordinal],
            event_fraction[ordinal]));
        amrex::Real const before_event_eV = kinetic_energy_eV;
        kinetic_energy_eV -= photon_energy_eV[ordinal];
        set_detailed_closure(brems, before_event_eV, kinetic_energy_eV);
        require_group_valid(brems, "live repeated brems group did not conserve");
        commit_native_group(population, brems);
        brems_created_eV += photon_energy_eV[ordinal];
        begin_fraction = event_fraction[ordinal];
    }

    require_close(event_fraction[0], amrex::Real(0.2), amrex::Real(2.0e-14),
        "first live event was not placed at its sampled depth");
    require_close(event_fraction[1], amrex::Real(0.6), amrex::Real(2.0e-14),
        "second live event did not use the remaining segment");
    auto const first_rng = RreaTryLiveHazardRngIndex(
        RreaSecondarySpecies::Electron, 0U, 0U);
    auto const second_rng = RreaTryLiveHazardRngIndex(
        RreaSecondarySpecies::Electron, 0U, 1U);
    require(first_rng.valid && second_rng.valid
            && first_rng.value == 0U && second_rng.value != first_rng.value,
        "live continuation RNG stream aliased the historical first event");

    auto const no_event = RreaSelectCompetingHazard(
        {amrex::Real(0.0), amrex::Real(0.8), amrex::Real(0.0)},
        2,
        draw_for_optical_depth(amrex::Real(1.0)),
        amrex::Real(0.5));
    require(no_event.valid && !no_event.event,
        "live repeated-event fixture did not terminate on no-event remainder");

    require(population.count == std::array<std::uint64_t, 3>{1U, 2U, 0U},
        "two-event live chain produced the wrong final population");
    RreaPhotonLedgerFlows photon_ledger;
    photon_ledger.brems_created_eV = brems_created_eV;
    photon_ledger.alive_eV = brems_created_eV;
    require_close(photon_ledger.ResidualEv(), amrex::Real(0.0), amrex::Real(0.0),
        "two-event live photon ledger did not close");
}

void exercise_compton_continuation_then_second_event()
{
    Population population{{0U, 1U, 0U}};
    auto const first_path = rrea::ClipRzTransportPath(
        amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0),
        amrex::Real(0.0), amrex::Real(0.0), amrex::Real(1.0),
        amrex::Real(0.0), amrex::Real(2.0),
        amrex::Real(0.0), amrex::Real(2.0), false);
    amrex::Real const first_fraction = constant_rate_event_fraction(
        amrex::Real(0.0), amrex::Real(1.0), amrex::Real(4.0),
        amrex::Real(1.0), 0, RreaSecondarySpecies::Photon, 0U);
    amrex::Real first_x = amrex::Real(0.0);
    amrex::Real first_y = amrex::Real(0.0);
    amrex::Real first_z = amrex::Real(0.0);
    first_path.PointAtFullPathFraction(
        first_fraction, first_x, first_y, first_z);
    amrex::Real const used_distance_m = first_path.full_length_m
        * (first_fraction - first_path.in_domain_begin_fraction);
    amrex::Real const remaining_m = first_path.full_length_m - used_distance_m;

    RreaSecondaryGroup compton;
    compton.parent_key = 23U;
    compton.parent_species = RreaSecondarySpecies::Photon;
    compton.process = RreaSecondaryProcess::Compton;
    compton.particles.push_back(particle(
        RreaSecondarySpecies::Electron,
        first_x, first_y, first_z, amrex::Real(0.5e6), first_fraction));
    append_material_source(
        compton,
        RreaMaterialSourceKind::IonizationEvent,
        std::hypot(first_x, first_y),
        first_z,
        amrex::Real(0.5e6));
    set_detailed_closure(
        compton, amrex::Real(2.0e6), amrex::Real(1.5e6));
    require_group_valid(compton, "surviving Compton group did not conserve");
    commit_native_group(population, compton);

    amrex::Real const radial_direction = amrex::Real(0.6);
    amrex::Real const axial_direction = amrex::Real(0.8);
    auto const continuation = rrea::ClipRzTransportPath(
        std::hypot(first_x, first_y),
        amrex::Real(0.0),
        first_z,
        std::hypot(first_x, first_y) + remaining_m * radial_direction,
        amrex::Real(0.0),
        first_z + remaining_m * axial_direction,
        amrex::Real(0.0), amrex::Real(2.0),
        amrex::Real(0.0), amrex::Real(2.0), false);
    require_close(continuation.full_length_m, remaining_m, amrex::Real(2.0e-14),
        "Compton continuation did not preserve unused path length");
    amrex::Real const second_fraction = constant_rate_event_fraction(
        amrex::Real(0.0), amrex::Real(1.0), amrex::Real(2.0),
        amrex::Real(1.0), 1, RreaSecondarySpecies::Photon, 1U);
    amrex::Real second_x = amrex::Real(0.0);
    amrex::Real second_y = amrex::Real(0.0);
    amrex::Real second_z = amrex::Real(0.0);
    continuation.PointAtFullPathFraction(
        second_fraction, second_x, second_y, second_z);
    require(second_z > first_z,
        "second photon event was not placed on the continued chord");

    RreaSecondaryGroup photoelectric;
    photoelectric.parent_key = 23U;
    photoelectric.parent_species = RreaSecondarySpecies::Photon;
    photoelectric.process = RreaSecondaryProcess::Photoelectric;
    photoelectric.remove_parent = true;
    photoelectric.particles.push_back(particle(
        RreaSecondarySpecies::Electron,
        second_x, second_y, second_z, amrex::Real(1.4e6)));
    append_material_source(
        photoelectric,
        RreaMaterialSourceKind::IonizationEvent,
        std::hypot(second_x, second_y),
        second_z,
        amrex::Real(1.4e6));
    set_detailed_closure(
        photoelectric,
        amrex::Real(1.5e6),
        amrex::Real(0.0),
        amrex::Real(0.1e6));
    require_group_valid(photoelectric,
        "second-event photoelectric group did not conserve");
    commit_native_group(population, photoelectric);

    require(population.count == std::array<std::uint64_t, 3>{2U, 0U, 0U},
        "Compton continuation chain produced the wrong final population");
    RreaPhotonLedgerFlows ledger;
    ledger.initial_alive_eV = amrex::Real(2.0e6);
    ledger.charged_transfer_eV = amrex::Real(1.9e6);
    ledger.local_deposit_eV = amrex::Real(0.1e6);
    require_close(ledger.ResidualEv(), amrex::Real(0.0), amrex::Real(0.0),
        "Compton continuation photon ledger did not close");
}

void exercise_clipped_native_photon_escape_ownership()
{
    auto const path = rrea::ClipRzTransportPath(
        amrex::Real(0.5), amrex::Real(0.0), amrex::Real(0.5),
        amrex::Real(0.5), amrex::Real(0.0), amrex::Real(1.5),
        amrex::Real(0.0), amrex::Real(1.0),
        amrex::Real(-1.0), amrex::Real(1.0), false);
    require(path.exits_domain,
        "native photon overshoot fixture did not cross the absorber");

    auto const raw_endpoint_policy = RreaEndpointEscapePolicyForPath(
        path, amrex::Real(0.5), amrex::Real(1.5));
    require(
        raw_endpoint_policy.escapes
            && !raw_endpoint_policy.invalidate_parent_in_rrea
            && raw_endpoint_policy.ParentStillValidAtPreflight(),
        "raw WarpX overshoot ownership fixture changed");

    auto const clipped_photon_policy =
        RreaClippedTransportEscapePolicyForPath(
            path, amrex::Real(0.5), amrex::Real(1.5));
    require(
        clipped_photon_policy.escapes
            && clipped_photon_policy.invalidate_parent_in_rrea
            && !clipped_photon_policy.ParentStillValidAtPreflight(),
        "clipped native photon escape was not owned by RREA");

    auto require_owned_photon_escape = [](
        amrex::Real start_r,
        amrex::Real start_z,
        amrex::Real end_r,
        amrex::Real end_z,
        char const* message) {
        auto const candidate = rrea::ClipRzTransportPath(
            start_r, amrex::Real(0.0), start_z,
            end_r, amrex::Real(0.0), end_z,
            amrex::Real(0.0), amrex::Real(1.0),
            amrex::Real(-1.0), amrex::Real(1.0), false);
        auto const policy = RreaClippedTransportEscapePolicyForPath(
            candidate, end_r, end_z);
        require(
            policy.escapes
                && policy.invalidate_parent_in_rrea
                && !policy.ParentStillValidAtPreflight(),
            message);
    };
    require_owned_photon_escape(
        amrex::Real(0.5), amrex::Real(0.0),
        amrex::Real(1.5), amrex::Real(0.0),
        "clipped radial photon escape was not owned by RREA");
    require_owned_photon_escape(
        amrex::Real(0.5), amrex::Real(0.5),
        amrex::Real(0.5), amrex::Real(1.0),
        "exact axial-face photon escape was not owned by RREA");
    require_owned_photon_escape(
        amrex::Real(0.5), amrex::Real(0.0),
        amrex::Real(1.0), amrex::Real(0.0),
        "exact radial-face photon escape was not owned by RREA");

    auto const interior_path = rrea::ClipRzTransportPath(
        amrex::Real(0.5), amrex::Real(0.0), amrex::Real(0.0),
        amrex::Real(0.5), amrex::Real(0.0), amrex::Real(0.25),
        amrex::Real(0.0), amrex::Real(1.0),
        amrex::Real(-1.0), amrex::Real(1.0), false);
    auto const interior_policy = RreaClippedTransportEscapePolicyForPath(
        interior_path, amrex::Real(0.5), amrex::Real(0.25));
    require(
        !interior_policy.escapes
            && !interior_policy.invalidate_parent_in_rrea
            && !interior_policy.ParentStillValidAtPreflight(),
        "interior native photon was misclassified as an escape");
}

enum class WorkRole : int {
    RootPhoton,
    RecoilElectron,
    ScatteredPhoton,
};

struct WorkItem {
    WorkRole role = WorkRole::RootPhoton;
    RreaSecondaryParticle particle;
};

void exercise_newborn_branch_terminal_escape()
{
    std::deque<WorkItem> fifo;
    auto root = particle(
        RreaSecondarySpecies::Photon,
        amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.1),
        amrex::Real(1.0e6), amrex::Real(0.2));
    root.root_rng_particle_id = 101U;
    root.root_species = RreaSecondarySpecies::Photon;
    fifo.push_back({WorkRole::RootPhoton, root});

    std::vector<RreaSecondaryGroup> immutable_groups;
    amrex::Real terminal_z_m = amrex::Real(-1.0);
    amrex::Real escape_z_m = amrex::Real(-1.0);
    amrex::Real charged_terminal_deposit_eV = amrex::Real(0.0);

    while (!fifo.empty()) {
        WorkItem item = std::move(fifo.front());
        fifo.pop_front();
        if (item.role == WorkRole::RootPhoton) {
            auto const path = rrea::ClipRzTransportPath(
                amrex::Real(0.0), amrex::Real(0.0), item.particle.z_m,
                amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.9),
                amrex::Real(0.0), amrex::Real(1.0),
                amrex::Real(0.0), amrex::Real(0.7), false);
            amrex::Real const event_fraction = constant_rate_event_fraction(
                amrex::Real(0.0), path.in_domain_end_fraction,
                amrex::Real(5.0), amrex::Real(1.25), 0,
                RreaSecondarySpecies::Photon, 0U);
            amrex::Real event_x = amrex::Real(0.0);
            amrex::Real event_y = amrex::Real(0.0);
            amrex::Real event_z = amrex::Real(0.0);
            path.PointAtFullPathFraction(
                event_fraction, event_x, event_y, event_z);
            require_close(event_z, amrex::Real(0.3), amrex::Real(2.0e-14),
                "newborn Compton branch occurred at the wrong point");
            amrex::Real const elapsed = item.particle.birth_elapsed_step_fraction
                + (amrex::Real(1.0)
                    - item.particle.birth_elapsed_step_fraction)
                    * event_fraction;

            RreaSecondaryGroup compton;
            compton.parent_key = item.particle.root_rng_particle_id;
            compton.parent_species = RreaSecondarySpecies::Photon;
            compton.parent_is_transient = true;
            compton.process = RreaSecondaryProcess::Compton;
            auto recoil = particle(
                RreaSecondarySpecies::Electron,
                event_x, event_y, event_z, amrex::Real(0.25e6), elapsed);
            recoil.root_rng_particle_id = item.particle.root_rng_particle_id;
            recoil.root_species = item.particle.root_species;
            recoil.transient_lineage = 1U;
            compton.particles.push_back(recoil);
            append_material_source(
                compton,
                RreaMaterialSourceKind::IonizationEvent,
                std::hypot(event_x, event_y),
                event_z,
                amrex::Real(0.25e6));
            set_detailed_closure(
                compton, amrex::Real(1.0e6), amrex::Real(0.75e6));
            require_group_valid(compton,
                "newborn Compton branch group did not conserve");
            immutable_groups.push_back(compton);

            auto scattered = item.particle;
            scattered.x_m = event_x;
            scattered.y_m = event_y;
            scattered.z_m = event_z;
            scattered.kinetic_or_photon_energy_eV = amrex::Real(0.75e6);
            scattered.birth_elapsed_step_fraction = elapsed;
            fifo.push_back({WorkRole::RecoilElectron, recoil});
            fifo.push_back({WorkRole::ScatteredPhoton, scattered});
        } else if (item.role == WorkRole::RecoilElectron) {
            amrex::Real const start_z_m = item.particle.z_m;
            amrex::Real const chord_m = amrex::Real(0.4);
            auto const limit = RreaLimitContinuousSegmentAtCutoff(
                amrex::Real(0.0),
                amrex::Real(1.0),
                item.particle.kinetic_or_photon_energy_eV,
                kCutoffEv,
                [](amrex::Real end_fraction) {
                    return amrex::Real(0.996e6) * end_fraction;
                });
            require(limit.valid && limit.reaches_cutoff,
                "newborn recoil electron did not terminate at cutoff");
            terminal_z_m = start_z_m
                + chord_m * limit.effective_end_fraction;
            require_close(terminal_z_m, amrex::Real(0.4), amrex::Real(2.0e-14),
                "newborn electron terminal source was not at its true stop");

            RreaSecondaryGroup demotion;
            demotion.parent_key = item.particle.root_rng_particle_id;
            demotion.parent_species = RreaSecondarySpecies::Electron;
            demotion.parent_is_transient = true;
            demotion.process = RreaSecondaryProcess::LowEnergyDemotion;
            demotion.remove_parent = true;
            append_material_source(
                demotion,
                RreaMaterialSourceKind::LowEnergyElectron,
                amrex::Real(0.0),
                terminal_z_m);
            charged_terminal_deposit_eV = kCutoffEv;
            set_detailed_closure(
                demotion,
                kCutoffEv,
                amrex::Real(0.0),
                charged_terminal_deposit_eV);
            require_group_valid(demotion,
                "newborn true-position demotion group did not conserve");
            immutable_groups.push_back(std::move(demotion));
        } else {
            auto const path = rrea::ClipRzTransportPath(
                amrex::Real(0.0), amrex::Real(0.0), item.particle.z_m,
                amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.9),
                amrex::Real(0.0), amrex::Real(1.0),
                amrex::Real(0.0), amrex::Real(0.7), false);
            require(path.exits_domain,
                "newborn scattered photon did not reach the absorbing boundary");
            amrex::Real escape_x = amrex::Real(0.0);
            amrex::Real escape_y = amrex::Real(0.0);
            path.PointAtFullPathFraction(
                path.in_domain_end_fraction,
                escape_x,
                escape_y,
                escape_z_m);
            require_close(escape_z_m, amrex::Real(0.7), amrex::Real(2.0e-14),
                "newborn photon escape was not at the clipped boundary");

            RreaSecondaryGroup escape;
            escape.parent_key = item.particle.root_rng_particle_id;
            escape.parent_species = RreaSecondarySpecies::Photon;
            escape.parent_is_transient = true;
            escape.process = RreaSecondaryProcess::PhotonEscape;
            escape.remove_parent = true;
            set_detailed_closure(
                escape,
                item.particle.kinetic_or_photon_energy_eV,
                amrex::Real(0.0),
                amrex::Real(0.0),
                item.particle.kinetic_or_photon_energy_eV);
            require_group_valid(escape,
                "newborn photon escape group did not conserve");
            immutable_groups.push_back(std::move(escape));
        }
    }

    require(immutable_groups.size() == 3U,
        "newborn work graph did not retain every immutable interaction group");
    require(immutable_groups.front().particles.size() == 1U,
        "newborn branch lost its immutable recoil product");
    require(!RreaSecondaryGroupRemovesNativeParent(immutable_groups[1])
            && !RreaSecondaryGroupRemovesNativeParent(immutable_groups[2]),
        "transient terminal paths were miscounted as native removals");
    auto const recoil_rng = RreaTryPackTransientRngIndex(
        true, RreaSecondarySpecies::Photon, 1U, 0U, 0U, 0U);
    auto const photon_rng = RreaTryPackTransientRngIndex(
        true, RreaSecondarySpecies::Photon, 0U, 1U, 0U, 0U);
    require(recoil_rng.valid && photon_rng.valid
            && recoil_rng.value != photon_rng.value,
        "branched newborn RNG lineages collided");

    RreaPhotonLedgerFlows photon_ledger;
    photon_ledger.initial_alive_eV = amrex::Real(1.0e6);
    photon_ledger.charged_transfer_eV = amrex::Real(0.25e6);
    photon_ledger.escaped_eV = amrex::Real(0.75e6);
    require_close(photon_ledger.ResidualEv(), amrex::Real(0.0), amrex::Real(0.0),
        "newborn branch/escape photon ledger did not close");
}

void exercise_running_charged_speed()
{
    // Pinned against the closed form evaluated independently, NOT against the
    // function under test: every other assertion in this file derives its
    // expected geometry from RreaChargedSpeedFromKineticEnergy itself, so the
    // speed law would survive being wrong. beta = sqrt(1 - 1/gamma^2) with
    // gamma = 1 + K/510998.95 eV, times c = 299792458 m/s.
    struct SpeedPoint {
        amrex::Real kinetic_energy_eV;
        amrex::Real speed_m_per_s;
    };
    // Spans the transport range: the 1 keV cutoff, the drag minimum, the C&D
    // source energy, and the certified 10 GeV ceiling.
    std::array<SpeedPoint, 5> const points{{
        {amrex::Real(1.0e3), amrex::Real(1.872789664e7)},
        {amrex::Real(1.0e5), amrex::Real(1.643524797e8)},
        {amrex::Real(1.0e6), amrex::Real(2.821284549e8)},
        {amrex::Real(7.2e6), amrex::Real(2.991334555e8)},
        {amrex::Real(1.0e10), amrex::Real(2.997924576e8)},
    }};
    for (auto const& point : points) {
        amrex::Real const speed =
            RreaChargedSpeedFromKineticEnergy(point.kinetic_energy_eV);
        require_close(
            speed,
            point.speed_m_per_s,
            amrex::Real(1.0e-9) * point.speed_m_per_s,
            "charged speed law drifted from the relativistic closed form");
        require(
            speed < amrex::Real(299792458.0),
            "charged speed reached or exceeded c");
    }

    // Fail closed rather than returning a plausible speed for nonsense input.
    require(
        !std::isfinite(static_cast<double>(
            RreaChargedSpeedFromKineticEnergy(amrex::Real(-1.0)))),
        "negative kinetic energy did not produce a non-finite speed");
    require_close(
        RreaChargedSpeedFromKineticEnergy(amrex::Real(0.0)),
        amrex::Real(0.0),
        amrex::Real(0.0),
        "zero kinetic energy did not produce exactly zero speed");
}

void exercise_running_chord_rejections()
{
    // Every other chord assertion in this file requires .valid, so nothing
    // exercised the fail-closed paths. A chord that is silently "valid" with a
    // degenerate direction or a stale energy would put the migrated transport
    // on a garbage trajectory instead of aborting.
    RreaRunningChargedState state;
    state.x_m = amrex::Real(1.0);
    state.z_m = amrex::Real(2.0);
    state.dir_z = amrex::Real(1.0);
    state.kinetic_energy_eV = amrex::Real(1.0e6);

    auto build = [&](RreaRunningChargedState const& from,
                     amrex::Real requested_dt_s,
                     amrex::Real outer_dt_s) {
        return RreaBuildRunningChargedChord(
            from,
            requested_dt_s,
            outer_dt_s,
            amrex::Real(0.0),
            amrex::Real(100.0),
            amrex::Real(-100.0),
            amrex::Real(100.0),
            false);
    };

    require(
        !build(state, amrex::Real(-1.0e-9), amrex::Real(1.0e-6)).valid,
        "negative requested dt built a chord");
    require(
        !build(state,
               std::numeric_limits<amrex::Real>::quiet_NaN(),
               amrex::Real(1.0e-6))
             .valid,
        "non-finite requested dt built a chord");
    require(
        !build(state, amrex::Real(1.0e-9), amrex::Real(0.0)).valid,
        "zero outer dt built a chord");

    RreaRunningChargedState degenerate = state;
    degenerate.dir_x = amrex::Real(0.0);
    degenerate.dir_y = amrex::Real(0.0);
    degenerate.dir_z = amrex::Real(0.0);
    require(
        !build(degenerate, amrex::Real(1.0e-9), amrex::Real(1.0e-6)).valid,
        "zero-norm direction built a chord");

    RreaRunningChargedState stopped = state;
    stopped.kinetic_energy_eV = amrex::Real(-1.0);
    require(
        !build(stopped, amrex::Real(1.0e-9), amrex::Real(1.0e-6)).valid,
        "negative kinetic energy built a chord");

    // Deliberately NOT tested here: a state whose position is already outside
    // the domain. ClipRzTransportPath aborts on an out-of-domain start rather
    // than returning an unclipped path (RreaTransportPath.cpp:125-137), so the
    // builder never observes it and there is no `valid == false` to assert.
    // That abort is the contract the running loop depends on: every committed
    // prefix endpoint must land in-domain, because the NEXT chord build off
    // that endpoint would otherwise take down the run.
}

void exercise_running_position_advance()
{
    // The running position is the start of the NEXT chord, so an endpoint that
    // is not strictly inside the half-open domain must be refused rather than
    // committed: building from it would gather and deposit a whole substep
    // outside the domain without any escape being booked.
    RreaRunningChargedState state;
    state.x_m = amrex::Real(1.0);
    state.z_m = amrex::Real(0.0);
    state.dir_z = amrex::Real(1.0);
    state.kinetic_energy_eV = amrex::Real(1.0e9);
    auto const chord = RreaBuildRunningChargedChord(
        state,
        amrex::Real(1.0e-8),
        amrex::Real(1.0e-6),
        amrex::Real(0.0),
        amrex::Real(100.0),
        amrex::Real(-100.0),
        amrex::Real(100.0),
        false);
    require(chord.valid, "position-advance fixture chord was rejected");

    amrex::Real run_x = amrex::Real(-1.0);
    amrex::Real run_y = amrex::Real(-1.0);
    amrex::Real run_z = amrex::Real(-1.0);
    require(
        RreaAdvanceRunningChargedPosition(
            chord.path,
            chord.path.in_domain_end_fraction,
            amrex::Real(0.0),
            amrex::Real(100.0),
            amrex::Real(-100.0),
            amrex::Real(100.0),
            run_x,
            run_y,
            run_z),
        "an interior endpoint was refused");
    require_close(
        run_z,
        chord.path.end_z_m,
        amrex::Real(1.0e-12),
        "committed z is not the chord endpoint");

    // r_hi itself is excluded by the half-open domain.  Shrinking the domain to
    // exactly the chord's own radius makes the endpoint land on the excluded
    // face, which must be refused and must leave the running position untouched.
    amrex::Real const grazing_r = std::hypot(run_x, run_y);
    amrex::Real keep_x = run_x;
    amrex::Real keep_y = run_y;
    amrex::Real keep_z = run_z;
    require(
        !RreaAdvanceRunningChargedPosition(
            chord.path,
            chord.path.in_domain_end_fraction,
            amrex::Real(0.0),
            grazing_r,
            amrex::Real(-100.0),
            amrex::Real(100.0),
            keep_x,
            keep_y,
            keep_z),
        "an endpoint exactly on the excluded r_hi face was committed");
    require(
        keep_x == run_x && keep_y == run_y && keep_z == run_z,
        "a refused endpoint still moved the running position");

    // The refusal above turns into an escape in the engine, and the escape is
    // booked through the clipped policy evaluated on the SAME chord.  Pin the
    // property that pairing relies on: an endpoint EXACTLY on the excluded
    // r_hi face of a chord that reports NO exit (the 64-eps grazing case) must
    // still classify as an escape RREA owns -- otherwise the refused particle
    // would stay alive while its energy is booked escaped.
    {
        require(
            !chord.path.exits_domain,
            "the interior fixture chord unexpectedly exits the domain");
        auto const policy = RreaClippedTransportEscapePolicyForPath(
            chord.path,
            /*endpoint_r_m=*/amrex::Real(100.0),
            chord.path.end_z_m);
        require(
            policy.escapes && policy.invalidate_parent_in_rrea,
            "an endpoint exactly on the excluded face of a non-exiting chord "
            "was not owned as an RREA escape");
    }
}

// The newborn time budget, asserted against the PRODUCTION mapping
// (RreaNewbornResidualFraction / RreaNewbornElapsedStepFraction) rather than
// the test's own arithmetic.  A wrong mapping here flies every secondary a
// large multiple of the residual time it is owed, inflating exactly the
// multiplication the running-chord migration exists to correct, and the
// group validator only range-checks [0,1] so nothing else can catch it.
void exercise_newborn_time_budget()
{
    // No time created or destroyed at birth: the residual is exactly the
    // unelapsed remainder, clamped at both ends.
    require(
        RreaNewbornResidualFraction(amrex::Real(0.25)) == amrex::Real(0.75),
        "a newborn's residual is not the unelapsed remainder of the step");
    require(
        RreaNewbornResidualFraction(amrex::Real(-0.5)) == amrex::Real(1.0),
        "a pre-step birth fraction was not clamped to a full residual");
    require(
        RreaNewbornResidualFraction(amrex::Real(1.5)) == amrex::Real(0.0),
        "a post-step birth fraction was not clamped to zero residual");

    amrex::Real const birth = amrex::Real(0.25);
    amrex::Real const residual = RreaNewbornResidualFraction(birth);
    // The clock starts at birth...
    require(
        RreaNewbornElapsedStepFraction(birth, residual, 0, 8, amrex::Real(0.0))
            == birth,
        "a newborn's clock does not start at its birth fraction");
    // ...and ends exactly at the end of the outer step, not beyond it.
    require(
        RreaNewbornElapsedStepFraction(birth, residual, 8, 8, amrex::Real(0.0))
            == amrex::Real(1.0),
        "a newborn's clock does not end exactly at the step end");
    require(
        RreaNewbornElapsedStepFraction(birth, residual, 8, 8, amrex::Real(1.0))
            == amrex::Real(1.0),
        "a newborn's clock passed the end of the outer step");

    // Hand-computed interior point: birth 0.75, residual 0.25, substep 6 of 8
    // at local fraction 0.5 -> 0.75 + 0.25 * 6.5/8 = 0.953125 exactly.
    // The mutation this pins: handing the RAW local fraction (0.5) to a birth
    // stamp instead of mapping it through the budget must fail.
    require_close(
        RreaNewbornElapsedStepFraction(
            amrex::Real(0.75), amrex::Real(0.25), 6, 8, amrex::Real(0.5)),
        amrex::Real(0.953125),
        amrex::Real(1.0e-15),
        "the interior elapsed fraction is not birth + residual*consumed");

    // Monotone in elapsed substeps: finishing a substep never rewinds time.
    require(
        RreaNewbornElapsedStepFraction(birth, residual, 2, 8, amrex::Real(0.99))
            < RreaNewbornElapsedStepFraction(
                  birth, residual, 3, 8, amrex::Real(0.0)),
        "completing a substep rewound the newborn clock");
}

}  // namespace

int main()
{
    try {
        exercise_running_charged_speed();
        exercise_running_chord_rejections();
        exercise_running_position_advance();
        exercise_newborn_time_budget();
        exercise_shared_remaining_segment_hazard_core();
        exercise_two_live_parent_events();
        exercise_compton_continuation_then_second_event();
        exercise_clipped_native_photon_escape_ownership();
        exercise_newborn_branch_terminal_escape();
        std::cout << "rrea_transport_work_graph_smoke passed\n";
        return 0;
    } catch (std::exception const& error) {
        std::cerr << "rrea_transport_work_graph_smoke failed: "
                  << error.what() << '\n';
        return 1;
    }
}
