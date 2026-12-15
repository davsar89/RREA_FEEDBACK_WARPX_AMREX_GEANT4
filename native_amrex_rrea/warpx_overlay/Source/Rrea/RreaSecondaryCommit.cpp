#include "RreaTransportStep.H"
#include "RreaSecondaryValidation.H"

#include <ablastr/profiler/ProfilerWrapper.H>

#if defined(AMREX_USE_OMP) || defined(RREA_USE_HOST_OMP)
#include <omp.h>
#endif

namespace rrea::warpx {

void TransportStep::DrainAndCommitSecondaries()
{
        auto const kinetic=Kinetic();
#if defined(AMREX_USE_OMP) || defined(RREA_USE_HOST_OMP)
        int const transport_num_threads =
            (coupling.TransportOmpThreads() > 0)
                ? coupling.TransportOmpThreads()
                : omp_get_max_threads();
#endif
        auto transient_energy_is_certified = [&](RreaSecondaryParticle const& p) {
            return kinetic.TransientEnergyIsCertified(p);
        };
        // Validate the complete deferred payload before any population-cap
        // decision or replay.  This is intentionally defined here, but called
        // only after the transient newborn work graph has been expanded.  A
        // bad group on one rank then aborts the whole original-root
        // transaction before any correlated population or ledger mutation.
        auto validate_complete_transaction = [&]() {
          // [0] position, [1] payload, [2] missing/non-finite conservation
          // contract, [3] finite charge/energy residual violation.
          amrex::Long e0 = 0, e1 = 0, e2 = 0, e3 = 0;
          long const n_groups = static_cast<long>(pending_side_effects.groups.size());
#if defined(AMREX_USE_OMP) || defined(RREA_USE_HOST_OMP)
#pragma omp parallel for schedule(static) reduction(+:e0,e1,e2,e3) num_threads(transport_num_threads) if(transport_num_threads > 1 && n_groups > 64)
#endif
          for (long gi = 0; gi < n_groups; ++gi) {
              auto const errors = ValidateKineticGroup(
                  kinetic, pending_side_effects.groups[static_cast<std::size_t>(gi)]);
              e0 += errors[0]; e1 += errors[1]; e2 += errors[2]; e3 += errors[3];
          }
          std::array<amrex::Long, 4> global_transaction_validation_errors{e0, e1, e2, e3};

          amrex::ParallelDescriptor::ReduceLongSum(
            global_transaction_validation_errors.data(),
            global_transaction_validation_errors.size());
          if (global_transaction_validation_errors[0] != 0
            || global_transaction_validation_errors[1] != 0
            || global_transaction_validation_errors[2] != 0
            || global_transaction_validation_errors[3] != 0) {
            std::ostringstream message;
            message
                << "RREA secondary transaction failed collective atomic validation: "
                << global_transaction_validation_errors[0]
                << " source/particle positions are outside the half-open physical domain and "
                << global_transaction_validation_errors[1]
                << " payloads are invalid, "
                << global_transaction_validation_errors[2]
                << " interaction closures are missing/non-finite, and "
                << global_transaction_validation_errors[3]
                << " interaction closures exceed the 64-binary64-epsilon "
                   "charge/energy residual gates; no group was committed";
              amrex::Abort(message.str());
          }
        };

        // Surviving payload columns per species, in species_index order;
        // only electrons carry the counted flag.
        struct Columns {
            std::vector<amrex::Real> x, y, z, ux, uy, uz, weight, energy, counted;
        };
        std::array<Columns, 3> spawned;
        std::array<std::vector<std::uint64_t>, 3> removed_parent_keys;
        auto species_index = [](RreaSecondarySpecies species) -> std::size_t {
            switch (species) {
            case RreaSecondarySpecies::Electron: return 0;
            case RreaSecondarySpecies::Photon: return 1;
            case RreaSecondarySpecies::Positron: return 2;
            }
            amrex::Abort("RREA secondary transaction contains an unknown species");
            return 0;
        };
        // Payloads are already certified by the collective final_survivor scan
        // below, which uses a strictly stronger predicate.  A rank-local abort
        // here would deadlock the ReduceLongSum that scan performs.
        auto append_surviving_particle = [&](RreaSecondaryParticle const& particle) {
            auto& c = spawned[species_index(particle.species)];
            c.x.push_back(particle.x_m); c.y.push_back(particle.y_m);
            c.z.push_back(particle.z_m); c.ux.push_back(particle.dir_x);
            c.uy.push_back(particle.dir_y); c.uz.push_back(particle.dir_z);
            c.weight.push_back(particle.weight);
            c.energy.push_back(particle.kinetic_or_photon_energy_eV);
            if (particle.species == RreaSecondarySpecies::Electron) {
                c.counted.push_back(particle.electron_counted);
            }
        };
        // Build and exhaust the deterministic FIFO before population preflight.
        // Bounded snapshots transport in parallel, then merge in cursor order so
        // group replay, descendant order, and RNG lineage remain unchanged.
        // Only final surviving payloads reach AddNParticles.
        std::vector<RreaSecondaryParticle> transient_work;
        // Birth payloads are validated with the complete transaction
        // (ValidateKineticGroup) before anything is committed.
        std::size_t initial_transient_count = 0;
        for (auto const& group : pending_side_effects.groups) {
            initial_transient_count += group.particles.size();
        }
        transient_work.reserve(initial_transient_count);
        for (auto const& group : pending_side_effects.groups) {
            transient_work.insert(
                transient_work.end(),
                group.particles.begin(), group.particles.end());
        }
        std::unordered_map<std::uint64_t, std::array<std::uint64_t, 3>>
            next_lineage_by_root;
        for (auto const& particle : transient_work) {
            auto& next = next_lineage_by_root[particle.root_rng_particle_id]
                [species_index(particle.root_species)];
            next = std::max(next, particle.transient_lineage + 1U);
        }
        auto allocate_lineage = [&](std::uint64_t key,
                                    RreaSecondarySpecies species) {
            auto& next = next_lineage_by_root[key][species_index(species)];
            if (next >= kRreaTransientLineageCapacity) {
                amrex::Abort(
                    "RREA transient FIFO lineage overflow; the uncommitted "
                    "transaction is rejected");
            }
            return next++;
        };
        std::vector<RreaSecondaryParticle> final_survivors;
        final_survivors.reserve(initial_transient_count);
        {
        ABLASTR_PROFILE("RreaSecondaryCommit::NewbornFifo");
        struct NewbornResult {
            TransportSideEffects effects;
            bool survives = true;
        };
        constexpr std::size_t newborn_batch_size=1024;
        std::vector<NewbornResult> results;
        for (std::size_t cursor = 0; cursor < transient_work.size();) {
            std::size_t const count = std::min(
                newborn_batch_size, transient_work.size() - cursor);
            results.assign(count, NewbornResult{
                TransportSideEffects{coupling.LowEnergyCutoffEv()}, true});
#if defined(AMREX_USE_OMP) || defined(RREA_USE_HOST_OMP)
            int const batch_num_threads =
                std::min(transport_num_threads, static_cast<int>(count));
#pragma omp parallel for schedule(dynamic, 1) num_threads(batch_num_threads) if(batch_num_threads > 1)
#endif
            for (long offset = 0; offset < static_cast<long>(count); ++offset) {
                auto const i = static_cast<std::size_t>(offset);
                auto& particle = transient_work[cursor + i];
                auto& result = results[i];
                if (!transient_energy_is_certified(particle)) {
                    amrex::Abort(
                        "RREA transient FIFO particle is outside its certified "
                        "transport-energy range; the uncommitted transaction is "
                        "rejected before any table query");
                }
                result.survives = kinetic.AdvanceNewborn(particle, result.effects);
            }
            for (std::size_t i = 0; i < count; ++i) {
                RreaSecondaryParticle particle =
                    std::move(transient_work[cursor + i]);
                auto& result = results[i];
                for (auto& created_group : result.effects.groups) {
                    for (auto& child : created_group.particles) {
                        child.root_rng_particle_id = particle.root_rng_particle_id;
                        child.root_species = particle.root_species;
                        child.transient_lineage = allocate_lineage(
                            child.root_rng_particle_id, child.root_species);
                        transient_work.push_back(child);
                    }
                }
                pending_side_effects.AppendGroupsFrom(result.effects);
                if (result.survives) {
                    particle.birth_elapsed_step_fraction = amrex::Real(1.0);
                    final_survivors.push_back(std::move(particle));
                }
            }
            cursor += count;
        }
        }
        RreaPlaneFluxAccumulator::PreparedUpdate prepared_plane_crossings;
        bool const has_plane_crossings =
            !pending_side_effects.cd_electron_plane_crossings.empty();
        {
        ABLASTR_PROFILE("RreaSecondaryCommit::ValidateTransaction");
        validate_complete_transaction();

        // Immutable group payloads retain birth-state products for the
        // conservation ledgers.  Validate the separate final-insertion list
        // at its transported endpoint before preflight mutates any container.
        amrex::Long final_survivor_errors = 0;
        long const n_survivors = static_cast<long>(final_survivors.size());
#if defined(AMREX_USE_OMP) || defined(RREA_USE_HOST_OMP)
#pragma omp parallel for schedule(static) reduction(+:final_survivor_errors) num_threads(transport_num_threads) if(transport_num_threads > 1 && n_survivors > 64)
#endif
        for (long si = 0; si < n_survivors; ++si) {
            if (!KineticFinalSurvivorValid(kinetic, final_survivors[static_cast<std::size_t>(si)])) {
                ++final_survivor_errors;
            }
        }
        amrex::ParallelDescriptor::ReduceLongSum(final_survivor_errors);
        if (final_survivor_errors != 0) {
            amrex::Abort(
                "RREA transient work graph contains invalid final survivors; "
                "no transient or native group was committed");
        }

        for (auto const& group : pending_side_effects.groups) {
            if (RreaSecondaryGroupRemovesNativeParent(group)) {
                if (group.parent_key == 0) {
                    amrex::Abort("RREA secondary transaction removes a parent without a key");
                }
                removed_parent_keys[species_index(group.parent_species)]
                    .push_back(group.parent_key);
            }
        }
        // One sort per species instead of a linear scan per removing group.
        for (auto& keys : removed_parent_keys) {
            std::sort(keys.begin(), keys.end());
            if (std::adjacent_find(keys.begin(), keys.end()) != keys.end()) {
                amrex::Abort("RREA secondary transaction removes one parent more than once");
            }
        }
        int plane_crossing_preview_error =
            has_plane_crossings
                && !coupling.PrepareCdElectronPlaneCrossings(
                    pending_side_effects.cd_electron_plane_crossings,
                    prepared_plane_crossings)
            ? 1
            : 0;
        amrex::ParallelDescriptor::ReduceIntMax(plane_crossing_preview_error);
        if (plane_crossing_preview_error != 0) {
            amrex::Abort(
                "RREA C&D plane crossing batch is invalid or would overflow; "
                "the complete interaction transaction is rejected before commit");
        }
        }
        {
            ABLASTR_PROFILE("RreaSecondaryCommit::SecondaryPopControl");
            coupling.PreflightAndApplySecondaryPopulationControl(
                warpx, final_survivors, "RreaParticleInteraction::Apply", step);
        }
        for (auto const& survivor : final_survivors) {
            append_surviving_particle(survivor);
        }
        // Parent IDs were marked invalid while the transaction was assembled.
        // AddNParticles + HandleParticlesAtBoundaries drop invalid particles
        // and redistribute across ranks, and ApplyAdaptivePopulationControl
        // skips invalid IDs via RreaForEachValidParticle.
        constexpr std::array<RreaSecondarySpecies, 3> species_order{
            RreaSecondarySpecies::Electron, RreaSecondarySpecies::Photon,
            RreaSecondarySpecies::Positron};
        {
        ABLASTR_PROFILE("RreaSecondaryCommit::AddSecondaries");
        for (std::size_t s = 0; s < 3; ++s) {
            auto const& c = spawned[s];
            coupling.CreateLocalSecondaries(
                warpx, species_order[s], c.x, c.y, c.z, c.ux, c.uy, c.uz,
                c.weight, c.energy, step,
                /*population_ceiling_preflighted=*/true, c.counted);
        }
        }
        {
        ABLASTR_PROFILE("RreaSecondaryCommit::ReplayInto");
        pending_side_effects.ReplayInto(coupling);
        if (has_plane_crossings) {
            coupling.CommitPreparedCdElectronPlaneCrossings(
                std::move(prepared_plane_crossings));
        }
        }
        return;
}

}  // namespace rrea::warpx
