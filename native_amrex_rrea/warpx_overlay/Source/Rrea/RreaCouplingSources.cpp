// Particle and event sources for RreaWarpXCoupling: scheduled seed injection,
// the one secondary commit, the AddNParticles wiring every insertion shares,
// and the fluid/ion event-source deposits.

#include "RreaWarpXCoupling.H"

#include "RreaCouplingDetail.H"
#include "RreaParticleInteraction.H"

#include "Particles/MultiParticleContainer.H"
#include "Particles/WarpXParticleContainer.H"
#include "WarpX.H"

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

namespace rrea::warpx {

namespace detail {

// Kahan +=: a rank's lifetime pair total reaches ~1e24, where one background
// deposit (~1e6 pairs) is below half an ulp and a plain += would drop it.
static void kahan_add(amrex::Real& sum, amrex::Real& carry, amrex::Real x)
{
    amrex::Real const y = x - carry;
    amrex::Real const t = sum + y;
    carry = (t - sum) - y;
    sum = t;
}

void add_particle_batch(
    WarpXParticleContainer& species, RreaParticleBatch const& batch, int unique_particles)
{
    auto const count = static_cast<long>(batch.x.size());
    int const runtime_reals = species.NumRealComps() - PIdx::nattribs;
    amrex::Vector<amrex::Vector<amrex::ParticleReal>> attr_real(
        1 + runtime_reals, amrex::Vector<amrex::ParticleReal>(count, amrex::ParticleReal(0.0)));
    attr_real[0] = batch.weight;
    if (species.HasRealComp(rrea::electron_creation_attribute)) {
        attr_real[1 + species.GetRealCompIndex(rrea::electron_creation_attribute) - PIdx::nattribs]
            = batch.counted;
    }
    amrex::Vector<amrex::Vector<int>> attr_int;
    species.AddNParticles(0, count, batch.x, batch.y, batch.z, batch.ux, batch.uy, batch.uz,
                          1 + runtime_reals, attr_real, 0, attr_int, unique_particles);
}

}  // namespace detail

using detail::add_particle_batch;
using detail::RreaParticleBatch;

void RreaWarpXCoupling::InjectScheduledSeeds(
    WarpX& warpx,
    int step,
    amrex::Real time_s,
    amrex::Real dt_s)
{
    ReadParameters();
    if (!m_enabled) {
        return;
    }
    InitFromWarpX(warpx);
    if (m_debug_actual_continuity_fixture) {
        InjectActualContinuityFixtureParticles(warpx, step);
    }

    if (dt_s <= amrex::Real(0.0) || m_seed_schedule.Empty()) {
        amrex::ignore_unused(step);
        return;
    }

    // One batch per seed species, at index species_id - 1.
    std::array<RreaParticleBatch, 3> buffers;
    // AMReX drops a particle above its roundoff edge, which can lie an ulp below
    // ProbHi (z*dxi rounds to n_cell on 128 cells): a top-face birth starts on
    // that edge, so no seed is lost after its energy is booked.
    amrex::ParticleReal const z_kept_max = warpx.Geom(0).RoundOffHi()[1];

    amrex::Real const event_window_end = time_s + dt_s;
    while (m_next_seed_event < m_seed_schedule.Size()) {
        auto const& event = m_seed_schedule.Event(m_next_seed_event);
        // Window and momentum rules are single primitives pinned by the
        // seed-schedule smoke -- do not reimplement them inline.
        auto const window_class = rrea::RreaSeedEventWindowClass(
            event.time_s, time_s, event_window_end);
        if (window_class == rrea::RreaSeedWindowClass::SkipStale) {
            ++m_next_seed_event;
            continue;
        }
        if (window_class == rrea::RreaSeedWindowClass::BeyondWindow) {
            break;
        }
        bool const photon = event.species_id == rrea::RreaSeedSpeciesPhoton;
        auto& buffer = buffers[event.species_id - 1];
        buffer.x.push_back(static_cast<amrex::ParticleReal>(event.x_m));
        buffer.y.push_back(static_cast<amrex::ParticleReal>(event.y_m));
        buffer.z.push_back(std::min(static_cast<amrex::ParticleReal>(event.z_m), z_kept_max));
        // One momentum primitive serves the three species.
        auto const momentum = rrea::RreaMomentumAlong(
            event.ux, event.uy, event.uz, event.kinetic_energy_eV, photon);
        buffer.ux.push_back(static_cast<amrex::ParticleReal>(momentum.ux));
        buffer.uy.push_back(static_cast<amrex::ParticleReal>(momentum.uy));
        buffer.uz.push_back(static_cast<amrex::ParticleReal>(momentum.uz));
        buffer.weight.push_back(
            static_cast<amrex::ParticleReal>(event.weight_real_electrons));
        bool counted = false;
        if (m_electron_creation_bin_m > 0)
            static_cast<void>(rrea::ElectronFirstPassage(counted,
                event.kinetic_energy_eV, event.kinetic_energy_eV));
        buffer.counted.push_back(counted);
        m_injected_physical_weight += event.weight_real_electrons;
        if (photon) {  // a source of the photon energy ledger
            m_initial_photon_alive_energy_eV +=
                event.weight_real_electrons * event.kinetic_energy_eV;
        }
        ++m_next_seed_event;
    }

    long const n_electron = static_cast<long>(buffers[0].x.size());
    long const n_positron = static_cast<long>(buffers[1].x.size());
    long const n_photon = static_cast<long>(buffers[2].x.size());
    if (n_electron + n_positron + n_photon == 0) {
        return;
    }

    struct SeedTarget {
        std::string const& species_name;
        long max_macros;
        RreaParticleBatch& buffer;
    };
    std::array<SeedTarget, 3> const targets = {
        SeedTarget{m_seed_species_name, m_max_electron_macros, buffers[0]},
        SeedTarget{m_positron_species_name, m_max_positron_macros, buffers[1]},
        SeedTarget{m_photon_species_name, m_max_photon_macros, buffers[2]},
    };
    for (auto const& target : targets) {
        long const count = static_cast<long>(target.buffer.x.size());
        if (count == 0) {
            continue;
        }
        auto& container = warpx.GetPartContainer()
            .GetParticleContainerFromName(target.species_name);
        EnforcePopulationCeiling(
            warpx,
            target.species_name,
            target.max_macros,
            static_cast<amrex::Long>(count),
            "scheduled_seed",
            step);
        add_particle_batch(container, target.buffer, 0);
        // The schedule is replicated; book each physical injection on one rank.
        if (m_electron_creation_bin_m > 0 && target.species_name == m_seed_species_name
            && amrex::ParallelDescriptor::IOProcessor())
            for (long i=0; i<count; ++i)
                if (target.buffer.counted[i])
                    AccumulateElectronCreation(std::hypot(target.buffer.x[i], target.buffer.y[i]),
                        target.buffer.z[i], target.buffer.weight[i], true);
    }

    m_injected_macro_count +=
        static_cast<std::uint64_t>(n_electron + n_positron + n_photon);
    m_maxwell_continuity_reprime_required = true;
    auto const native_count = warpx.GetPartContainer()
        .GetParticleContainerFromName(m_seed_species_name)
        .TotalNumberOfParticles();
    m_native_seed_particle_count = static_cast<std::uint64_t>(native_count);
    amrex::Print() << "RREA injected native seeds: step=" << step
                   << ", time_s=" << time_s
                   << ", electron_added=" << n_electron
                   << ", positron_added=" << n_positron
                   << ", photon_added=" << n_photon
                   << ", injected_macro_count=" << m_injected_macro_count
                   << ", injected_physical_weight=" << m_injected_physical_weight
                   << ", native_" << m_seed_species_name << "_count=" << native_count
                   << "\n";
}

// The commit of locally created macroparticles: the records of one species,
// with that species' container, ceiling, momentum (rrea::RreaMomentumAlong) and
// counters.  A non-positive weight or E_gamma is skipped; only electrons carry
// the counted flag.  All ranks call collectively so
// AddNParticles/Redistribute cannot diverge when only one rank sampled a
// secondary.  Native seed counts refresh at diagnostic and checkpoint writes.
void RreaWarpXCoupling::CommitLocalSecondaries(
    WarpX& warpx,
    RreaSecondarySpecies species,
    std::vector<RreaSecondaryParticle> const& particles,
    int step,
    bool population_ceiling_preflighted)
{
    bool const photon = species == RreaSecondarySpecies::Photon;
    bool const positron = species == RreaSecondarySpecies::Positron;
    RreaParticleBatch batch;
    amrex::Real total_weight = amrex::Real(0.0);
    for (auto const& p : particles) {
        if (p.species != species || p.weight <= amrex::Real(0.0)
            || (photon && p.kinetic_or_photon_energy_eV <= amrex::Real(0.0))) {
            continue;
        }
        auto const momentum = rrea::RreaMomentumAlong(
            p.dir_x, p.dir_y, p.dir_z, p.kinetic_or_photon_energy_eV, photon);
        batch.x.push_back(static_cast<amrex::ParticleReal>(p.x_m));
        batch.y.push_back(static_cast<amrex::ParticleReal>(p.y_m));
        batch.z.push_back(static_cast<amrex::ParticleReal>(p.z_m));
        batch.ux.push_back(static_cast<amrex::ParticleReal>(momentum.ux));
        batch.uy.push_back(static_cast<amrex::ParticleReal>(momentum.uy));
        batch.uz.push_back(static_cast<amrex::ParticleReal>(momentum.uz));
        batch.weight.push_back(static_cast<amrex::ParticleReal>(p.weight));
        batch.counted.push_back(!photon && !positron && p.electron_counted);
        total_weight += static_cast<amrex::Real>(batch.weight.back());
    }
    amrex::Long global_spawn_count = static_cast<amrex::Long>(batch.x.size());
    amrex::ParallelDescriptor::ReduceLongSum(global_spawn_count);
    if (global_spawn_count == 0) {
        return;
    }
    std::string const& species_name = photon ? m_photon_species_name
        : (positron ? m_positron_species_name : m_seed_species_name);
    if (!population_ceiling_preflighted) {
        EnforcePopulationCeiling(
            warpx, species_name,
            photon ? m_max_photon_macros
                   : (positron ? m_max_positron_macros : m_max_electron_macros),
            global_spawn_count,
            photon ? "photon_secondary_batch"
                   : (positron ? "positron_secondary_batch" : "electron_secondary_batch"),
            step);
    }
    add_particle_batch(
        warpx.GetPartContainer().GetParticleContainerFromName(species_name), batch, 1);
    (photon ? m_photon_created_count
            : (positron ? m_positron_created_count : m_kinetic_secondary_electron_count))
        += static_cast<std::uint64_t>(batch.x.size());
    (photon ? m_photon_created_weight
            : (positron ? m_positron_created_weight : m_kinetic_secondary_weight))
        += total_weight;
}

void RreaWarpXCoupling::AccumulateIonizationEvent(
    amrex::Real r_m,
    amrex::Real z_m,
    amrex::Real event_weight,
    amrex::Real secondary_energy_eV)
{
    if (event_weight <= amrex::Real(0.0)) {
        return;
    }
    // An above-cutoff secondary belongs to the kinetic path; adding it to
    // ne_low as well would double-count its charge and energy.
    if (secondary_energy_eV < m_low_energy_cutoff_eV) {
        m_events->AddIonizationPair(r_m, z_m, event_weight);
        detail::kahan_add(m_ion_pair_source_weight, m_ion_pair_source_carry[0], event_weight);
        detail::kahan_add(m_ion_pair_source_z_weighted_m, m_ion_pair_source_carry[1], event_weight * z_m);
    } else {
        AccumulatePositiveIonSourceOnly(r_m, z_m, event_weight);
    }
}

void RreaWarpXCoupling::AccumulatePositiveIonSourceOnly(
    amrex::Real r_m, amrex::Real z_m, amrex::Real ion_weight)
{
    if (ion_weight <= amrex::Real(0.0)) {
        return;
    }
    m_events->AddPositiveIonSource(r_m, z_m, ion_weight);
    detail::kahan_add(m_ion_pair_source_weight, m_ion_pair_source_carry[0], ion_weight);
    detail::kahan_add(m_ion_pair_source_z_weighted_m, m_ion_pair_source_carry[1], ion_weight * z_m);
}

void RreaWarpXCoupling::AccumulateLowEnergyElectron(
    amrex::Real r_m, amrex::Real z_m, amrex::Real electron_weight)
{
    if (electron_weight > amrex::Real(0.0)) {
        m_events->AddLowElectronSource(r_m, z_m, electron_weight);
    }
}

void RreaWarpXCoupling::RecordPhotonLocalDeposit(
    amrex::Real event_weight,
    amrex::Real photon_energy_eV)
{
    if (event_weight > amrex::Real(0.0) && photon_energy_eV > amrex::Real(0.0)) {
        m_ledger.photon_local_deposit_energy_eV += event_weight * photon_energy_eV;
    }
}

void RreaWarpXCoupling::RecordPositronAnnihilation(
    amrex::Real event_weight,
    amrex::Real local_deposit_energy_eV,
    amrex::Real photon1_energy_eV,
    amrex::Real photon2_energy_eV,
    bool at_rest_or_below_cutoff)
{
    if (event_weight <= amrex::Real(0.0)) {
        return;
    }
    ++m_positron_annihilation_count;
    if (at_rest_or_below_cutoff) {
        ++m_positron_annihilation_at_rest_count;
    } else {
        ++m_positron_annihilation_in_flight_count;
    }
    m_positron_annihilation_weight += event_weight;
    m_positron_annihilation_photon_energy_eV += event_weight
        * (amrex::max(photon1_energy_eV, amrex::Real(0.0))
           + amrex::max(photon2_energy_eV, amrex::Real(0.0)));
    m_positron_annihilation_local_deposit_eV += event_weight
        * amrex::max(local_deposit_energy_eV, amrex::Real(0.0));
    // Photons created by annihilation enter the transport source flow in full.
    // If either falls below the transport cutoff, its corresponding local
    // deposit must therefore appear on the sink side exactly once.
    RecordPhotonLocalDeposit(event_weight, local_deposit_energy_eV);
}

}  // namespace rrea::warpx
