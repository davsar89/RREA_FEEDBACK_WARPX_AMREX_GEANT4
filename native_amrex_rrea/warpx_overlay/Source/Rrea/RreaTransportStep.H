#ifndef RREA_TRANSPORT_STEP_H
#define RREA_TRANSPORT_STEP_H

// One transport-step context and dispatch for all three species. Physics stays
// in KineticStep::Electron, Positron and Photon; side effects are merged in
// history order before the collective transaction check and commit.
// Pinned by rrea_kinetic_engine_smoke and rrea_warpx_transport_apply.

#include "RreaKineticStep.H"
#include "RreaKineticGpu.H"
#include <AMReX_Particle.H>
#include "RreaChargedFinalStates.H"
#include "RreaChargedInterleave.H"
#include "RreaMaterialPath.H"
#include "RreaParticleInteraction.H"
#include "RreaPathFieldWork.H"
#include "RreaPhotonFinalStates.H"
#include "RreaRng.H"
#include "RreaTransportLog.H"
#include "RreaWarpXCoupling.H"

#include "rrea/RreaDebugOptions.H"
#include "rrea/RreaInteractionTables.H"
#include "rrea/RreaLorentzPush.H"
#include "rrea/RreaSeedSchedule.H"

#include "Particles/MultiParticleContainer.H"
#include "Particles/WarpXParticleContainer.H"
#include "WarpX.H"

#include <AMReX.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iterator>
#include <limits>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#if defined(AMREX_USE_OMP) || defined(RREA_USE_HOST_OMP)
#include <omp.h>
#endif

namespace rrea::warpx {

struct PreviousRzComponentIndices {
    int r = -1;
    int z = -1;
    int theta = -1;
    int ux = -1;
    int uy = -1;
    int uz = -1;
};

inline PreviousRzComponentIndices require_previous_rz_components(
    WarpXParticleContainer& particles,
    std::string const& species_name)
{
    for (char const* component : {
             "rrea_prev_r", "rrea_prev_z", "rrea_prev_theta",
             "rrea_prev_ux", "rrea_prev_uy", "rrea_prev_uz"}) {
        if (!particles.HasRealComp(component)) {
            amrex::Abort(
                "RREA pre-boundary transport requires runtime component '"
                + std::string(component) + "' on species '" + species_name
                + "'; CaptureRreaPositionsBeforePush must run before WarpX::OneStep");
        }
    }
    return PreviousRzComponentIndices{
        particles.GetRealCompIndex("rrea_prev_r"),
        particles.GetRealCompIndex("rrea_prev_z"),
        particles.GetRealCompIndex("rrea_prev_theta"),
        particles.GetRealCompIndex("rrea_prev_ux"),
        particles.GetRealCompIndex("rrea_prev_uy"),
        particles.GetRealCompIndex("rrea_prev_uz")};
}

class ScopedMultipleMFIters {
public:
    ScopedMultipleMFIters()
        : m_previous(amrex::MFIter::allowMultipleMFIters(1))
    {}

    ~ScopedMultipleMFIters()
    {
        amrex::MFIter::allowMultipleMFIters(m_previous);
    }

    ScopedMultipleMFIters(ScopedMultipleMFIters const&) = delete;
    ScopedMultipleMFIters& operator=(ScopedMultipleMFIters const&) = delete;

private:
    int m_previous = 0;
};
#if defined(WARPX_DIM_RZ)
template<RreaSecondarySpecies Kind, class Tile>
struct SpeciesHistory {
    Tile tile;
    ChargedSoAView soa;
    template<class Effects>
    RREA_HOST_DEVICE void operator()(KineticStep const& kernel, long ip, Effects& fx) const {
        auto& idcpu = tile.idcpu(static_cast<int>(ip));
        amrex::ParticleIDWrapper<> id(idcpu);
        amrex::ParticleCPUWrapper cpu(idcpu);
        if constexpr (Kind == RreaSecondarySpecies::Electron)
            kernel.Electron(fx, soa, ip, id, static_cast<int>(cpu));
        else if constexpr (Kind == RreaSecondarySpecies::Positron)
            kernel.Positron(fx, soa, ip, id, static_cast<int>(cpu));
        else
            kernel.Photon(fx, soa, ip, id, static_cast<int>(cpu));
    }
};
#endif

// Per-step context shared by the transport phases.
struct TransportStep {
    WarpX& warpx;
    RreaWarpXCoupling& coupling;
    rrea::RreaInteractionTables const& tables;
    RreaParticleInteractionConfig const& m_config;
    int step;
    amrex::Real time_s;
    amrex::Real dt_s;
    amrex::Geometry const& geom;
    bool periodic_z;
    amrex::Real density_ratio;

        // All material/fluid/ledger mutations remain logged until the global
        // projected post-removal population has passed the collective ceiling
        // preflight.  This makes the batch fail closed without committing the
        // non-particle portion of any correlated interaction group first.
        TransportSideEffects pending_side_effects;

        bool invalidated_particles = false;
        bool invalidated_photons = false;
        bool repositioned_photons = false;
        bool invalidated_positrons = false;
        // Set once the charged loops own their trajectories and write a position
        // back.  Until then these stay false and the post-loop branch below is a
        // no-op for both charged species.
        bool repositioned_electrons = false;
        bool repositioned_positrons = false;

    [[nodiscard]] KineticStep Kinetic() const {
        return {tables.View(),coupling.KineticView(),m_config,step,time_s,dt_s,
            {{geom.ProbLo(0),geom.ProbLo(1)},{geom.ProbHi(0),geom.ProbHi(1)}},
            periodic_z,density_ratio};
    }
    [[nodiscard]] bool AdvanceChargedNewborn(RreaSecondaryParticle& p,TransportSideEffects& fx) const {
        return Kinetic().AdvanceChargedNewborn(p,fx);
    }
    [[nodiscard]] bool AdvancePhotonNewborn(RreaSecondaryParticle& p,TransportSideEffects& fx) const {
        return Kinetic().AdvancePhotonNewborn(p,fx);
    }
    template<RreaSecondarySpecies Kind>
    void DispatchSpecies(std::string const& name, bool& invalidated, bool& repositioned) {
#if defined(WARPX_DIM_RZ)
        auto& species = warpx.GetPartContainer().GetParticleContainerFromName(name);
        auto const previous = require_previous_rz_components(species, name);
        auto const kernel = Kinetic();
        auto merge = [&](long, TransportSideEffects& fx) {
            pending_side_effects.AppendGroupsFrom(fx);
            invalidated = invalidated || fx.invalidated;
            repositioned = repositioned || fx.repositioned;
        };
        for (WarpXParIter pti(species, 0); pti.isValid(); ++pti) {
            auto const tile = pti.GetParticleTile().getParticleTileData();
            auto& a = pti.GetAttribs();
            ChargedSoAView const soa{a[PIdx::r].dataPtr(), a[PIdx::z].dataPtr(), a[PIdx::w].dataPtr(),
                a[PIdx::ux].dataPtr(), a[PIdx::uy].dataPtr(), a[PIdx::uz].dataPtr(), a[PIdx::theta].dataPtr(),
                pti.GetAttribs(previous.r).dataPtr(), pti.GetAttribs(previous.z).dataPtr(),
                pti.GetAttribs(previous.theta).dataPtr(),
                Kind == RreaSecondarySpecies::Photon ? nullptr : pti.GetAttribs(previous.ux).dataPtr(),
                Kind == RreaSecondarySpecies::Photon ? nullptr : pti.GetAttribs(previous.uy).dataPtr(),
                Kind == RreaSecondarySpecies::Photon ? nullptr : pti.GetAttribs(previous.uz).dataPtr()};
            SpeciesHistory<Kind, decltype(tile)> const advance{tile, soa};
            long const count = pti.numParticles();
#ifdef RREA_USE_CUDA
            if (KineticGpuEnabled()) {
                RunKineticGpuHistories(kernel, count, advance, merge);
                continue;
            }
#endif
            constexpr long chunk_size = 64;
            long const chunks = (count + chunk_size - 1) / chunk_size;
            std::vector<TransportSideEffects> effects(static_cast<std::size_t>(chunks),
                TransportSideEffects{coupling.LowEnergyCutoffEv()});
#if defined(AMREX_USE_OMP) || defined(RREA_USE_HOST_OMP)
            int const threads = coupling.TransportOmpThreads() > 0
                ? coupling.TransportOmpThreads() : omp_get_max_threads();
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads) if(threads > 1 && chunks > 1)
#endif
            for (long chunk = 0; chunk < chunks; ++chunk)
                for (long ip = chunk*chunk_size; ip < std::min(count, (chunk+1)*chunk_size); ++ip)
                    advance(kernel, ip, effects[static_cast<std::size_t>(chunk)]);
            for (auto& fx : effects) merge(0, fx);
        }
#else
        amrex::ignore_unused(name, invalidated, repositioned);
        amrex::Abort("RREA production transport requires WarpX RZ");
#endif
    }
    void ApplyElectronTransport();
    void ApplyPhotonTransport();
    void ApplyPositronTransport();
    void DrainAndCommitSecondaries();
};
} // namespace rrea::warpx
#endif
