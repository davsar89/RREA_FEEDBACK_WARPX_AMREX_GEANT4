// The electron, positron and photon transport phases: one tile loop for all
// three.  Each tile runs its histories in 64-particle chunks on the scoped host
// transport threads (also in a CUDA build: only fields and fluid run on the
// device).  Every chunk logs its side effects, and they are merged in chunk order after the
// loop, so the replay is deterministic whatever the thread count; the
// collective cap check runs before any of it is committed.

#include "RreaTransportStep.H"
#include <AMReX_Particle.H>

#if defined(AMREX_USE_OMP) || defined(RREA_USE_HOST_OMP)
#include <omp.h>
#endif

namespace rrea::warpx {

template <class History>
void TransportStep::TransportSpecies(std::string const& species, History history)
{
    auto& particles = warpx.GetPartContainer().GetParticleContainerFromName(species);
    auto const kernel = Kinetic();
    using TileType = decltype(WarpXParIter(particles, 0).GetParticleTile());
    struct TileSlice {
        std::remove_reference_t<TileType>* tile;
        ChargedSoAView soa;
    };
    struct ChunkWork {
        std::size_t tile_idx;
        long begin;
        long end;
    };
    constexpr long chunk_size = 64;
    std::vector<TileSlice> tiles;
    std::vector<ChunkWork> chunks;
    bool const has_creation = particles.HasRealComp(rrea::electron_creation_attribute);
    for (WarpXParIter pti(particles, 0); pti.isValid(); ++pti) {
        long const np = pti.numParticles();
        if (np <= 0) { continue; }
        auto& tile = pti.GetParticleTile();
        auto& attribs = pti.GetAttribs();
        std::size_t const tile_idx = tiles.size();
        tiles.push_back(TileSlice{
            &tile,
            ChargedSoAView{
                attribs[PIdx::r].dataPtr(), attribs[PIdx::z].dataPtr(),
                attribs[PIdx::w].dataPtr(), attribs[PIdx::ux].dataPtr(),
                attribs[PIdx::uy].dataPtr(), attribs[PIdx::uz].dataPtr(),
                attribs[PIdx::theta].dataPtr(),
                has_creation ? pti.GetAttribs(rrea::electron_creation_attribute).dataPtr() : nullptr}});
        for (long start = 0; start < np; start += chunk_size) {
            chunks.push_back(ChunkWork{tile_idx, start, std::min(np, start + chunk_size)});
        }
    }
    if (chunks.empty()) { return; }
    std::vector<TransportSideEffects> chunk_fx(
        chunks.size(), TransportSideEffects{coupling.LowEnergyCutoffEv()});
#if defined(AMREX_USE_OMP) || defined(RREA_USE_HOST_OMP)
    int const threads = coupling.TransportOmpThreads() > 0
        ? coupling.TransportOmpThreads() : omp_get_max_threads();
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads) if(threads > 1 && chunks.size() > 1)
#endif
    for (long c = 0; c < static_cast<long>(chunks.size()); ++c) {
        auto const& work = chunks[static_cast<std::size_t>(c)];
        auto const& slice = tiles[work.tile_idx];
        auto& tile = *slice.tile;
        TransportSideEffects& fx = chunk_fx[static_cast<std::size_t>(c)];
        for (long ip = work.begin; ip < work.end; ++ip) {
            history(kernel, fx, slice.soa, ip, tile.id(static_cast<int>(ip)),
                    tile.cpu(static_cast<int>(ip)));
        }
    }
    for (auto& fx : chunk_fx) {
        pending_side_effects.AppendGroupsFrom(fx);
    }
}

void TransportStep::ApplyElectronTransport()
{
    TransportSpecies(coupling.ElectronSpeciesName(),
        [](KineticStep const& k, TransportSideEffects& fx,
            ChargedSoAView const& soa, long ip, auto id, int cpu) {
            k.Charged(fx, soa, ip, id, cpu, false); });
}

void TransportStep::ApplyPositronTransport()
{
    TransportSpecies(coupling.PositronSpeciesName(),
        [](KineticStep const& k, TransportSideEffects& fx,
            ChargedSoAView const& soa, long ip, auto id, int cpu) {
            k.Charged(fx, soa, ip, id, cpu, true); });
}

void TransportStep::ApplyPhotonTransport()
{
    TransportSpecies(coupling.PhotonSpeciesName(),
        [](KineticStep const& k, TransportSideEffects& fx,
            ChargedSoAView const& soa, long ip, auto id, int cpu) {
            k.Photon(fx, soa, ip, id, cpu); });
}

}  // namespace rrea::warpx
