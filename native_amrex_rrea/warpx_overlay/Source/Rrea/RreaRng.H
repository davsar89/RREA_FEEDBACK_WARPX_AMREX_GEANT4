#ifndef WARPX_RREA_RNG_H
#define WARPX_RREA_RNG_H

#include <cstdint>

namespace rrea::warpx {

struct RreaRngKey {
    std::uint64_t seed = 0;
    std::uint64_t particle_id = 0;
    std::uint64_t step = 0;
    std::uint64_t interaction_index = 0;
    std::uint64_t channel_id = 0;
};

enum class RreaRngChannel : std::uint64_t {
    ElectronHardMollerEvent = 21,
    ElectronHardMollerEnergy = 22,
    ElectronHardMollerAzimuth = 23,
    BremsEvent = 41,
    BremsPhotonEnergy = 42,
    BremsPhotonAngle = 43,
    BremsPhotonAzimuth = 44,
    PhotonInteraction = 51,
    PhotonChannel = 52,
    ComptonRecoil = 53,
    ComptonScatter = 54,
    Photoelectric = 55,
    PairAngle = 57,
    ComptonScatterAzimuth = 58,
    PairAzimuth = 59,
    PhotoelectricAngle = 60,
    PhotoelectricAzimuth = 65,
    PairInvariant = 66,
    PairLeptonPolar = 67,
    PairLeptonAzimuth = 68,
    ThinningRoulette = 71,
    PositronBhabhaEvent = 73,
    PositronBhabhaEnergy = 74,
    PositronBremsEvent = 75,
    PositronBremsPhotonEnergy = 76,
    PositronBremsPhotonAngle = 77,
    PositronBremsPhotonAzimuth = 78,
    PositronAnnihilationEvent = 79,
    PositronAnnihilationPolar = 80,
    PositronAnnihilationAzimuth = 81,
    PositronAnnihilationAccept = 88,
    // Schema-5 Goudsmit-Saunderson elastic (gs_elastic_upgrade_fix).  Append-only.
    // The few-collision Poisson branch varies interaction_index by the sub-scatter
    // index k so each single scatter draws an independent (cos,phi) stream.
    ElectronGsAngle = 89,
    ElectronGsAzimuth = 90,
    ElectronGsFewCount = 91,
    ElectronGsFewScatter = 92,
    ElectronGsFewAzimuth = 93,
    PositronGsAngle = 94,
    PositronGsAzimuth = 95,
    PositronGsFewCount = 96,
    PositronGsFewScatter = 97,
    PositronGsFewAzimuth = 98,
    // photon_transport_fix_2026_07/photon_interaction_point (FIX-4A): a fresh
    // uniform placing the interaction within the selected sub-step so secondaries
    // spawn at the true interaction point, not at end-of-step.  Keyed
    // {seed, rng_particle_id, step, selected_subcycle, PhotonInteractionFraction}.
    PhotonInteractionFraction = 99,
    // electron_positron_macro_cap (EM/fluid review 2026-07): weight-conserving
    // roulette draws for the batched kinetic-secondary spawns, keyed
    // {seed, spawn_hash(z,u,weight), step, j, channel}.  Append-only.
    ElectronThinningRoulette = 100,
    PositronThinningRoulette = 101,
};

class RreaRng {
public:
    static char const* Scheme() noexcept;
    static std::uint64_t Counter(RreaRngKey key) noexcept;
    static double Uniform01(RreaRngKey key) noexcept;
};

}  // namespace rrea::warpx

#endif
