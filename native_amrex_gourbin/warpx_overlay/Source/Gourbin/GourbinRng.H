#ifndef WARPX_GOURBIN_RNG_H
#define WARPX_GOURBIN_RNG_H

#include <cstdint>

namespace gourbin::warpx {

struct GourbinRngKey {
    std::uint64_t seed = 0;
    std::uint64_t particle_id = 0;
    std::uint64_t step = 0;
    std::uint64_t interaction_index = 0;
    std::uint64_t channel_id = 0;
};

enum class GourbinRngChannel : std::uint64_t {
    ElectronHardMollerEvent = 21,
    ElectronHardMollerEnergy = 22,
    ElectronHardMollerAzimuth = 23,
    ElectronScatterU1 = 31,
    ElectronScatterU2 = 32,
    ElectronScatterU3 = 33,
    ElectronScatterU4 = 34,
    BremsEvent = 41,
    BremsPhotonEnergy = 42,
    BremsPhotonAngle = 43,
    BremsPhotonAzimuth = 44,
    PhotonInteraction = 51,
    PhotonChannel = 52,
    ComptonRecoil = 53,
    ComptonScatter = 54,
    Photoelectric = 55,
    PairShare = 56,
    PairAngle = 57,
    ComptonScatterAzimuth = 58,
    PairAzimuth = 59,
    PhotoelectricAngle = 60,
    PositronScatterU1 = 61,
    PositronScatterU2 = 62,
    PositronScatterU3 = 63,
    PositronScatterU4 = 64,
    PhotoelectricAzimuth = 65,
    PairInvariant = 66,
    PairLeptonPolar = 67,
    PairLeptonAzimuth = 68,
    ThinningRoulette = 71,
    Splitting = 72,
    PositronBhabhaEvent = 73,
    PositronBhabhaEnergy = 74,
    PositronBremsEvent = 75,
    PositronBremsPhotonEnergy = 76,
    PositronBremsPhotonAngle = 77,
    PositronBremsPhotonAzimuth = 78,
    PositronAnnihilationEvent = 79,
    PositronAnnihilationPolar = 80,
    PositronAnnihilationAzimuth = 81,
    ElectronWentzelTailEvent = 82,
    ElectronWentzelTailAngle = 83,
    ElectronWentzelTailAzimuth = 84,
    PositronWentzelTailEvent = 85,
    PositronWentzelTailAngle = 86,
    PositronWentzelTailAzimuth = 87,
};

class GourbinRng {
public:
    static char const* Scheme() noexcept;
    static std::uint64_t Counter(GourbinRngKey key) noexcept;
    static double Uniform01(GourbinRngKey key) noexcept;
};

}  // namespace gourbin::warpx

#endif
