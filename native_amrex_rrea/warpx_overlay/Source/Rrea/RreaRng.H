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
    // Goudsmit-Saunderson elastic streams.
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
    // Pre-boundary transport interaction locations.
    ElectronHardMollerFraction = 102,
    ElectronBremsFraction = 103,
    PositronBhabhaFraction = 104,
    PositronBremsFraction = 105,
    PositronAnnihilationFraction = 106,
    // Charged competing-hazard transport. These append-only streams
    // replace the independent per-channel Bernoulli/location draws above.  The
    // historical event/fraction ids remain reserved so no existing numerical
    // channel is ever reassigned.
    ElectronCompetingOpticalDepth = 107,
    ElectronCompetingChannel = 108,
    PositronCompetingOpticalDepth = 109,
    PositronCompetingChannel = 110,
    // adaptive_resample_v1 (2026-07-17): step-boundary population control.
    // One uniform per macro per thin round, keyed
    // {seed, rng_particle_id, step, round, AdaptiveResampleRoulette};
    // rank-order invariant like every other channel.  Append-only.
    AdaptiveResampleRoulette = 111,
    // dt_fix_2026_07: newborn residual-advance GS elastic streams.  The child
    // has no AMReX id until AddNParticles, so these streams are keyed on the
    // original tracked root and the checked 52-bit transient index packed by
    // RreaTryPackTransientRngIndex.  Append-only.
    NewbornElectronGsAngle = 112,
    NewbornElectronGsAzimuth = 113,
    NewbornElectronGsFewCount = 114,
    NewbornElectronGsFewScatter = 115,
    NewbornElectronGsFewAzimuth = 116,
    NewbornPositronGsAngle = 117,
    NewbornPositronGsAzimuth = 118,
    NewbornPositronGsFewCount = 119,
    NewbornPositronGsFewScatter = 120,
    NewbornPositronGsFewAzimuth = 121,
    // repeated_hazard_newborn_residual_2026_07: first and subsequent optical
    // depth/channel draws for every transient newborn.  These ids were
    // explicitly reserved for this upgrade and are now consumed as designed.
    NewbornCompetingOpticalDepth = 122,
    NewbornCompetingChannel = 123,
    // Repeated live-parent hazards use append-only channels; first-event
    // streams above remain numerically unchanged.
    ElectronContinuationOpticalDepth = 124,
    ElectronContinuationChannel = 125,
    PositronContinuationOpticalDepth = 126,
    PositronContinuationChannel = 127,
    PhotonContinuationOpticalDepth = 128,
    PhotonContinuationChannel = 129,

    // The Bhabha azimuth previously reused PositronBhabhaEnergy, kept
    // collision-free only by index offsets; it now owns its channel.
    PositronBhabhaAzimuth = 130,
};

class RreaRng {
public:
    static char const* Scheme() noexcept;
    static std::uint64_t Counter(RreaRngKey key) noexcept;
    static double Uniform01(RreaRngKey key) noexcept;
};

// The population-ceiling roulette's per-particle decision, extracted
// header-inline so the native smoke can pin it -- it previously lived only
// inside a WarpX member function, where no test could reach it, and a biased
// roulette silently corrupts the very avalanche population Coleman-Dwyer
// measures.
//
// Plain Horvitz-Thompson: each macro survives with p = 1/2 and a survivor's
// weight is boosted w -> w/p = 2w, so E[w'] = w PER PARTICLE and every
// weight-sum observable keeps its expectation exactly, with no orphan
// mechanism.  The kill decision deliberately depends only on the RNG key,
// never on the weight.  A population ceiling must roulette down, never
// abort; this is the entire per-particle rule the coupling's thin rounds
// apply.
struct RreaRouletteOutcome {
    bool kill = false;
    double boosted_weight = 0.0;  // 2w for a survivor, 0 for a kill
};

[[nodiscard]] inline RreaRouletteOutcome RreaAdaptiveResampleRouletteOutcome(
    std::uint64_t rng_seed,
    std::uint64_t rng_particle_id,
    std::uint64_t step,
    std::uint64_t thin_round,
    double weight) noexcept
{
    double const u = RreaRng::Uniform01(RreaRngKey{
        rng_seed,
        rng_particle_id,
        step,
        thin_round,
        static_cast<std::uint64_t>(
            RreaRngChannel::AdaptiveResampleRoulette)});
    RreaRouletteOutcome outcome;
    outcome.kill = u < 0.5;
    outcome.boosted_weight = outcome.kill ? 0.0 : 2.0 * weight;
    return outcome;
}

// The population controller's action selector, extracted header-inline so
// the native smoke can pin the hysteresis band (roulette-outcome precedent
// above): thinning engages strictly above 1.25x target, the split refill
// strictly below 0.5x target and only when a positive split floor is
// configured; the band between is a dead zone that prevents thrash.
// Deterministic, no RNG.
enum class RreaResampleAction { None, Thin, Split };

[[nodiscard]] inline RreaResampleAction RreaAdaptiveResampleAction(
    long count, long target, double split_min_weight) noexcept
{
    if (count > target + target / 4) {
        return RreaResampleAction::Thin;
    }
    if (count > 0 && count < target / 2 && split_min_weight > 0.0) {
        return RreaResampleAction::Split;
    }
    return RreaResampleAction::None;
}

// The split/refill rule for one macro: a parent at or above twice the
// split floor halves its weight and emits an identical clone.  Halving a
// normal double is exact, so parent + clone reconstruct the original
// weight bit-for-bit -- conservation is exact, not just in expectation --
// and the inclusive 2x-floor guard means children never fall below the
// configured floor (the injected seed weight in production, so splitting
// never dilutes macros below physical seed granularity).
struct RreaSplitOutcome {
    bool split = false;
    double child_weight = 0.0;  // parent's new weight AND the clone weight
};

[[nodiscard]] inline RreaSplitOutcome RreaAdaptiveResampleSplitOutcome(
    double weight, double split_min_weight) noexcept
{
    if (!(split_min_weight > 0.0) || weight < 2.0 * split_min_weight) {
        return RreaSplitOutcome{false, weight};
    }
    return RreaSplitOutcome{true, 0.5 * weight};
}

}  // namespace rrea::warpx

#endif
