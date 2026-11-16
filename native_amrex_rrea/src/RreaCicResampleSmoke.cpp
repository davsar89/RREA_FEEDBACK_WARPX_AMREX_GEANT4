// Native contract smoke for charge-exact CIC population thinning.

#include "RreaPopulationRecord.H"
#include "RreaRng.H"
#include "rrea/RreaSmokeRequire.H"
#include "rrea/RreaCicConservingResample.H"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using rrea::RreaCicResampleParticle;
using rrea::warpx::RreaAdaptiveResampleCicUniform;
using rrea::warpx::RreaAdaptiveResampleSpecies;

using rrea::smoke::require;

std::array<long double, 4> deposited_cells(
    std::vector<RreaCicResampleParticle> const& particles)
{
    std::array<long double, 4> cells{};
    for (auto const& particle : particles) {
        double const fr = particle.fraction_r;
        double const fz = particle.fraction_z;
        double const w = particle.weight;
        cells[0] += w * (1.0 - fr) * (1.0 - fz);
        cells[1] += w * fr * (1.0 - fz);
        cells[2] += w * (1.0 - fr) * fz;
        cells[3] += w * fr * fz;
    }
    return cells;
}

// Thinning must leave every deposited CIC cell charge unchanged to rounding.
void require_cells_unchanged(
    std::array<long double, 4> const& before,
    std::vector<RreaCicResampleParticle> const& particles,
    char const* message)
{
    auto const after = deposited_cells(particles);
    for (std::size_t cell = 0; cell < 4; ++cell) {
        long double const scale = std::max(1.0L, std::abs(before[cell]));
        require(
            std::abs(after[cell] - before[cell])
                <= 2048.0L * std::numeric_limits<double>::epsilon() * scale,
            message);
    }
}

std::size_t live_count(std::vector<RreaCicResampleParticle> const& particles)
{
    std::size_t live = 0;
    for (auto const& particle : particles) {
        live += particle.weight > 0.0 ? 1U : 0U;
    }
    return live;
}

std::vector<RreaCicResampleParticle> fixture()
{
    std::vector<RreaCicResampleParticle> particles;
    for (std::size_t i = 0; i < 19; ++i) {
        particles.push_back(RreaCicResampleParticle{
            0.03 + 0.91 * static_cast<double>((7 * i + 3) % 19) / 18.0,
            0.04 + 0.89 * static_cast<double>((11 * i + 5) % 19) / 18.0,
            0.25 + static_cast<double>((13 * i + 2) % 23) / 7.0});
    }
    return particles;
}

void exercise_exact_cic_conservation_and_reduction()
{
    auto particles = fixture();
    auto const before = deposited_cells(particles);
    std::size_t const before_count = live_count(particles);
    std::size_t const capacity =
        rrea::RreaCicResampleRemovalCapacity(particles);
    require(capacity == before_count - 4,
        "generic four-moment fixture must have CIC rank four");

    auto const result = rrea::RreaThinCicWeights(
        particles, capacity,
        [](std::size_t draw) {
            // Irrational rotation: deterministic open-interval uniforms that
            // exercise both null-space endpoints without involving the RNG
            // implementation under test in the conservation assertion.
            double const x = std::fmod(
                0.3141592653589793
                    + 0.6180339887498948 * static_cast<double>(draw),
                1.0);
            return x > 0.0 ? x : 0.5;
        });
    require(result.valid, "CIC thinning rejected a valid finite group");
    require(result.removed >= capacity,
        "CIC thinning did not realize the requested count reduction");
    require(live_count(particles) <= 4,
        "full CIC thinning left more particles than the constraint rank");

    require_cells_unchanged(before, particles, "one realization changed a deposited CIC cell charge");
    for (auto const& particle : particles) {
        require(std::isfinite(particle.weight) && particle.weight >= 0.0,
            "CIC thinning produced a negative or non-finite weight");
    }
}

// E[w'_i] = w_i for every particle and for a heterogeneous weight-linear
// observable (entry n), within seven standard errors.  A request above one
// fifth of the particles takes several passes, each with its own offset draw.
void exercise_per_particle_unbiasedness(
    std::vector<RreaCicResampleParticle> const& original,
    std::size_t request, std::size_t trials)
{
    long double const coefficient[5] = {-2.0L, 0.5L, 7.0L, -0.25L, 3.0L};
    std::size_t const n = original.size();
    std::vector<long double> sum(n + 1), sum_square(n + 1), expected(n + 1);
    for (std::size_t i = 0; i < n; ++i) {
        expected[i] = original[i].weight;
        expected[n] += coefficient[i % 5] * original[i].weight;
    }
    for (std::size_t trial = 0; trial < trials; ++trial) {
        auto particles = original;
        auto const result = rrea::RreaThinCicWeights(
            particles, request,
            [&](std::size_t draw) {
                return RreaAdaptiveResampleCicUniform(
                    0x91f5a17ULL + trial, 0x2bdc545d6b4b87ULL, 2560, draw,
                    RreaAdaptiveResampleSpecies::Electron);
            });
        require(result.valid && result.removed >= request,
            "unbiasedness fixture failed to realize its removal request");
        long double observable = 0.0L;
        for (std::size_t i = 0; i < n; ++i) {
            long double const w = particles[i].weight;
            sum[i] += w;
            sum_square[i] += w * w;
            observable += coefficient[i % 5] * w;
        }
        sum[n] += observable;
        sum_square[n] += observable * observable;
    }
    for (std::size_t i = 0; i <= n; ++i) {
        long double const mean = sum[i] / trials;
        long double const variance = std::max(
            0.0L, sum_square[i] / trials - mean * mean);
        require(
            std::abs(mean - expected[i])
                <= 7.0L * std::sqrt(variance / trials) + 2.0e-11L,
            "a particle weight or weight-linear observable is biased beyond seven standard errors");
    }
}

void exercise_removed_weight_spreads_over_the_support()
{
    // Removing 200 of 1000 unit weights is one pass of 200 disjoint blocks,
    // each keeping its weight 5 on at most four survivors: sum w^2 <= 5000 and
    // N_eff >= 200 in every realization (a survivor-keeping window gives ~70).
    std::vector<RreaCicResampleParticle> particles;
    for (double i = 1.0; i <= 1000.0; i += 1.0) {
        particles.push_back({0.02 + 0.96 * std::fmod(0.7548776662466927 * i, 1.0),
            0.02 + 0.96 * std::fmod(0.5698402909980532 * i, 1.0), 1.0});
    }
    auto const result = rrea::RreaThinCicWeights(
        particles, 200,
        [](std::size_t draw) {
            return RreaAdaptiveResampleCicUniform(
                77, 0x5eedULL, 3, draw, RreaAdaptiveResampleSpecies::Electron);
        });
    long double sum = 0.0L, sum_square = 0.0L;
    for (auto const& particle : particles) {
        sum += particle.weight;
        sum_square += particle.weight * particle.weight;
    }
    require(result.valid && live_count(particles) <= 800
            && sum * sum / sum_square >= 200.0L,
        "one-pass thinning concentrated the removed weight onto a few survivors");
}

void exercise_degenerate_and_boundary_supports()
{
    // Coincident particles give a rank-one CIC matrix.  The controller must
    // use that extra degeneracy rather than stopping mechanically at four.
    std::vector<RreaCicResampleParticle> coincident{
        {0.5, 0.0, 0.5},
        {0.5, 0.0, 0.75},
        {0.5, 0.0, 1.25},
        {0.5, 0.0, 2.0},
        {0.5, 0.0, 3.5},
        {0.5, 0.0, 5.0},
    };
    auto const before = deposited_cells(coincident);
    std::size_t const capacity =
        rrea::RreaCicResampleRemovalCapacity(coincident);
    require(capacity == coincident.size() - 1,
        "coincident CIC columns must expose rank-one removal capacity");
    auto const result = rrea::RreaThinCicWeights(
        coincident, capacity,
        [](std::size_t draw) {
            return draw % 2 == 0 ? 0.25 : 0.75;
        });
    require(result.valid && live_count(coincident) == 1,
        "rank-one CIC group did not thin to one representative");
    require_cells_unchanged(before, coincident, "degenerate CIC group changed a deposited cell charge");

    std::vector<RreaCicResampleParticle> rank_two;
    std::vector<RreaCicResampleParticle> rank_three;
    for (std::size_t i = 0; i < 7; ++i) {
        double const x = 0.08 + 0.13 * static_cast<double>(i);
        rank_two.push_back({x, 0.25, 1.0 + 0.2 * i});
        rank_three.push_back({x, x, 0.8 + 0.3 * i});
    }
    require(
        rrea::RreaCicResampleRemovalCapacity(rank_two)
            == rank_two.size() - 2,
        "constant-z CIC columns must expose rank-two capacity");
    require(
        rrea::RreaCicResampleRemovalCapacity(rank_three)
            == rank_three.size() - 3,
        "diagonal CIC columns must expose rank-three capacity");
    auto const rank_two_before = deposited_cells(rank_two);
    auto const rank_two_result = rrea::RreaThinCicWeights(
        rank_two, 2,
        [](std::size_t draw) { return draw == 0 ? 0.23 : 0.71; });
    require(rank_two_result.valid && rank_two_result.removed >= 2
            && live_count(rank_two) <= 5,
        "partial removal request did not reduce a rank-two group");
    require_cells_unchanged(rank_two_before, rank_two, "partial rank-two reduction changed a CIC cell charge");

    // fr=1/2 is the raw support immediately below/above the RZ axis for a
    // particle at r=0; fz=0 is an exact cell-center/boundary shape endpoint.
    // Preserve the raw four entries before WarpX folds the radial ghost into
    // cell zero or drops a physical-z ghost contribution.
    std::vector<RreaCicResampleParticle> axis_boundary{
        {0.5, 0.0, 0.9},
        {0.5, 0.2, 1.1},
        {0.5, 0.4, 1.4},
        {0.5, 0.6, 1.8},
        {0.5, 0.8, 2.2},
    };
    auto const axis_before = deposited_cells(axis_boundary);
    auto const axis_result = rrea::RreaThinCicWeights(
        axis_boundary,
        rrea::RreaCicResampleRemovalCapacity(axis_boundary),
        [](std::size_t draw) { return draw % 2 == 0 ? 0.37 : 0.63; });
    require(axis_result.valid && axis_result.removed > 0,
        "axis/boundary raw-support group did not thin");
    require_cells_unchanged(axis_before, axis_boundary, "axis/boundary raw CIC contribution changed");
}

// A draw reused by another species, at the next control step, on another
// support or for the next reduction would correlate thinning events that must
// be independent.
void exercise_rng_separation()
{
    using Species = RreaAdaptiveResampleSpecies;
    auto const draw = [](std::uint64_t seed, std::uint64_t group, std::uint64_t step,
                         std::uint64_t reduction, Species species = Species::Electron) {
        return RreaAdaptiveResampleCicUniform(seed, group, step, reduction, species);
    };
    double const electron = draw(9001, 42, 7, 3);
    double const positron = draw(9001, 42, 7, 3, Species::Positron);
    double const photon = draw(9001, 42, 7, 3, Species::Photon);
    require(electron == draw(9001, 42, 7, 3),
        "CIC resampling RNG is not deterministic for a fixed group key");
    require(electron != positron && electron != photon && positron != photon,
        "two species' CIC resampling reused the same RNG stream");
    require(draw(9002, 42, 7, 3) != electron && draw(9001, 43, 7, 3) != electron
            && draw(9001, 42, 8, 3) != electron && draw(9001, 42, 7, 4) != electron,
        "CIC resampling reused a draw across seeds, supports, steps or reductions");
    require(electron > 0.0 && electron < 1.0
            && positron > 0.0 && positron < 1.0 && photon > 0.0 && photon < 1.0,
        "CIC resampling RNG escaped the open unit interval");
}

// A photon stratum is one block of cells, one sign of uz and one energy
// binade.  Thinning it through the production planner must keep photon number,
// energy and both vertical fluxes, recomputed here from the momenta.  ux is the
// transverse momentum; the record takes it turned by an azimuth of i radians.
void exercise_photon_strata()
{
    rrea::warpx::PopulationRecordBuilder record;
    record.dx[0] = record.dx[1] = 5.0;
    record.photon = true;
    auto const frac = [](double x) { return x - std::floor(x); };
    struct Photon { double r, z, ux, uz, weight; };
    std::vector<Photon> photons;
    std::vector<rrea::RreaGlobalCicParticle> particles;
    auto const other_stratum = [&](double r, double z, double ux, double uz) {
        auto const p = record(r, z, ux, 0.0, uz, 0.0, 1.0, false, 0, 0);
        return p.support_r != particles.front().support_r
            || p.support_z != particles.front().support_z;
    };
    for (std::size_t i = 0; i < 40; ++i) {
        double const t = static_cast<double>(i);
        double const energy = 1.1e6 * (1.0 + 0.85 * frac(0.618 * t));  // inside one binade
        double const mu = 0.05 + 0.9 * frac(0.755 * t);
        photons.push_back({10.0 + 580.0 * frac(0.570 * t), 10.0 + 580.0 * frac(0.325 * t),
            energy * std::sqrt(1.0 - mu * mu), energy * mu, 0.5 + 3.0 * frac(0.137 * t)});
        auto const& p = photons.back();
        particles.push_back(record(p.r, p.z, p.ux * std::cos(t), p.ux * std::sin(t), p.uz,
            0.0, p.weight, false, 0, i));
        require(!other_stratum(p.r, p.z, p.ux, p.uz),
            "photons of one block, direction and binade landed in two strata");
    }
    auto const& p = photons.front();
    require(other_stratum(p.r + 640.0, p.z, p.ux, p.uz)
            && other_stratum(p.r, p.z + 640.0, p.ux, p.uz)
            && other_stratum(p.r, p.z, 2.0 * p.ux, 2.0 * p.uz)
            && other_stratum(p.r, p.z, p.ux, -p.uz),
        "photon strata did not separate block, energy binade or direction");
    require(record(17.5, 27.5, p.ux, 0.0, p.uz, 0.0, 1.0, false, 0, 0).phase == 39,
        "a stratum is not ordered by the Morton index of the cell (3, 5)");

    auto const moments = [&]() {
        std::array<long double, 4> sum{};
        for (auto const& photon : photons) {
            long double const energy = std::hypot(photon.ux, photon.uz);
            sum[0] += photon.weight;
            sum[1] += photon.weight * energy;
            sum[2] += photon.weight * photon.uz / energy;
            sum[3] += photon.weight * photon.uz;
        }
        return sum;
    };
    auto const before = moments();
    auto const plan = rrea::RreaPlanGlobalCicThinning<double>(
        particles, 25, 0x70686f746f6eULL,
        [](std::uint64_t group, std::size_t reduction) {
            return RreaAdaptiveResampleCicUniform(
                77, group, 3, reduction, RreaAdaptiveResampleSpecies::Photon);
        });
    require(plan.valid() && plan.removed >= 15 && plan.updates.size() == photons.size(),
        "photon stratum did not thin to its target");
    for (auto const& update : plan.updates) {
        photons[update.stable_id].weight = update.stored_weight;
    }
    auto const after = moments();
    for (std::size_t m = 0; m < 4; ++m) {
        require(std::abs(after[m] - before[m]) <= 1.0e-12L * std::abs(before[m]),
            "photon thinning changed number, energy or a vertical flux");
    }

    // Equal energies leave rank 2, and here the null move zeroes two weights at
    // once: a conservative plan may remove more than the rank-based capacity.
    std::vector<rrea::RreaGlobalCicParticle> tie(3);
    for (int i = 0; i < 3; ++i) {
        tie[i].phase = i;
        tie[i].stable_id = static_cast<std::uint64_t>(i);
        tie[i].fraction_z = std::array<double, 3>{0.0, 1.0, 0.5}[i];
        tie[i].weight = 1.0;
    }
    auto const tied = rrea::RreaPlanGlobalCicThinning<double>(
        tie, 2, 0, [](std::uint64_t, std::size_t) { return 0.2; });
    require(tied.valid() && tied.capacity == 1 && tied.removed == 2
            && tied.updates[2].stored_weight == 3.0,
        "a two-weight tie was not planned as one conservative move");
}

// Blocks of five hold neighbours in the momentum order of the records and are
// spread over it; a request is shared among supports in proportion to capacity.
void exercise_block_order_and_request_share()
{
    rrea::warpx::PopulationRecordBuilder charged;
    charged.dx[0] = charged.dx[1] = 5.0;
    auto const phase = [&](double ux, double uy, double uz, double theta) {
        return charged(7.0, 7.0, ux, uy, uz, theta, 1.0, false, 0, 0).phase;
    };
    require(phase(9.0, 0.0, -9.0, 0.0) < phase(-1.0e-3, 0.0, 1.0e-3, 0.0)
            && phase(-9.0, 0.0, 1.0, 0.0) < phase(1.0e-3, 0.0, 1.0, 0.0)
            && phase(1.0, 0.0, 1.0, 0.0) < phase(1.0, 0.0, 1.001, 0.0)
            && phase(0.0, 0.0, 1.9, 0.0) < phase(0.0, 0.0, 2.1, 0.0)
            && phase(-1.0, 1.0, 1.0, 1.5707963267948966) == phase(1.0, -1.0, 1.0, 0.0),
        "charged records are not ordered by the signs of uz and of the radial ur, then |u|");

    // Twenty particles of two momentum classes interleaved in id order, two
    // removals, offset draw 0.15: the blocks start at positions 3 and 13 of the
    // momentum order, which hold the even ids 6..14 and the odd ids 7..15.
    std::vector<rrea::RreaGlobalCicParticle> mixed;
    for (std::size_t i = 0; i < 20; ++i) {
        mixed.push_back({0, 0, static_cast<int>(i % 2), 0, i,
            std::fmod(0.7548776662466927 * (i + 1.0), 1.0),
            std::fmod(0.5698402909980532 * (i + 1.0), 1.0), 1.0, false});
    }
    auto const plan = rrea::RreaPlanGlobalCicThinning<double>(mixed, 18, 0,
        [](std::uint64_t, std::size_t draw) { return draw == 0 ? 0.15 : 0.4; });
    std::size_t outside = 0, removed[2] = {0, 0};
    for (auto const& update : plan.updates) {
        outside += (update.stable_id < 6 || update.stable_id > 15)
            && update.stored_weight != 1.0 ? 1U : 0U;
        removed[update.stable_id % 2] += update.stored_weight == 0.0 ? 1U : 0U;
    }
    require(plan.valid() && outside == 0 && removed[0] == 1 && removed[1] == 1,
        "the blocks of a pass are not momentum neighbours spread evenly from the drawn offset");

    struct Support { std::uint64_t capacity, request; };
    std::vector<Support> supports{{10, 0}, {0, 0}, {30, 0}, {5, 0}, {60, 0}};
    require(rrea::RreaShareThinningRequest(supports, 52, 105) == 0
            && supports[0].request == 5 && supports[1].request == 0
            && supports[2].request == 15 && supports[3].request == 3
            && supports[4].request == 29
            && rrea::RreaShareThinningRequest(supports, 106, 105) == 1
            && supports[4].request == 60,
        "a thinning request was not shared in proportion to capacity");
}

std::vector<rrea::RreaGlobalCicParticle> global_fixture()
{
    std::vector<rrea::RreaGlobalCicParticle> particles;
    auto const local = fixture();
    for (std::size_t i = 0; i < local.size(); ++i) {
        particles.push_back(rrea::RreaGlobalCicParticle{
            17, -4, static_cast<int>(i % 5), static_cast<int>(i % 3),
            1000U + i, local[i].fraction_r, local[i].fraction_z,
            local[i].weight, i >= 15});
    }
    return particles;
}

auto deterministic_global_plan(
    std::vector<rrea::RreaGlobalCicParticle> const& particles,
    std::size_t target)
{
    return rrea::RreaPlanGlobalCicThinning<double>(
        particles, target, 0x656c656374726f6eULL,
        [](std::uint64_t group, std::size_t reduction) {
            double const value = std::fmod(
                0.2718281828459045
                    + 0.6180339887498948 * static_cast<double>(reduction)
                    + static_cast<double>(group & 255U) / 521.0,
                1.0);
            return value > 0.0 ? value : 0.5;
        });
}

void exercise_global_candidate_capacity_and_floor()
{
    auto particles = global_fixture();
    std::vector<RreaCicResampleParticle> rank0;
    std::vector<RreaCicResampleParticle> rank1;
    for (std::size_t i = 0; i < 5; ++i) {
        auto const& p = particles[i];
        auto& local = i < 3 ? rank0 : rank1;
        local.push_back({p.fraction_r, p.fraction_z, p.weight});
    }
    require(rrea::RreaCicResampleRemovalCapacity(rank0) == 0
            && rrea::RreaCicResampleRemovalCapacity(rank1) == 0,
        "rank-local fragments unexpectedly had CIC capacity");
    auto five = std::vector<rrea::RreaGlobalCicParticle>(
        particles.begin(), particles.begin() + 5);
    five.back().candidate = true;
    auto const candidate_plan = deterministic_global_plan(five, 4);
    require(candidate_plan.valid() && candidate_plan.capacity == 1
            && candidate_plan.geometric_floor == 4
            && candidate_plan.removed >= 1,
        "global survivor-plus-candidate support did not expose its true capacity");

    // The geometric floor is the rank of the support's CIC columns: coincident
    // particles span one column, five generic ones span all four.
    std::vector<rrea::RreaGlobalCicParticle> coincident{
        {1, 2, 0, 0, 1, 0.5, 0.5, 1.0, false},
        {1, 2, 0, 1, 2, 0.5, 0.5, 2.0, true},
        {1, 2, 0, 2, 3, 0.5, 0.5, 3.0, false}};
    std::vector<rrea::RreaGlobalCicParticle> generic{
        {8, 9, 0, 0, 4, 0.1, 0.2, 1.0, false},
        {8, 9, 0, 1, 5, 0.7, 0.1, 1.0, false},
        {8, 9, 0, 2, 6, 0.2, 0.8, 1.0, false},
        {8, 9, 0, 3, 7, 0.9, 0.7, 1.0, false},
        {8, 9, 0, 0, 8, 0.4, 0.3, 1.0, true}};
    auto const coincident_plan = deterministic_global_plan(coincident, 3);
    auto const generic_plan = deterministic_global_plan(generic, 5);
    require(coincident_plan.valid() && coincident_plan.geometric_floor == 1
            && coincident_plan.capacity == 2
            && generic_plan.valid() && generic_plan.geometric_floor == 4
            && generic_plan.capacity == 1,
        "global CIC geometric floor did not equal the support rank");
}

void exercise_decomposition_invariance_and_atomic_rejection()
{
    auto first = global_fixture();
    auto second = first;
    std::reverse(second.begin(), second.end());
    for (std::size_t i = 0; i < second.size(); ++i) {
        second[i].source_rank = static_cast<int>((2 * i + 1) % 4);
    }
    auto const plan_a = deterministic_global_plan(first, 7);
    auto const plan_b = deterministic_global_plan(second, 7);
    require(plan_a.valid() && plan_b.valid()
            && plan_a.capacity == plan_b.capacity
            && plan_a.geometric_floor == plan_b.geometric_floor
            && plan_a.removed == plan_b.removed
            && plan_a.updates.size() == plan_b.updates.size(),
        "global CIC plan changed under an MPI decomposition permutation");
    for (std::size_t i = 0; i < plan_a.updates.size(); ++i) {
        require(plan_a.updates[i].stable_id == plan_b.updates[i].stable_id
                && plan_a.updates[i].stored_weight
                    == plan_b.updates[i].stored_weight,
            "global CIC weights depended on source rank or input order");
    }

    auto const rejected = rrea::RreaPlanGlobalCicThinning<double>(
        first, 7, 99,
        [](std::uint64_t, std::size_t) { return 0.0; });
    require(!rejected.valid() && rejected.updates.empty(),
        "invalid global CIC draw did not reject the complete plan atomically");
}

void exercise_stored_particle_moment_preflight()
{
    std::vector<RreaCicResampleParticle> before{
        {0.08, 0.16, 0.7}, {0.77, 0.13, 1.3}, {0.21, 0.82, 2.1},
        {0.91, 0.68, 3.4}, {0.47, 0.43, 5.2}};
    auto planned = before;
    auto const result = rrea::RreaThinCicWeights(
        planned, 1, [](std::size_t) { return 0.37; });
    require(result.valid && result.removed >= 1,
        "stored-moment fixture could not produce a valid plan");
    std::vector<double> stored_double;
    require(rrea::RreaRoundAndVerifyCicWeights(
                before, planned, stored_double)
            && stored_double.size() == before.size(),
        "double ParticleReal rounding failed a charge-exact CIC plan");
    std::vector<float> stored_float;
    require(!rrea::RreaRoundAndVerifyCicWeights(
                before, planned, stored_float)
            && stored_float.empty(),
        "lower-precision stored weights bypassed the deposited-moment preflight");
}

}  // namespace

int main()
{
    try {
        exercise_exact_cic_conservation_and_reduction();
        exercise_per_particle_unbiasedness(
            {{0.08, 0.16, 0.7}, {0.77, 0.13, 1.3}, {0.21, 0.82, 2.1},
             {0.91, 0.68, 3.4}, {0.47, 0.43, 5.2}},
            1, 120000);
        exercise_per_particle_unbiasedness(fixture(), 9, 40000);
        exercise_removed_weight_spreads_over_the_support();
        exercise_degenerate_and_boundary_supports();
        exercise_rng_separation();
        exercise_photon_strata();
        exercise_block_order_and_request_share();
        exercise_global_candidate_capacity_and_floor();
        exercise_decomposition_invariance_and_atomic_rejection();
        exercise_stored_particle_moment_preflight();
    } catch (std::exception const& error) {
        std::cerr << "RREA CIC resample smoke failed: " << error.what() << '\n';
        return 1;
    }
    std::cout << "RREA CIC resample smoke passed\n";
    return 0;
}
