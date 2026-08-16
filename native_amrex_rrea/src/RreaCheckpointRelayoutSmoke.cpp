// Pins for RreaFoldRankStateRow -- the rank-count fold behind the
// restart-epoch escalation (restart_epoch_2026_08).  Every fixture is
// hand-written with a hand-traced outcome; no golden was captured from the
// code under test.  The fixtures interleave the three fold classes with
// DISTINCT per-rank values so an off-by-one in the class table (a Max
// landing in a Sum stretch and vice versa) changes a checked number, not
// just a label.  The engine-side guarantee that the class table matches the
// registry order lives in the shared visitor plus the write-time police in
// WriteRankState, not here: this smoke pins the fold arithmetic itself.

#include "RreaCheckpointRankState.H"

#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using rrea::warpx::RreaFoldRankStateRow;
using rrea::warpx::RreaRankStateFoldClass;

void require(bool condition, std::string const& message)
{
    if (!condition) {
        throw std::runtime_error(message);
    }
}

// rules: [Replicated, Sum, Max, Sum] over 4 writer ranks.
// row r: [100, 10 + r, 2 * r, 1000 * (r + 1)]
std::vector<RreaRankStateFoldClass> const kRules = {
    RreaRankStateFoldClass::Replicated,
    RreaRankStateFoldClass::Sum,
    RreaRankStateFoldClass::Max,
    RreaRankStateFoldClass::Sum,
};

std::vector<std::uint64_t> fixture_rows()
{
    std::vector<std::uint64_t> all;
    for (std::uint64_t r = 0; r < 4; ++r) {
        all.push_back(100U);
        all.push_back(10U + r);
        all.push_back(2U * r);
        all.push_back(1000U * (r + 1U));
    }
    return all;
}

std::vector<std::uint64_t> fold_all_ranks(
    std::vector<std::uint64_t> const& all,
    std::uint64_t saved_np,
    std::uint64_t current_np)
{
    std::vector<std::uint64_t> folded(static_cast<std::size_t>(current_np) * 4U);
    for (std::uint64_t rank = 0; rank < current_np; ++rank) {
        auto const status = RreaFoldRankStateRow(
            all.data(), saved_np, current_np, rank, 4U,
            kRules.data(), kRules.size(),
            folded.data() + static_cast<std::size_t>(rank) * 4U);
        require(status.ok,
            "fold " + std::to_string(saved_np) + "->"
                + std::to_string(current_np) + " failed at rank "
                + std::to_string(rank) + ": " + status.error);
    }
    return folded;
}

void exercise_integer_folds()
{
    auto const all = fixture_rows();

    // Same-count fold is the historical slice, verbatim.
    auto const same = fold_all_ranks(all, 4U, 4U);
    require(same == all, "same-count fold must reproduce the stored rows");

    // Grow 4->8: surviving ranks keep their rows; new ranks get the fold
    // identity for Sum/Max and row 0 for Replicated.
    auto const grown = fold_all_ranks(all, 4U, 8U);
    for (std::size_t r = 0; r < 4; ++r) {
        for (std::size_t f = 0; f < 4; ++f) {
            require(grown[r * 4U + f] == all[r * 4U + f],
                "grow must keep surviving rank rows verbatim");
        }
    }
    for (std::size_t r = 4; r < 8; ++r) {
        require(grown[r * 4U + 0U] == 100U,
            "grow must replicate the global onto new ranks");
        require(grown[r * 4U + 1U] == 0U && grown[r * 4U + 2U] == 0U
                && grown[r * 4U + 3U] == 0U,
            "grow must start new ranks at the Sum/Max identity");
    }

    // Shrink 4->2: row r folds into rank r % 2.
    // rank 0 <- rows 0,2: [100, 10+12, max(0,4), 1000+3000]
    // rank 1 <- rows 1,3: [100, 11+13, max(2,6), 2000+4000]
    auto const shrunk = fold_all_ranks(all, 4U, 2U);
    std::vector<std::uint64_t> const expected_shrunk = {
        100U, 22U, 4U, 4000U,
        100U, 24U, 6U, 6000U,
    };
    require(shrunk == expected_shrunk, "shrink fold arithmetic is wrong");

    // Round trip 4->8->4 restores the original rows exactly: the grown
    // half-rows are identities, and row r + row r+4 lands back on rank r.
    auto const round = fold_all_ranks(grown, 8U, 4U);
    require(round == all, "4->8->4 round trip must be the identity");

    // Global observables survive every fold: total Sum, global Max.
    for (std::size_t f : {std::size_t{1}, std::size_t{3}}) {
        std::uint64_t original = 0;
        std::uint64_t after = 0;
        for (std::size_t r = 0; r < 4; ++r) {
            original += all[r * 4U + f];
        }
        for (std::size_t r = 0; r < 2; ++r) {
            after += shrunk[r * 4U + f];
        }
        require(original == after, "shrink must preserve the global sum");
    }
}

void exercise_rejections()
{
    auto all = fixture_rows();
    std::uint64_t out[4] = {};

    // Replicated misclassification tripwire: any bit difference between
    // stored rows of a Replicated field is an error naming the field.
    all[2U * 4U + 0U] = 101U;
    auto status = RreaFoldRankStateRow(
        all.data(), 4U, 2U, 0U, 4U, kRules.data(), kRules.size(), out);
    require(!status.ok && status.field == 0U,
        "a diverged Replicated field must fail naming index 0");
    all[2U * 4U + 0U] = 100U;

    // Rule table width must match the registry width.
    status = RreaFoldRankStateRow(
        all.data(), 4U, 2U, 0U, 4U, kRules.data(), kRules.size() - 1U, out);
    require(!status.ok, "a short rule table must be rejected");

    // The destination rank must exist in the new layout.
    status = RreaFoldRankStateRow(
        all.data(), 4U, 2U, 2U, 4U, kRules.data(), kRules.size(), out);
    require(!status.ok, "my_rank beyond current_nprocs must be rejected");

    // An integer Sum that would wrap is an error, not a silent wrap.
    all[0U * 4U + 1U] = std::numeric_limits<std::uint64_t>::max();
    all[2U * 4U + 1U] = 2U;
    status = RreaFoldRankStateRow(
        all.data(), 4U, 2U, 0U, 4U, kRules.data(), kRules.size(), out);
    require(!status.ok && status.field == 1U,
        "an integer Sum overflow must fail naming index 1");
}

void exercise_real_folds()
{
    std::vector<RreaRankStateFoldClass> const rules = {
        RreaRankStateFoldClass::Sum,
        RreaRankStateFoldClass::Replicated,
        RreaRankStateFoldClass::Max,
    };
    // row r: [0.5 * (r + 1), 3.25, 0.125 * r]
    std::vector<double> all;
    for (int r = 0; r < 4; ++r) {
        all.push_back(0.5 * (r + 1));
        all.push_back(3.25);
        all.push_back(0.125 * r);
    }
    double out[3] = {};
    auto status = RreaFoldRankStateRow(
        all.data(), 4U, 2U, 1U, 3U, rules.data(), rules.size(), out);
    require(status.ok, std::string("real shrink failed: ") + status.error);
    // rank 1 <- rows 1,3: [1.0 + 2.0, 3.25, max(0.125, 0.375)]
    require(out[0] == 3.0 && out[1] == 3.25 && out[2] == 0.375,
        "real shrink arithmetic is wrong");

    // Replicated equality is BIT equality: -0.0 vs 0.0 is a divergence.
    auto negzero = all;
    negzero[1U * 3U + 1U] = -0.0;
    status = RreaFoldRankStateRow(
        negzero.data(), 4U, 2U, 0U, 3U, rules.data(), rules.size(), out);
    require(!status.ok && status.field == 1U,
        "-0.0 against 0.0 in a Replicated field must fail bit equality");

    // A Sum that leaves the finite range is an error.
    auto huge = all;
    huge[0U * 3U + 0U] = std::numeric_limits<double>::infinity();
    status = RreaFoldRankStateRow(
        huge.data(), 4U, 2U, 0U, 3U, rules.data(), rules.size(), out);
    require(!status.ok && status.field == 0U,
        "a non-finite real Sum must fail naming index 0");
}

}  // namespace

int main()
{
    try {
        exercise_integer_folds();
        exercise_rejections();
        exercise_real_folds();
    } catch (std::exception const& error) {
        std::cerr << "rrea_checkpoint_relayout_smoke FAILED: " << error.what()
                  << "\n";
        return 1;
    }
    std::cout << "rrea_checkpoint_relayout_smoke passed\n";
    return 0;
}
