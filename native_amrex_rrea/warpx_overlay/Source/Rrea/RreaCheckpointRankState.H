#ifndef RREA_CHECKPOINT_RANK_STATE_H_
#define RREA_CHECKPOINT_RANK_STATE_H_

#include <cstddef>
#include <cstdint>
#include <ios>
#include <limits>

namespace rrea::warpx {

struct RreaRankStatePayloadLayout
{
    bool valid = false;
    char const* error = "unknown rank-state layout error";
    std::size_t integer_count = 0;
    std::size_t real_count = 0;
    std::size_t integer_bytes = 0;
    std::size_t real_bytes = 0;
    std::size_t payload_bytes = 0;
};

// Validate every untrusted rank_state.bin dimension before an allocation,
// iterator offset, MPI count conversion, or stream-size conversion is made.
// The runtime writes one fixed-size registry row per rank, so zero dimensions
// are never a valid checkpoint representation.
inline RreaRankStatePayloadLayout RreaValidateRankStatePayloadLayout(
    std::uint64_t nprocs,
    std::uint64_t integer_fields_per_rank,
    std::uint64_t real_fields_per_rank,
    std::uint32_t real_size)
{
    RreaRankStatePayloadLayout result;
    if (nprocs == 0 || integer_fields_per_rank == 0
        || real_fields_per_rank == 0) {
        result.error = "rank count and per-rank field counts must be nonzero";
        return result;
    }
    if (real_size != 4U && real_size != 8U) {
        result.error = "unsupported Real element size";
        return result;
    }

    auto const size_max = std::numeric_limits<std::size_t>::max();
    auto const mpi_count_max = static_cast<std::uint64_t>(
        std::numeric_limits<int>::max());
    if (nprocs > static_cast<std::uint64_t>(size_max)
        || integer_fields_per_rank > static_cast<std::uint64_t>(size_max)
        || real_fields_per_rank > static_cast<std::uint64_t>(size_max)) {
        result.error = "rank-state dimension does not fit size_t";
        return result;
    }
    if (integer_fields_per_rank > mpi_count_max
        || real_fields_per_rank > mpi_count_max) {
        result.error = "per-rank field count does not fit the MPI int count";
        return result;
    }

    std::size_t const np = static_cast<std::size_t>(nprocs);
    std::size_t const ni = static_cast<std::size_t>(integer_fields_per_rank);
    std::size_t const nr = static_cast<std::size_t>(real_fields_per_rank);
    if (np > size_max / ni || np > size_max / nr) {
        result.error = "rank-state element-count multiplication overflow";
        return result;
    }
    result.integer_count = np * ni;
    result.real_count = np * nr;
    if (result.integer_count > static_cast<std::size_t>(mpi_count_max)
        || result.real_count > static_cast<std::size_t>(mpi_count_max)) {
        result.error = "rank-state collective element count does not fit int";
        return result;
    }
    if (result.integer_count > size_max / sizeof(std::uint64_t)
        || result.real_count > size_max / static_cast<std::size_t>(real_size)) {
        result.error = "rank-state payload byte-count multiplication overflow";
        return result;
    }
    result.integer_bytes = result.integer_count * sizeof(std::uint64_t);
    result.real_bytes = result.real_count * static_cast<std::size_t>(real_size);
    if (result.integer_bytes > size_max - result.real_bytes) {
        result.error = "rank-state payload byte-count addition overflow";
        return result;
    }
    result.payload_bytes = result.integer_bytes + result.real_bytes;
    auto const stream_max = static_cast<std::uintmax_t>(
        std::numeric_limits<std::streamsize>::max());
    if (static_cast<std::uintmax_t>(result.integer_bytes) > stream_max
        || static_cast<std::uintmax_t>(result.real_bytes) > stream_max
        || static_cast<std::uintmax_t>(result.payload_bytes) > stream_max) {
        result.error = "rank-state payload does not fit streamsize";
        return result;
    }

    result.valid = true;
    result.error = "";
    return result;
}

}  // namespace rrea::warpx

#endif
