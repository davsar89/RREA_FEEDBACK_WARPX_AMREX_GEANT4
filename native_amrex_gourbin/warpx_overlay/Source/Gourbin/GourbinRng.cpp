#include "GourbinRng.H"

#include <limits>

namespace gourbin::warpx {

namespace {

std::uint64_t splitmix64(std::uint64_t value) noexcept
{
    value += 0x9e3779b97f4a7c15ULL;
    value = (value ^ (value >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    value = (value ^ (value >> 27U)) * 0x94d049bb133111ebULL;
    return value ^ (value >> 31U);
}

}  // namespace

char const* GourbinRng::Scheme() noexcept
{
    return "counter_splitmix64_v1";
}

std::uint64_t GourbinRng::Counter(GourbinRngKey key) noexcept
{
    std::uint64_t state = splitmix64(key.seed);
    state ^= splitmix64(key.particle_id + 0x100000001b3ULL);
    state ^= splitmix64(key.step + 0x9e3779b97f4a7c15ULL);
    state ^= splitmix64(key.interaction_index + 0xbf58476d1ce4e5b9ULL);
    state ^= splitmix64(key.channel_id + 0x94d049bb133111ebULL);
    return splitmix64(state);
}

double GourbinRng::Uniform01(GourbinRngKey key) noexcept
{
    constexpr double denom =
        static_cast<double>(std::numeric_limits<std::uint64_t>::max());
    return (static_cast<double>(Counter(key)) + 0.5) / (denom + 1.0);
}

}  // namespace gourbin::warpx
