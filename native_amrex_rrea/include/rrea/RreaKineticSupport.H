#ifndef RREA_KINETIC_SUPPORT_H
#define RREA_KINETIC_SUPPORT_H

// Shared pieces of the charged/photon collision kernels, which run on the
// host only: the failure exit, a non-owning span (C++17 has no std::span),
// the 64-bit mixer and the particle key.  Containers and algorithms are the
// standard library's.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <utility>
#include <vector>

namespace rrea {

// Working type for function-local arithmetic only.  Stored and exchanged
// records stay binary64 and must not depend on this alias.
using RreaKineticWide = long double;

[[noreturn]] inline void KineticFail(char const* message)
{
    std::fprintf(stderr, "RREA kinetic kernel rejected state: %s\n", message);
    std::abort();
}

template<class T> struct KineticSpan {
    T* ptr = nullptr;
    std::size_t length = 0;
    T* begin() const noexcept { return ptr; }
    T* end() const noexcept { return length ? ptr + length : ptr; }
    T* data() const noexcept { return ptr; }
    std::size_t size() const noexcept { return length; }
    bool empty() const noexcept { return length == 0; }
    T& operator[](std::size_t i) const noexcept { return ptr[i]; }
    T& front() const noexcept { return ptr[0]; }
    T& back() const noexcept { return ptr[length-1]; }
};

// splitmix64 (Steele, Lea & Flood 2014): the one 64-bit mixer behind the
// counter RNG, the rejection-sampler stream and the CIC support keys.
inline std::uint64_t splitmix64(std::uint64_t value) noexcept
{
    value += 0x9e3779b97f4a7c15ULL;
    value = (value ^ (value >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    value = (value ^ (value >> 27U)) * 0x94d049bb133111ebULL;
    return value ^ (value >> 31U);
}

namespace kinetic {
// The one particle key: folding the birth-rank cpu() into the id keeps per-rank
// id reuse from colliding RNG streams or staged parent removals.
inline std::uint64_t stable_particle_key(long long id, int cpu)
{
    return static_cast<std::uint64_t>(id < 0 ? -id : id)
        ^ (static_cast<std::uint64_t>(cpu) << 40);
}
} // kinetic
} // rrea
#endif
