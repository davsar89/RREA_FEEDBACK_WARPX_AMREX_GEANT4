#ifndef RREA_COUPLING_DETAIL_H
#define RREA_COUPLING_DETAIL_H

// Helpers shared by the RreaWarpXCoupling translation units, and the
// checkpoint COMPLETE marker.

#include <AMReX.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_REAL.H>
#include <AMReX_Utility.H>
#include <AMReX_Vector.H>

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <fstream>
#include <iterator>
#include <limits>
#include <string>
#include <vector>

class WarpXParticleContainer;

namespace rrea::warpx::detail {

inline char constexpr checkpoint_complete_marker[] = "rrea_checkpoint_v2\n";

inline std::string lower_copy(std::string value)
{
    std::transform(
        value.begin(),
        value.end(),
        value.begin(),
        [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return value;
}

inline std::string join_path(std::string const& parent, std::string const& child)
{
    if (parent.empty()) {
        return child;
    }
    char const last = parent.back();
    if (last == '/' || last == '\\') {
        return parent + child;
    }
    return parent + "/" + child;
}

inline void collective_create_dir_all(std::string const& dir)
{
    constexpr int permission_flag_rwxrxrx = 0755;
    if (amrex::ParallelDescriptor::IOProcessor()) {
        if (!amrex::UtilCreateDirectory(dir, permission_flag_rwxrxrx)) {
            amrex::CreateDirectoryFailed(dir);
        }
    }
    amrex::ParallelDescriptor::Barrier();
}

inline std::string read_binary_file(std::string const& path)
{
    std::ifstream input(path, std::ios::binary);
    if (!input) {
        amrex::Abort("RREA checkpoint could not open required file: " + path);
    }
    return std::string(
        (std::istreambuf_iterator<char>(input)),
        std::istreambuf_iterator<char>());
}

inline bool dynamic_regrid_requested()
{
    amrex::ParmParse pp("amr");
    amrex::Vector<int> intervals;
    pp.queryarr("regrid_int", intervals);
    return std::any_of(
        intervals.begin(), intervals.end(), [](int value) { return value >= 0; });
}

// Batched allreduce: one collective per vector instead of one per scalar.
inline void global_vector_sum(std::vector<amrex::Real>& values)
{
    if (values.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        amrex::Abort("RREA vector reduction exceeds AMReX int count limit");
    }
    if (!values.empty()) {
        amrex::ParallelDescriptor::ReduceRealSum(
            values.data(), static_cast<int>(values.size()));
    }
}

inline std::uint64_t global_count_sum(std::uint64_t value)
{
    amrex::Long reduced = static_cast<amrex::Long>(value);
    amrex::ParallelDescriptor::ReduceLongSum(reduced);
    return static_cast<std::uint64_t>(reduced);
}

// Largest live macro weight over the named species, in physical electrons;
// the continuity gate's absolute allowance scales with it.  Defined in
// RreaCouplingDiagnostics.cpp, beside the particle census.
amrex::Real maximum_represented_charge_e(
    std::array<std::string, 3> const& names);

// One AddNParticles batch, the only way RREA inserts macroparticles: positions,
// proper velocities, weights and the electron-counted flag (stored where the
// species carries that attribute; other runtime reals start at zero).
// unique_particles = 0 partitions a replicated list across ranks (scheduled
// seeds); 1 adds each rank's own particles.
struct RreaParticleBatch {
    amrex::Vector<amrex::ParticleReal> x, y, z, ux, uy, uz, weight, counted;
};
void add_particle_batch(
    WarpXParticleContainer& species, RreaParticleBatch const& batch, int unique_particles);

// Defined in RreaWarpXCoupling.cpp / RreaCouplingConfig.cpp respectively.
amrex::Real photon_species_energy(std::string const& name);
void validate_rrea_external_field_contract(
    std::string const& electron_species,
    std::string const& photon_species,
    std::string const& positron_species);

}  // namespace rrea::warpx::detail

#endif  // RREA_COUPLING_DETAIL_H
