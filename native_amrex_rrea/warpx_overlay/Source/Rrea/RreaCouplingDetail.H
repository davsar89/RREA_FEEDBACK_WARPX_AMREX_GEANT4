#ifndef RREA_COUPLING_DETAIL_H
#define RREA_COUPLING_DETAIL_H

// Shared file-local helpers and version constants for the checkpoint,
// diagnostics, continuity-fixture and core RreaWarpXCoupling translation units.

#include <AMReX.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_REAL.H>
#include <AMReX_Utility.H>

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

namespace rrea::warpx::detail {

inline char constexpr checkpoint_complete_marker[] = "rrea_checkpoint_v2\n";
// Schema 9 includes realized and weighted E/N diagnostics, closure endpoint
// activity, net-chord current/continuity ledgers, material stiffness/substeps,
// particle effective sample size and exact-CIC capacity/geometric floors.
inline int constexpr checkpoint_reduced_diagnostic_schema_version = 9;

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

// Defined in RreaWarpXCoupling.cpp (they lean on its file-local state).
amrex::Real photon_species_energy(std::string const& name);
void validate_rrea_external_field_contract(
    std::string const& electron_species,
    std::string const& photon_species,
    std::string const& positron_species);

}  // namespace rrea::warpx::detail

#endif  // RREA_COUPLING_DETAIL_H
