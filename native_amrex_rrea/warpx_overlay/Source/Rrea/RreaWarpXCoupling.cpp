#include "RreaWarpXCoupling.H"

#include "RreaRng.H"

#include "rrea/RreaConstants.H"
#include "rrea/RreaDebugOptions.H"

#include "Fields.H"
#include "Particles/MultiParticleContainer.H"
#include "Particles/WarpXParticleContainer.H"
#include "WarpX.H"

#include <ablastr/fields/MultiFabRegister.H>
#include <ablastr/profiler/ProfilerWrapper.H>

#include <AMReX_Array4.H>
#include <AMReX_BLassert.H>
#include <AMReX_Loop.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <AMReX_Utility.H>
#include <AMReX_VisMF.H>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace rrea::warpx {

namespace {

bool query_bool(amrex::ParmParse& pp, char const* name, bool value)
{
    int parsed = value ? 1 : 0;
    pp.query(name, parsed);
    return parsed != 0;
}

std::string lower_copy(std::string value)
{
    std::transform(
        value.begin(),
        value.end(),
        value.begin(),
        [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return value;
}

template <typename T>
void query_real(amrex::ParmParse& pp, char const* name, T& value)
{
    amrex::Real parsed = static_cast<amrex::Real>(value);
    pp.query(name, parsed);
    value = static_cast<T>(parsed);
}

bool same_layout(amrex::MultiFab const& lhs, amrex::MultiFab const& rhs)
{
    return lhs.boxArray().ixType() == rhs.boxArray().ixType()
        && lhs.boxArray().size() == rhs.boxArray().size()
        && lhs.boxArray() == rhs.boxArray()
        && lhs.DistributionMap() == rhs.DistributionMap()
        && lhs.nComp() == rhs.nComp();
}

std::string join_path(std::string const& parent, std::string const& child)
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

void create_dir_all(std::string const& dir)
{
    constexpr int permission_flag_rwxrxrx = 0755;
    if (amrex::ParallelDescriptor::IOProcessor()) {
        if (!amrex::UtilCreateDirectory(dir, permission_flag_rwxrxrx)) {
            amrex::CreateDirectoryFailed(dir);
        }
    }
    amrex::ParallelDescriptor::Barrier();
}

amrex::Real electron_proper_velocity_from_kinetic_ev(amrex::Real kinetic_energy_eV)
{
    static constexpr amrex::Real electron_rest_energy_eV = 510998.95000;
    static constexpr amrex::Real c_m_per_s = 299792458.0;
    if (kinetic_energy_eV <= amrex::Real(0.0)) {
        return amrex::Real(0.0);
    }
    amrex::Real const gamma = amrex::Real(1.0) + kinetic_energy_eV / electron_rest_energy_eV;
    return c_m_per_s * std::sqrt(amrex::max(gamma * gamma - amrex::Real(1.0), amrex::Real(0.0)));
}

std::string step_dir_name(int step)
{
    std::ostringstream stream;
    stream << "step" << std::setw(6) << std::setfill('0') << step;
    return stream.str();
}

std::vector<std::string> split_csv_line(std::string const& line)
{
    std::vector<std::string> fields;
    std::string current;
    bool in_quotes = false;
    for (char const ch : line) {
        if (ch == '"') {
            in_quotes = !in_quotes;
        } else if (ch == ',' && !in_quotes) {
            fields.push_back(current);
            current.clear();
        } else {
            current.push_back(ch);
        }
    }
    fields.push_back(current);
    return fields;
}

int column_index(
    std::vector<std::string> const& columns,
    std::string const& name,
    int fallback)
{
    for (int i = 0; i < static_cast<int>(columns.size()); ++i) {
        if (columns[i] == name) {
            return i;
        }
    }
    return fallback;
}

amrex::Real sum_field(amrex::MultiFab const& mf)
{
    return mf.sum(0, false);
}

amrex::Real max_field(amrex::MultiFab const& mf)
{
    return mf.max(0, 0, false);
}

amrex::Real min_field(amrex::MultiFab const& mf)
{
    return mf.min(0, 0, false);
}

amrex::Real global_real_sum(amrex::Real value)
{
    amrex::ParallelDescriptor::ReduceRealSum(value);
    return value;
}

amrex::Real global_real_max(amrex::Real value)
{
    amrex::ParallelDescriptor::ReduceRealMax(value);
    return value;
}

amrex::Real global_real_min(amrex::Real value)
{
    amrex::ParallelDescriptor::ReduceRealMin(value);
    return value;
}

amrex::Real nonnegative_finite(amrex::Real value) noexcept
{
    return std::isfinite(static_cast<double>(value))
        ? amrex::max(value, amrex::Real(0.0))
        : amrex::Real(0.0);
}

std::uint64_t global_count_sum(std::uint64_t value)
{
    amrex::Long reduced = static_cast<amrex::Long>(value);
    amrex::ParallelDescriptor::ReduceLongSum(reduced);
    return static_cast<std::uint64_t>(reduced);
}

void global_vector_sum(std::vector<amrex::Real>& values)
{
    if (!values.empty()) {
        if (values.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
            amrex::Abort("RREA vector reduction exceeds AMReX int count limit");
        }
        amrex::ParallelDescriptor::ReduceRealSum(
            values.data(),
            static_cast<int>(values.size()));
    }
}

void copy_multifab_to_dense_domain(
    amrex::MultiFab const& mf,
    amrex::Geometry const& geom,
    std::vector<amrex::Real>& values,
    int i_lo,
    int j_lo,
    int nr,
    int nz)
{
    auto const domain = geom.Domain();
    for (amrex::MFIter mfi(mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto bx = mfi.validbox() & domain;
        if (!bx.ok()) {
            continue;
        }
        auto const arr = mf.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            amrex::ignore_unused(k);
#if (AMREX_SPACEDIM < 2)
            amrex::ignore_unused(j);
            int const jj = 0;
#else
            int const jj = j;
#endif
            int const ir = i - i_lo;
            int const iz = jj - j_lo;
            if (ir < 0 || ir >= nr || iz < 0 || iz >= nz) {
                return;
            }
            std::size_t const index =
                static_cast<std::size_t>(iz) * static_cast<std::size_t>(nr)
                + static_cast<std::size_t>(ir);
            values[index] = arr(i, j, k);
        });
    }
}

amrex::Real cell_volume_rz(amrex::Geometry const& geom, int i, int j)
{
    amrex::ignore_unused(j);
    static constexpr amrex::Real pi = amrex::Real(3.141592653589793238462643383279502884);
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    amrex::Real const r_outer =
        plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(1.0)) * dx[0];
    amrex::Real const r_inner =
        amrex::max(amrex::Real(0.0), plo[0] + static_cast<amrex::Real>(i) * dx[0]);
#if (AMREX_SPACEDIM >= 2)
    amrex::Real const dz = dx[1];
#else
    amrex::Real const dz = amrex::Real(1.0);
#endif
    return pi * (r_outer * r_outer - r_inner * r_inner) * dz;
}

amrex::Real volume_integral_rz(amrex::MultiFab const& mf, amrex::Geometry const& geom)
{
    amrex::Real local = amrex::Real(0.0);
    for (amrex::MFIter mfi(mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        // Clip to the physical domain: the nodal-tagged coupled grids carry
        // one extra (inert) row beyond ProbHi that must not count as volume.
        auto const bx = mfi.validbox() & geom.Domain();
        if (!bx.ok()) {
            continue;
        }
        auto const arr = mf.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            local += arr(i, j, k) * cell_volume_rz(geom, i, j);
        });
    }
    amrex::ParallelDescriptor::ReduceRealSum(local);
    return local;
}

amrex::Real video_bin_volume_rz(
    int ir,
    int nr,
    int nz,
    amrex::Real r_min_m,
    amrex::Real r_max_m,
    amrex::Real z_min_m,
    amrex::Real z_max_m)
{
    static constexpr amrex::Real pi = amrex::Real(3.141592653589793238462643383279502884);
    amrex::ignore_unused(nz);
    amrex::Real const dr = (r_max_m - r_min_m) / static_cast<amrex::Real>(nr);
    amrex::Real const dz = (z_max_m - z_min_m) / static_cast<amrex::Real>(nz);
    amrex::Real const r_inner = r_min_m + static_cast<amrex::Real>(ir) * dr;
    amrex::Real const r_outer = r_inner + dr;
    return pi * (r_outer * r_outer - r_inner * r_inner) * dz;
}

amrex::Real rz_overlap_volume(
    amrex::Real r0,
    amrex::Real r1,
    amrex::Real z0,
    amrex::Real z1)
{
    static constexpr amrex::Real pi = amrex::Real(3.141592653589793238462643383279502884);
    amrex::Real const r_inner = amrex::max(amrex::Real(0.0), amrex::min(r0, r1));
    amrex::Real const r_outer = amrex::max(r0, r1);
    amrex::Real const dz = amrex::max(amrex::Real(0.0), z1 - z0);
    if (r_outer <= r_inner || dz <= amrex::Real(0.0)) {
        return amrex::Real(0.0);
    }
    return pi * (r_outer * r_outer - r_inner * r_inner) * dz;
}

struct VideoParticleMoments {
    std::uint64_t macro_count = 0;
    amrex::Real weight = amrex::Real(0.0);
    amrex::Real r_sum = amrex::Real(0.0);
    amrex::Real r2_sum = amrex::Real(0.0);
    amrex::Real z_sum = amrex::Real(0.0);
    amrex::Real z2_sum = amrex::Real(0.0);
    amrex::Real kinetic_sum_eV = amrex::Real(0.0);
    amrex::Real uz_over_u_sum = amrex::Real(0.0);
    amrex::Real radial_over_u_sum = amrex::Real(0.0);
    amrex::Real abs_ur_over_abs_uz_sum = amrex::Real(0.0);
    amrex::Real positive_uz_weight = amrex::Real(0.0);
    amrex::Real negative_uz_weight = amrex::Real(0.0);
    amrex::Real min_r = std::numeric_limits<amrex::Real>::infinity();
    amrex::Real max_r = amrex::Real(0.0);
    amrex::Real min_z = std::numeric_limits<amrex::Real>::infinity();
    amrex::Real max_z = -std::numeric_limits<amrex::Real>::infinity();
};

struct VideoFieldDirectionMoments {
    amrex::Real volume = amrex::Real(0.0);
    amrex::Real abs_er_volume_sum = amrex::Real(0.0);
    amrex::Real abs_ez_volume_sum = amrex::Real(0.0);
    amrex::Real abs_e_volume_sum = amrex::Real(0.0);
    amrex::Real er_over_ez_volume_sum = amrex::Real(0.0);
    amrex::Real max_abs_er = amrex::Real(0.0);
    amrex::Real max_abs_ez = amrex::Real(0.0);
    amrex::Real max_abs_e = amrex::Real(0.0);
    amrex::Real max_er_over_ez = amrex::Real(0.0);
};

amrex::Real species_weight(std::string const& name)
{
    if (name.empty()) {
        return amrex::Real(0.0);
    }
    auto& species = WarpX::GetInstance().GetPartContainer().GetParticleContainerFromName(name);
    return species.sumParticleWeight(false);
}

amrex::Real electron_species_weight_above_energy(
    std::string const& name,
    amrex::Real threshold_eV)
{
    if (name.empty()) {
        return amrex::Real(0.0);
    }
    static constexpr amrex::Real electron_rest_energy_eV = 510998.95000;
    static constexpr amrex::Real c_m_per_s = 299792458.0;
    auto& species = WarpX::GetInstance().GetPartContainer().GetParticleContainerFromName(name);
    amrex::Real local = amrex::Real(0.0);
#if defined(WARPX_DIM_RZ)
    for (WarpXParIter pti(species, 0); pti.isValid(); ++pti) {
        auto& attribs = pti.GetAttribs();
        auto const* const weight = attribs[PIdx::w].dataPtr();
        auto const* const ux = attribs[PIdx::ux].dataPtr();
        auto const* const uy = attribs[PIdx::uy].dataPtr();
        auto const* const uz = attribs[PIdx::uz].dataPtr();
        long const np = pti.numParticles();
        for (long ip = 0; ip < np; ++ip) {
            amrex::Real const u2 = ux[ip] * ux[ip] + uy[ip] * uy[ip] + uz[ip] * uz[ip];
            amrex::Real const gamma =
                std::sqrt(amrex::Real(1.0) + u2 / (c_m_per_s * c_m_per_s));
            amrex::Real const kinetic_eV = (gamma - amrex::Real(1.0)) * electron_rest_energy_eV;
            if (kinetic_eV >= threshold_eV) {
                local += weight[ip];
            }
        }
    }
#else
    amrex::ignore_unused(threshold_eV);
#endif
    amrex::ParallelDescriptor::ReduceRealSum(local);
    return local;
}

struct AccelerationFieldMetrics {
    amrex::Real mean_fraction = amrex::Real(0.0);
    amrex::Real min_fraction = std::numeric_limits<amrex::Real>::infinity();
    amrex::Real p10_fraction = amrex::Real(0.0);
    amrex::Real max_fraction = amrex::Real(0.0);
    amrex::Real fraction_below_half = amrex::Real(0.0);
    amrex::Real volume_m3 = amrex::Real(0.0);
    amrex::Real mean_abs_e_v_per_m = amrex::Real(0.0);
};

AccelerationFieldMetrics acceleration_field_metrics_rz(
    amrex::MultiFab const& ez,
    amrex::Geometry const& geom,
    amrex::Real e0_abs,
    amrex::Real z_min_m,
    amrex::Real z_max_m,
    amrex::Real r_max_m = std::numeric_limits<amrex::Real>::infinity())
{
    AccelerationFieldMetrics metrics;
    if (e0_abs <= amrex::Real(0.0)) {
        return metrics;
    }

    amrex::Real weighted_fraction = amrex::Real(0.0);
    amrex::Real below_half_volume = amrex::Real(0.0);
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const arr = ez.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const z =
                plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
            amrex::Real const z = amrex::Real(0.0);
#endif
            if (z < z_min_m || z > z_max_m) {
                return;
            }
            amrex::Real const r =
                plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
            if (r > r_max_m) {
                return;
            }
            amrex::Real const volume = cell_volume_rz(geom, i, j);
            amrex::Real const fraction = std::abs(arr(i, j, k)) / e0_abs;
            weighted_fraction += fraction * volume;
            metrics.volume_m3 += volume;
            metrics.mean_abs_e_v_per_m += std::abs(arr(i, j, k)) * volume;
            metrics.min_fraction = amrex::min(metrics.min_fraction, fraction);
            metrics.max_fraction = amrex::max(metrics.max_fraction, fraction);
            if (fraction < amrex::Real(0.5)) {
                below_half_volume += volume;
            }
        });
    }
    amrex::ParallelDescriptor::ReduceRealSum(weighted_fraction);
    amrex::ParallelDescriptor::ReduceRealSum(metrics.volume_m3);
    amrex::ParallelDescriptor::ReduceRealSum(metrics.mean_abs_e_v_per_m);
    amrex::ParallelDescriptor::ReduceRealSum(below_half_volume);
    amrex::ParallelDescriptor::ReduceRealMin(metrics.min_fraction);
    amrex::ParallelDescriptor::ReduceRealMax(metrics.max_fraction);
    if (metrics.volume_m3 > amrex::Real(0.0)) {
        metrics.mean_fraction = weighted_fraction / metrics.volume_m3;
        metrics.fraction_below_half = below_half_volume / metrics.volume_m3;
        metrics.mean_abs_e_v_per_m /= metrics.volume_m3;
    } else {
        metrics.min_fraction = amrex::Real(0.0);
    }
    if (metrics.volume_m3 > amrex::Real(0.0)) {
        if (metrics.max_fraction <= metrics.min_fraction) {
            metrics.p10_fraction = metrics.min_fraction;
        } else {
            static constexpr int bins = 512;
            amrex::Vector<amrex::Real> histogram(bins, amrex::Real(0.0));
            amrex::Real const span = metrics.max_fraction - metrics.min_fraction;
            for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                auto const bx = mfi.validbox();
                auto const arr = ez.const_array(mfi);
                amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
                    amrex::Real const z =
                        plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
                    amrex::Real const z = amrex::Real(0.0);
#endif
                    if (z < z_min_m || z > z_max_m) {
                        return;
                    }
                    amrex::Real const r =
                        plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
                    if (r > r_max_m) {
                        return;
                    }
                    amrex::Real const fraction = std::abs(arr(i, j, k)) / e0_abs;
                    int bin = static_cast<int>(
                        (fraction - metrics.min_fraction) / span * static_cast<amrex::Real>(bins));
                    bin = std::max(0, std::min(bins - 1, bin));
                    histogram[bin] += cell_volume_rz(geom, i, j);
                });
            }
            for (auto& value : histogram) {
                amrex::ParallelDescriptor::ReduceRealSum(value);
            }
            amrex::Real const target = amrex::Real(0.10) * metrics.volume_m3;
            amrex::Real cumulative = amrex::Real(0.0);
            metrics.p10_fraction = metrics.max_fraction;
            for (int bin = 0; bin < bins; ++bin) {
                cumulative += histogram[bin];
                if (cumulative >= target) {
                    metrics.p10_fraction = metrics.min_fraction
                        + (static_cast<amrex::Real>(bin) + amrex::Real(0.5))
                            * span / static_cast<amrex::Real>(bins);
                    break;
                }
            }
        }
    }
    return metrics;
}

amrex::Real initial_profile_abs_e_v_per_m(
    rrea::FieldInitializerConfig const& config,
    amrex::Real z_m)
{
    amrex::Real const e0_abs =
        std::abs(static_cast<amrex::Real>(config.ez_acceleration_v_per_m));
    if (e0_abs <= amrex::Real(0.0)) {
        return amrex::Real(0.0);
    }
    if (!config.use_altitude_profile) {
        return z_m <= static_cast<amrex::Real>(config.acceleration_z_max_m)
            ? e0_abs
            : amrex::Real(0.0);
    }
    if (!config.ez_altitude_profile.Loaded()) {
        return amrex::Real(0.0);
    }
    amrex::Real const altitude_m = amrex::min(
        amrex::max(
            static_cast<amrex::Real>(config.profile_altitude_msl_at_z0_m) + z_m,
            config.ez_altitude_profile.MinAltitudeM()),
        config.ez_altitude_profile.MaxAltitudeM());
    amrex::Real const max_abs_profile = config.ez_altitude_profile.MaxAbsValue();
    if (max_abs_profile <= amrex::Real(0.0)) {
        return amrex::Real(0.0);
    }
    return e0_abs
        * std::abs(config.ez_altitude_profile.Interpolate(altitude_m))
        / max_abs_profile;
}

AccelerationFieldMetrics acceleration_field_metrics_initial_profile_rz(
    amrex::MultiFab const& ez,
    amrex::Geometry const& geom,
    rrea::FieldInitializerConfig const& config,
    amrex::Real z_min_m,
    amrex::Real z_max_m,
    amrex::Real r_max_m)
{
    AccelerationFieldMetrics metrics;
    amrex::Real weighted_fraction = amrex::Real(0.0);
    amrex::Real below_half_volume = amrex::Real(0.0);
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const arr = ez.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const z =
                plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
            amrex::Real const z = amrex::Real(0.0);
#endif
            if (z < z_min_m || z > z_max_m) {
                return;
            }
            amrex::Real const r =
                plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
            if (r > r_max_m) {
                return;
            }
            amrex::Real const initial_abs_e = initial_profile_abs_e_v_per_m(config, z);
            if (initial_abs_e <= amrex::Real(0.0)) {
                return;
            }
            amrex::Real const volume = cell_volume_rz(geom, i, j);
            amrex::Real const fraction = std::abs(arr(i, j, k)) / initial_abs_e;
            weighted_fraction += fraction * volume;
            metrics.volume_m3 += volume;
            metrics.mean_abs_e_v_per_m += std::abs(arr(i, j, k)) * volume;
            metrics.min_fraction = amrex::min(metrics.min_fraction, fraction);
            metrics.max_fraction = amrex::max(metrics.max_fraction, fraction);
            if (fraction < amrex::Real(0.5)) {
                below_half_volume += volume;
            }
        });
    }
    amrex::ParallelDescriptor::ReduceRealSum(weighted_fraction);
    amrex::ParallelDescriptor::ReduceRealSum(metrics.volume_m3);
    amrex::ParallelDescriptor::ReduceRealSum(metrics.mean_abs_e_v_per_m);
    amrex::ParallelDescriptor::ReduceRealSum(below_half_volume);
    amrex::ParallelDescriptor::ReduceRealMin(metrics.min_fraction);
    amrex::ParallelDescriptor::ReduceRealMax(metrics.max_fraction);
    if (metrics.volume_m3 > amrex::Real(0.0)) {
        metrics.mean_fraction = weighted_fraction / metrics.volume_m3;
        metrics.fraction_below_half = below_half_volume / metrics.volume_m3;
        metrics.mean_abs_e_v_per_m /= metrics.volume_m3;
    } else {
        metrics.min_fraction = amrex::Real(0.0);
    }
    if (metrics.volume_m3 > amrex::Real(0.0)) {
        if (metrics.max_fraction <= metrics.min_fraction) {
            metrics.p10_fraction = metrics.min_fraction;
        } else {
            static constexpr int bins = 512;
            amrex::Vector<amrex::Real> histogram(bins, amrex::Real(0.0));
            amrex::Real const span = metrics.max_fraction - metrics.min_fraction;
            for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                auto const bx = mfi.validbox();
                auto const arr = ez.const_array(mfi);
                amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
                    amrex::Real const z =
                        plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
                    amrex::Real const z = amrex::Real(0.0);
#endif
                    if (z < z_min_m || z > z_max_m) {
                        return;
                    }
                    amrex::Real const r =
                        plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
                    if (r > r_max_m) {
                        return;
                    }
                    amrex::Real const initial_abs_e = initial_profile_abs_e_v_per_m(config, z);
                    if (initial_abs_e <= amrex::Real(0.0)) {
                        return;
                    }
                    amrex::Real const fraction = std::abs(arr(i, j, k)) / initial_abs_e;
                    int bin = static_cast<int>(
                        (fraction - metrics.min_fraction) / span * static_cast<amrex::Real>(bins));
                    bin = std::max(0, std::min(bins - 1, bin));
                    histogram[bin] += cell_volume_rz(geom, i, j);
                });
            }
            for (auto& value : histogram) {
                amrex::ParallelDescriptor::ReduceRealSum(value);
            }
            amrex::Real const target = amrex::Real(0.10) * metrics.volume_m3;
            amrex::Real cumulative = amrex::Real(0.0);
            metrics.p10_fraction = metrics.max_fraction;
            for (int bin = 0; bin < bins; ++bin) {
                cumulative += histogram[bin];
                if (cumulative >= target) {
                    metrics.p10_fraction = metrics.min_fraction
                        + (static_cast<amrex::Real>(bin) + amrex::Real(0.5))
                            * span / static_cast<amrex::Real>(bins);
                    break;
                }
            }
        }
    }
    return metrics;
}

struct WeightedFieldMetric {
    amrex::Real fraction = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real weight_integral = amrex::Real(0.0);
};

WeightedFieldMetric weighted_field_fraction_rz(
    amrex::MultiFab const& ez,
    amrex::MultiFab const& weight,
    amrex::Geometry const& geom,
    amrex::Real e0_abs,
    amrex::Real z_min_m,
    amrex::Real z_max_m,
    amrex::Real r_max_m)
{
    WeightedFieldMetric metric;
    if (e0_abs <= amrex::Real(0.0)) {
        return metric;
    }
    amrex::Real weighted_fraction = amrex::Real(0.0);
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const ez_arr = ez.const_array(mfi);
        auto const w_arr = weight.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const z =
                plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
            amrex::Real const z = amrex::Real(0.0);
#endif
            amrex::Real const r =
                plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
            if (z < z_min_m || z > z_max_m || r > r_max_m) {
                return;
            }
            amrex::Real const volume = cell_volume_rz(geom, i, j);
            amrex::Real const w = amrex::max(w_arr(i, j, k), amrex::Real(0.0));
            weighted_fraction += w * volume * std::abs(ez_arr(i, j, k)) / e0_abs;
            metric.weight_integral += w * volume;
        });
    }
    amrex::ParallelDescriptor::ReduceRealSum(weighted_fraction);
    amrex::ParallelDescriptor::ReduceRealSum(metric.weight_integral);
    if (metric.weight_integral > amrex::Real(0.0)) {
        metric.fraction = weighted_fraction / metric.weight_integral;
    }
    return metric;
}

WeightedFieldMetric weighted_field_fraction_initial_profile_rz(
    amrex::MultiFab const& ez,
    amrex::MultiFab const& weight,
    amrex::Geometry const& geom,
    rrea::FieldInitializerConfig const& config,
    amrex::Real z_min_m,
    amrex::Real z_max_m,
    amrex::Real r_max_m)
{
    WeightedFieldMetric metric;
    amrex::Real weighted_fraction = amrex::Real(0.0);
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const ez_arr = ez.const_array(mfi);
        auto const w_arr = weight.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const z =
                plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
            amrex::Real const z = amrex::Real(0.0);
#endif
            amrex::Real const r =
                plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
            if (z < z_min_m || z > z_max_m || r > r_max_m) {
                return;
            }
            amrex::Real const initial_abs_e = initial_profile_abs_e_v_per_m(config, z);
            if (initial_abs_e <= amrex::Real(0.0)) {
                return;
            }
            amrex::Real const volume = cell_volume_rz(geom, i, j);
            amrex::Real const w = amrex::max(w_arr(i, j, k), amrex::Real(0.0));
            weighted_fraction += w * volume * std::abs(ez_arr(i, j, k)) / initial_abs_e;
            metric.weight_integral += w * volume;
        });
    }
    amrex::ParallelDescriptor::ReduceRealSum(weighted_fraction);
    amrex::ParallelDescriptor::ReduceRealSum(metric.weight_integral);
    if (metric.weight_integral > amrex::Real(0.0)) {
        metric.fraction = weighted_fraction / metric.weight_integral;
    }
    return metric;
}

amrex::Real top_weight_field_fraction_rz(
    amrex::MultiFab const& ez,
    amrex::MultiFab const& weight,
    amrex::Geometry const& geom,
    amrex::Real e0_abs,
    amrex::Real z_min_m,
    amrex::Real z_max_m,
    amrex::Real r_max_m,
    amrex::Real top_volume_fraction)
{
    if (e0_abs <= amrex::Real(0.0) || top_volume_fraction <= amrex::Real(0.0)) {
        return std::numeric_limits<amrex::Real>::quiet_NaN();
    }
    amrex::Real max_weight = amrex::Real(0.0);
    amrex::Real selected_region_volume = amrex::Real(0.0);
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    for (amrex::MFIter mfi(weight, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const w_arr = weight.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const z =
                plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
            amrex::Real const z = amrex::Real(0.0);
#endif
            amrex::Real const r =
                plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
            if (z < z_min_m || z > z_max_m || r > r_max_m) {
                return;
            }
            selected_region_volume += cell_volume_rz(geom, i, j);
            max_weight = amrex::max(max_weight, w_arr(i, j, k));
        });
    }
    amrex::ParallelDescriptor::ReduceRealMax(max_weight);
    amrex::ParallelDescriptor::ReduceRealSum(selected_region_volume);
    if (max_weight <= amrex::Real(0.0) || selected_region_volume <= amrex::Real(0.0)) {
        return std::numeric_limits<amrex::Real>::quiet_NaN();
    }

    static constexpr int bins = 512;
    amrex::Vector<amrex::Real> volume_histogram(bins, amrex::Real(0.0));
    for (amrex::MFIter mfi(weight, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const w_arr = weight.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const z =
                plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
            amrex::Real const z = amrex::Real(0.0);
#endif
            amrex::Real const r =
                plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
            if (z < z_min_m || z > z_max_m || r > r_max_m) {
                return;
            }
            amrex::Real const w = amrex::max(w_arr(i, j, k), amrex::Real(0.0));
            int bin = static_cast<int>(
                w / max_weight * static_cast<amrex::Real>(bins - 1));
            bin = std::max(0, std::min(bins - 1, bin));
            volume_histogram[bin] += cell_volume_rz(geom, i, j);
        });
    }
    for (auto& value : volume_histogram) {
        amrex::ParallelDescriptor::ReduceRealSum(value);
    }
    amrex::Real const target_volume = top_volume_fraction * selected_region_volume;
    amrex::Real cumulative_volume = amrex::Real(0.0);
    int threshold_bin = bins - 1;
    for (int bin = bins - 1; bin >= 0; --bin) {
        cumulative_volume += volume_histogram[bin];
        if (cumulative_volume >= target_volume) {
            threshold_bin = bin;
            break;
        }
    }
    amrex::Real const weight_threshold =
        max_weight * static_cast<amrex::Real>(threshold_bin) / static_cast<amrex::Real>(bins - 1);

    amrex::Real weighted_fraction = amrex::Real(0.0);
    amrex::Real selected_volume = amrex::Real(0.0);
    for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const ez_arr = ez.const_array(mfi);
        auto const w_arr = weight.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const z =
                plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
            amrex::Real const z = amrex::Real(0.0);
#endif
            amrex::Real const r =
                plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
            if (z < z_min_m || z > z_max_m || r > r_max_m
                || w_arr(i, j, k) < weight_threshold) {
                return;
            }
            amrex::Real const volume = cell_volume_rz(geom, i, j);
            weighted_fraction += volume * std::abs(ez_arr(i, j, k)) / e0_abs;
            selected_volume += volume;
        });
    }
    amrex::ParallelDescriptor::ReduceRealSum(weighted_fraction);
    amrex::ParallelDescriptor::ReduceRealSum(selected_volume);
    return selected_volume > amrex::Real(0.0)
        ? weighted_fraction / selected_volume
        : std::numeric_limits<amrex::Real>::quiet_NaN();
}

struct TauVolumeMetrics {
    std::array<amrex::Real, 4> volume_m3 = {
        amrex::Real(0.0),
        amrex::Real(0.0),
        amrex::Real(0.0),
        amrex::Real(0.0)};
    std::array<amrex::Real, 4> low_electron_count = {
        amrex::Real(0.0),
        amrex::Real(0.0),
        amrex::Real(0.0),
        amrex::Real(0.0)};
};

TauVolumeMetrics tau_volume_metrics_rz(
    amrex::MultiFab const& tau,
    amrex::MultiFab const& ne_low,
    amrex::Geometry const& geom,
    amrex::Real z_min_m,
    amrex::Real z_max_m,
    amrex::Real r_max_m)
{
    static constexpr std::array<amrex::Real, 4> thresholds_s = {
        amrex::Real(0.1e-6),
        amrex::Real(0.5e-6),
        amrex::Real(1.0e-6),
        amrex::Real(2.0e-6)};
    TauVolumeMetrics metrics;
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    for (amrex::MFIter mfi(tau, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const tau_arr = tau.const_array(mfi);
        auto const ne_arr = ne_low.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const z =
                plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
            amrex::Real const z = amrex::Real(0.0);
#endif
            amrex::Real const r =
                plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
            if (z < z_min_m || z > z_max_m || r > r_max_m) {
                return;
            }
            amrex::Real const value = tau_arr(i, j, k);
            if (!std::isfinite(value)) {
                return;
            }
            amrex::Real const volume = cell_volume_rz(geom, i, j);
            for (int index = 0; index < static_cast<int>(thresholds_s.size()); ++index) {
                if (value < thresholds_s[index]) {
                    metrics.volume_m3[index] += volume;
                    metrics.low_electron_count[index] += ne_arr(i, j, k) * volume;
                }
            }
        });
    }
    for (auto& value : metrics.volume_m3) {
        amrex::ParallelDescriptor::ReduceRealSum(value);
    }
    for (auto& value : metrics.low_electron_count) {
        amrex::ParallelDescriptor::ReduceRealSum(value);
    }
    return metrics;
}

struct OhmicDischargeMetrics {
    amrex::Real mean_sigma_abs_e_A_per_m2 = amrex::Real(0.0);
    amrex::Real mean_sigma_ez_A_per_m2 = amrex::Real(0.0);
    amrex::Real current_proxy_A = amrex::Real(0.0);
    amrex::Real predicted_abs_e_decay_v_m_s = amrex::Real(0.0);
    amrex::Real volume_m3 = amrex::Real(0.0);
};

OhmicDischargeMetrics ohmic_discharge_metrics_rz(
    amrex::MultiFab const& ez,
    amrex::MultiFab const& sigma,
    amrex::Geometry const& geom,
    amrex::Real z_min_m,
    amrex::Real z_max_m,
    amrex::Real r_max_m)
{
    OhmicDischargeMetrics metrics;
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    amrex::Real z_length = amrex::max(z_max_m - z_min_m, amrex::Real(0.0));
    for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const ez_arr = ez.const_array(mfi);
        auto const sigma_arr = sigma.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const z =
                plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
            amrex::Real const z = amrex::Real(0.0);
#endif
            amrex::Real const r =
                plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
            if (z < z_min_m || z > z_max_m || r > r_max_m) {
                return;
            }
            amrex::Real const volume = cell_volume_rz(geom, i, j);
            amrex::Real const sigma_value = amrex::max(sigma_arr(i, j, k), amrex::Real(0.0));
            amrex::Real const ez_value = ez_arr(i, j, k);
            metrics.mean_sigma_abs_e_A_per_m2 += sigma_value * std::abs(ez_value) * volume;
            metrics.mean_sigma_ez_A_per_m2 += sigma_value * ez_value * volume;
            metrics.volume_m3 += volume;
        });
    }
    amrex::ParallelDescriptor::ReduceRealSum(metrics.mean_sigma_abs_e_A_per_m2);
    amrex::ParallelDescriptor::ReduceRealSum(metrics.mean_sigma_ez_A_per_m2);
    amrex::ParallelDescriptor::ReduceRealSum(metrics.volume_m3);
    if (metrics.volume_m3 > amrex::Real(0.0)) {
        metrics.mean_sigma_abs_e_A_per_m2 /= metrics.volume_m3;
        metrics.mean_sigma_ez_A_per_m2 /= metrics.volume_m3;
        metrics.predicted_abs_e_decay_v_m_s =
            -metrics.mean_sigma_abs_e_A_per_m2 / static_cast<amrex::Real>(eps0);
        if (z_length > amrex::Real(0.0)) {
            metrics.current_proxy_A =
                metrics.mean_sigma_ez_A_per_m2 * metrics.volume_m3 / z_length;
        }
    }
    return metrics;
}

amrex::Real relative_error(amrex::Real observed, amrex::Real expected)
{
    amrex::Real const denom = amrex::max(std::abs(expected), amrex::Real(1.0));
    return std::abs(observed - expected) / denom;
}

std::string json_escape(std::string const& value)
{
    std::string out;
    out.reserve(value.size());
    for (char c : value) {
        if (c == '\\' || c == '"') {
            out.push_back('\\');
        }
        out.push_back(c);
    }
    return out;
}

std::string json_string_value(std::string const& text, std::string const& key)
{
    std::string const quoted_key = "\"" + key + "\"";
    std::size_t pos = text.find(quoted_key);
    if (pos == std::string::npos) {
        return {};
    }
    pos = text.find(':', pos + quoted_key.size());
    if (pos == std::string::npos) {
        return {};
    }
    pos = text.find('"', pos);
    if (pos == std::string::npos) {
        return {};
    }
    ++pos;
    std::string value;
    bool escaped = false;
    for (; pos < text.size(); ++pos) {
        char const c = text[pos];
        if (escaped) {
            value.push_back(c);
            escaped = false;
        } else if (c == '\\') {
            escaped = true;
        } else if (c == '"') {
            break;
        } else {
            value.push_back(c);
        }
    }
    return value;
}

// staggering_aware_handoff (EM/fluid review 2026-07): the WarpX RZ fields are
// nodal (rho, phi) or Yee-staggered (Er, Ez) while the RREA solver works on a
// cell-centered interpretation of the same index grid (index (i,j) treated as
// the cell center ((i+0.5)dr, (j+0.5)dz)).  The old index-wise copy_clamped
// therefore displaced the PIC charge by (+dr/2, +dz/2) -- radially
// over-weighting a compact on-axis column by ~(1+dr/R)^2 -- and handed the
// solved fields back shifted by another half cell.  These two helpers replace
// it with second-order interpolation keyed off each native component's
// ixType(), so no staggering is hardcoded:
//  - native -> cell: for every dim where the native field is NODE-centered,
//    the cell value is the average of the two bracketing nodes (i, i+1).
//  - cell -> native: for every dim where the native field is NODE-centered,
//    the node value is the average of the two bracketing cells (i-1, i),
//    clamped one-sided at physical domain edges (mirror-consistent on axis).
// Cross-box neighbors come from a one-ghost FillBoundary'd copy.  The two
// MultiFabs share the underlying box layout and distribution map
// (BuildBindings creates the adapters on rho's BoxArray), so indexing the
// source with the destination's MFIter is valid -- the same contract the old
// copy_clamped relied on.

void interp_native_to_cell(
    amrex::MultiFab const& native_src,
    amrex::MultiFab& cell_dst,
    amrex::Geometry const& geom)
{
    if (native_src.boxArray().size() != cell_dst.boxArray().size()
        || native_src.DistributionMap() != cell_dst.DistributionMap()) {
        amrex::Abort("RREA adapter interpolation requires matching grid decomposition");
    }
    // No ghost copy needed on the input side: a fab's node range spans one
    // past its cell range in every nodal dim, so every bracketing node of a
    // local cell is locally valid.
    auto const ix = native_src.ixType();
    bool const node_r = ix.nodeCentered(0);
#if (AMREX_SPACEDIM >= 2)
    bool const node_z = ix.nodeCentered(1);
#else
    bool const node_z = false;
#endif
    auto const domain = geom.Domain();
    // Highest valid native index per dim (nodes run one past the cells).
    int const src_hi_r = domain.bigEnd(0) + (node_r ? 1 : 0);
#if (AMREX_SPACEDIM >= 2)
    int const src_hi_z = domain.bigEnd(1) + (node_z ? 1 : 0);
#else
    int const src_hi_z = 0;
#endif
    for (amrex::MFIter mfi(cell_dst, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const src_arr = native_src.const_array(mfi);
        auto const dst_arr = cell_dst.array(mfi);
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                amrex::Real sum = amrex::Real(0.0);
                int count = 0;
                for (int a = 0; a <= (node_r ? 1 : 0); ++a) {
                    int const ii = amrex::min(i + a, src_hi_r);
                    for (int b = 0; b <= (node_z ? 1 : 0); ++b) {
                        int const jj = amrex::min(j + b, src_hi_z);
                        sum += src_arr(ii, jj, k);
                        ++count;
                    }
                }
                dst_arr(i, j, k) = sum / static_cast<amrex::Real>(count);
            });
    }
}

void interp_cell_to_native(
    amrex::MultiFab const& cell_src,
    amrex::MultiFab& native_dst,
    amrex::Geometry const& geom)
{
    if (cell_src.boxArray().size() != native_dst.boxArray().size()
        || cell_src.DistributionMap() != native_dst.DistributionMap()) {
        amrex::Abort("RREA adapter interpolation requires matching grid decomposition");
    }
    amrex::MultiFab src_g(cell_src.boxArray(), cell_src.DistributionMap(), 1, 1);
    src_g.setVal(0.0);
    amrex::MultiFab::Copy(src_g, cell_src, 0, 0, 1, 0);
    src_g.FillBoundary(geom.periodicity());

    auto const ix = native_dst.ixType();
    bool const node_r = ix.nodeCentered(0);
#if (AMREX_SPACEDIM >= 2)
    bool const node_z = ix.nodeCentered(1);
#else
    bool const node_z = false;
#endif
    auto const domain = geom.Domain();
    int const cell_lo_r = domain.smallEnd(0);
    int const cell_hi_r = domain.bigEnd(0);
#if (AMREX_SPACEDIM >= 2)
    int const cell_lo_z = domain.smallEnd(1);
    int const cell_hi_z = domain.bigEnd(1);
#else
    int const cell_lo_z = 0;
    int const cell_hi_z = 0;
#endif
    for (amrex::MFIter mfi(native_dst, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const src_arr = src_g.const_array(mfi);
        auto const dst_arr = native_dst.array(mfi);
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                amrex::Real sum = amrex::Real(0.0);
                int count = 0;
                for (int a = (node_r ? -1 : 0); a <= 0; ++a) {
                    int const ii =
                        amrex::min(amrex::max(i + a, cell_lo_r), cell_hi_r);
                    for (int b = (node_z ? -1 : 0); b <= 0; ++b) {
                        int const jj =
                            amrex::min(amrex::max(j + b, cell_lo_z), cell_hi_z);
                        sum += src_arr(ii, jj, k);
                        ++count;
                    }
                }
                dst_arr(i, j, k) = sum / static_cast<amrex::Real>(count);
            });
    }
}

// electron_positron_macro_cap (EM/fluid review 2026-07): payload-hash helpers
// shared by the electron/positron macro roulettes.  Same math as the local
// lambdas in CreateLocalPhotons (kept there untouched for bit-exactness).
std::uint64_t roulette_bits64(amrex::Real v)
{
    double const d = static_cast<double>(v);
    std::uint64_t u = 0;
    std::memcpy(&u, &d, sizeof(u));
    return u;
}

std::uint64_t roulette_splitmix64(std::uint64_t v)
{
    v += 0x9e3779b97f4a7c15ULL;
    v = (v ^ (v >> 30)) * 0xbf58476d1ce4e5b9ULL;
    v = (v ^ (v >> 27)) * 0x94d049bb133111ebULL;
    return v ^ (v >> 31);
}

struct MacroRouletteLedger {
    std::uint64_t killed_count = 0;
    amrex::Real killed_weight = amrex::Real(0.0);
    amrex::Real boost_weight = amrex::Real(0.0);
};

// Weight-conserving Russian roulette over a spawn batch: survivors are
// compacted in place with weight boosted by 1/p_survive, kills are tallied.
// Mirrors the photon roulette in CreateLocalPhotons; the survival decision is
// deterministic per run but not invariant under per-rank spawn reordering.
MacroRouletteLedger apply_macro_roulette(
    amrex::Real p_survive,
    std::uint64_t rng_seed,
    int step,
    RreaRngChannel channel,
    std::vector<std::uint64_t> const& spawn_hash,
    amrex::Vector<amrex::ParticleReal>& x,
    amrex::Vector<amrex::ParticleReal>& y,
    amrex::Vector<amrex::ParticleReal>& z,
    amrex::Vector<amrex::ParticleReal>& px,
    amrex::Vector<amrex::ParticleReal>& py,
    amrex::Vector<amrex::ParticleReal>& pz,
    amrex::Vector<amrex::ParticleReal>& weights)
{
    MacroRouletteLedger ledger;
    amrex::Real const inv_p = amrex::Real(1.0) / p_survive;
    std::size_t keep = 0;
    for (std::size_t j = 0; j < spawn_hash.size(); ++j) {
        amrex::Real const u = RreaRng::Uniform01(RreaRngKey{
            rng_seed,
            spawn_hash[j],
            static_cast<std::uint64_t>(std::max(step, 0)),
            static_cast<std::uint64_t>(j),
            static_cast<std::uint64_t>(channel)});
        amrex::Real const w_orig = static_cast<amrex::Real>(weights[j]);
        if (u < p_survive) {
            x[keep] = x[j];
            y[keep] = y[j];
            z[keep] = z[j];
            px[keep] = px[j];
            py[keep] = py[j];
            pz[keep] = pz[j];
            weights[keep] = static_cast<amrex::ParticleReal>(w_orig * inv_p);
            ledger.boost_weight += w_orig * (inv_p - amrex::Real(1.0));
            ++keep;
        } else {
            ledger.killed_count += 1;
            ledger.killed_weight += w_orig;
        }
    }
    x.resize(keep);
    y.resize(keep);
    z.resize(keep);
    px.resize(keep);
    py.resize(keep);
    pz.resize(keep);
    weights.resize(keep);
    return ledger;
}

// Globally-consistent survival probability for a capped species: every input
// is a global scalar (collective current count + reduced candidate count +
// the cap), so all ranks compute the same p_survive.  p_floor keeps spawning
// from being fully suppressed, so the population may overshoot the cap by up
// to one batch -- same documented tradeoff as the photon roulette.
amrex::Real macro_cap_survival_probability(
    amrex::Long current_global,
    amrex::Long global_spawn_count,
    long max_macros)
{
    amrex::Real p_survive = amrex::Real(1.0);
    amrex::Long const cap = static_cast<amrex::Long>(max_macros);
    if (current_global + global_spawn_count > cap) {
        constexpr amrex::Real p_floor = amrex::Real(0.01);
        amrex::Real const room = static_cast<amrex::Real>(cap - current_global);
        amrex::Real const candidates = static_cast<amrex::Real>(global_spawn_count);
        p_survive = amrex::min(
            amrex::Real(1.0),
            amrex::max(room / amrex::max(candidates, amrex::Real(1.0)), p_floor));
    }
    return p_survive;
}

std::uint64_t fnv1a_update(std::uint64_t hash, std::uint64_t value)
{
    constexpr std::uint64_t prime = 1099511628211ULL;
    for (int byte = 0; byte < 8; ++byte) {
        hash ^= (value >> (8 * byte)) & 0xffU;
        hash *= prime;
    }
    return hash;
}

std::uint64_t hash_box_array(amrex::BoxArray const& ba)
{
    std::uint64_t hash = 1469598103934665603ULL;
    hash = fnv1a_update(hash, static_cast<std::uint64_t>(ba.size()));
    for (int ibox = 0; ibox < static_cast<int>(ba.size()); ++ibox) {
        amrex::Box const& box = ba[ibox];
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            hash = fnv1a_update(hash, static_cast<std::uint64_t>(box.smallEnd(idim)));
            hash = fnv1a_update(hash, static_cast<std::uint64_t>(box.bigEnd(idim)));
            hash = fnv1a_update(hash, static_cast<std::uint64_t>(box.type(idim)));
        }
    }
    return hash;
}

std::uint64_t hash_distribution_mapping(amrex::DistributionMapping const& dm)
{
    std::uint64_t hash = 1469598103934665603ULL;
    auto const& pmap = dm.ProcessorMap();
    hash = fnv1a_update(hash, static_cast<std::uint64_t>(pmap.size()));
    for (int proc : pmap) {
        hash = fnv1a_update(hash, static_cast<std::uint64_t>(proc));
    }
    return hash;
}

int local_fab_count(amrex::MultiFab const& mf)
{
    int count = 0;
    for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
        ++count;
    }
    return count;
}

template <typename T>
T json_number_value(std::string const& text, std::string const& key, T fallback)
{
    std::string const quoted_key = "\"" + key + "\"";
    std::size_t pos = text.find(quoted_key);
    if (pos == std::string::npos) {
        return fallback;
    }
    pos = text.find(':', pos + quoted_key.size());
    if (pos == std::string::npos) {
        return fallback;
    }
    ++pos;
    while (pos < text.size() && std::isspace(static_cast<unsigned char>(text[pos])) != 0) {
        ++pos;
    }
    std::size_t end = pos;
    while (end < text.size()
           && text[end] != ','
           && text[end] != '}'
           && text[end] != '\n') {
        ++end;
    }
    std::istringstream stream(text.substr(pos, end - pos));
    T value = fallback;
    stream >> value;
    return stream ? value : fallback;
}

}  // namespace

RreaWarpXCoupling& RreaWarpXCoupling::GetInstance()
{
    static RreaWarpXCoupling coupling;
    return coupling;
}

bool RreaWarpXCoupling::Enabled() const noexcept
{
    return m_enabled;
}

bool RreaWarpXCoupling::ReplacesWarpXPoisson() const noexcept
{
    return m_enabled && m_replace_warpx_poisson;
}

amrex::Real RreaWarpXCoupling::ProfileAltitudeMslAtZ(amrex::Real z_m) const noexcept
{
    return m_profile_altitude_msl_at_z0_m + z_m;
}

amrex::Real RreaWarpXCoupling::TransportDensityRatioAtZ(amrex::Real z_m) const
{
    if (!m_transport_density_profile_enabled) {
        return m_transport_density_ratio;
    }
    amrex::Real const altitude_m = amrex::min(
        amrex::max(ProfileAltitudeMslAtZ(z_m), m_transport_density_profile.MinAltitudeM()),
        m_transport_density_profile.MaxAltitudeM());
    return m_transport_density_profile.Interpolate(altitude_m);
}

void RreaWarpXCoupling::ReadParameters()
{
    if (m_parameters_read) {
        return;
    }

    amrex::ParmParse pp("rrea");
    m_enabled = query_bool(pp, "enable", false);
    m_replace_warpx_poisson = query_bool(pp, "replace_warpx_poisson", false);
    m_use_weight_windows = query_bool(pp, "use_weight_windows", true);
    m_use_div_j_fallback = query_bool(pp, "use_div_j_fallback", true);
    m_force_field_adapters = query_bool(pp, "force_field_adapters", false);
    m_debug_mpi_trace = query_bool(pp, "debug_mpi_trace", false);
    m_debug_disable_transport = query_bool(pp, "debug_disable_transport", false);
    m_debug_disable_diagnostics = query_bool(pp, "debug_disable_diagnostics", false);
    m_debug_skip_poisson_solve = query_bool(pp, "debug_skip_poisson_solve", false);
    m_debug_disable_field_copyback = query_bool(pp, "debug_disable_field_copyback", false);
    m_debug_disable_checkpoint = query_bool(pp, "debug_disable_checkpoint", false);
    m_cloud_current_closure = query_bool(pp, "cloud_current_closure", false);
    m_positron_transport_input_enabled = query_bool(pp, "enable_positron_transport", false);
    m_enable_particle_thinning = query_bool(pp, "enable_particle_thinning", false);
    m_preserve_weight_budget = query_bool(pp, "preserve_weight_budget", true);
    m_preserve_energy_budget = query_bool(pp, "preserve_energy_budget", true);
    std::string photon_feedback_text = m_photon_feedback_input_enabled ? "1" : "0";
    pp.query("photon_feedback", photon_feedback_text);
    photon_feedback_text = lower_copy(photon_feedback_text);
    m_photon_feedback_input_enabled =
        photon_feedback_text == "1" || photon_feedback_text == "true"
        || photon_feedback_text == "enabled" || photon_feedback_text == "enable";
    query_real(pp, "low_energy_cutoff_eV", m_low_energy_cutoff_eV);
    m_hard_moller_secondary_threshold_input_set =
        pp.query(
            "hard_moller_secondary_threshold_eV",
            m_hard_moller_secondary_threshold_eV) > 0;
    query_real(pp, "photon_cutoff_eV", m_photon_cutoff_eV);
    pp.query("case_id", m_case_id);
    pp.query("seed_schedule_path", m_seed_schedule_path);
    pp.query("seed_species", m_seed_species_name);
    pp.query("electron_species", m_seed_species_name);
    pp.query("photon_species", m_photon_species_name);
    pp.query("positron_species", m_positron_species_name);
    pp.query("interaction_table_manifest", m_interaction_table_manifest_path);
    pp.query("output_dir", m_output_dir);
    m_video_diag_enable = query_bool(pp, "video_diag_enable", false);
    m_fluid_continuation_export_enable =
        query_bool(pp, "fluid_continuation_export_enable", false);
    pp.query("video_diag_output_dir", m_video_diag_output_dir);
    pp.query("video_diag_frame_schedule_file", m_video_diag_frame_schedule_path);
    pp.query("fluid_continuation_export_dir", m_fluid_continuation_export_dir);
    pp.query("fluid_continuation_export_time_s", m_fluid_continuation_export_time_s);
    pp.query("video_diag_nr", m_video_diag_nr);
    pp.query("video_diag_nz", m_video_diag_nz);
    pp.query("video_diag_r_min_m", m_video_diag_r_min_m);
    pp.query("video_diag_r_max_m", m_video_diag_r_max_m);
    pp.query("video_diag_z_min_m", m_video_diag_z_min_m);
    pp.query("video_diag_z_max_m", m_video_diag_z_max_m);
    pp.query("video_diag_energy_threshold_eV", m_video_diag_energy_threshold_eV);
    pp.query("ion_mobility_model", m_ion_mobility_model);
    m_ion_mobility_model = lower_copy(m_ion_mobility_model);
    if (m_ion_mobility_model.empty()) {
        m_ion_mobility_model = "absolute";
    }
    if (m_ion_mobility_model != "absolute"
        && m_ion_mobility_model != "reduced_stp_density_scaled") {
        amrex::Abort(
            "rrea.ion_mobility_model must be 'absolute' or "
            "'reduced_stp_density_scaled'");
    }
    pp.query(
        "positive_ion_reduced_mobility_stp_m2_per_vs",
        m_positive_ion_reduced_mobility_stp_m2_per_vs);
    pp.query(
        "negative_ion_reduced_mobility_stp_m2_per_vs",
        m_negative_ion_reduced_mobility_stp_m2_per_vs);
    pp.query("ion_mobility_density_ratio_floor", m_ion_mobility_density_ratio_floor);
    if (m_positive_ion_reduced_mobility_stp_m2_per_vs <= amrex::Real(0.0)
        || m_negative_ion_reduced_mobility_stp_m2_per_vs <= amrex::Real(0.0)
        || m_ion_mobility_density_ratio_floor <= amrex::Real(0.0)) {
        amrex::Abort(
            "rrea ion mobility constants and density floor must be positive");
    }
    m_advance_config.fluid.ion_mobility_model = m_ion_mobility_model;
    m_advance_config.fluid.positive_ion_reduced_mobility_stp_m2_per_vs =
        m_positive_ion_reduced_mobility_stp_m2_per_vs;
    m_advance_config.fluid.negative_ion_reduced_mobility_stp_m2_per_vs =
        m_negative_ion_reduced_mobility_stp_m2_per_vs;
    m_advance_config.fluid.ion_mobility_density_ratio_floor =
        m_ion_mobility_density_ratio_floor;
    pp.query("debug_mpi_trace_dir", m_debug_mpi_trace_dir);
    pp.query("diag_interval", m_diag_interval);
    pp.query("mesh_diag_interval", m_mesh_diag_interval);
    pp.query("max_electron_macros", m_max_electron_macros);
    pp.query("max_photon_macros", m_max_photon_macros);
    pp.query("max_positron_macros", m_max_positron_macros);
    query_real(pp, "min_secondary_weight", m_min_secondary_weight);
    query_real(pp, "max_secondary_weight", m_max_secondary_weight);
    // electron_positron_macro_cap (EM/fluid review 2026-07): the macro caps
    // are implemented (photon + electron + positron roulettes), but the
    // remaining weight-window knobs are still parsed-only.  Warn instead of
    // silently ignoring them so a deck cannot imply behavior that does not
    // exist.
    for (char const* dead_knob : {
             "use_weight_windows",
             "enable_particle_thinning",
             "min_secondary_weight",
             "max_secondary_weight"}) {
        if (pp.contains(dead_knob)) {
            amrex::Warning(
                std::string("rrea.") + dead_knob
                + " is parsed but NOT implemented: no weight-window/thinning "
                  "behavior is attached to it (the max_*_macros roulette caps "
                  "are the only population controls).");
        }
    }
    if (m_debug_mpi_trace && m_debug_mpi_trace_dir.empty()) {
        m_debug_mpi_trace_dir = join_path(m_output_dir, "mpi_trace");
    }
    if (m_video_diag_enable) {
        if (m_video_diag_output_dir.empty()) {
            m_video_diag_output_dir = join_path(m_output_dir, "rrea_video");
        }
        if (m_video_diag_frame_schedule_path.empty()) {
            amrex::Abort(
                "rrea.video_diag_enable=1 requires rrea.video_diag_frame_schedule_file");
        }
        if (m_video_diag_nr <= 0 || m_video_diag_nz <= 0) {
            amrex::Abort("rrea.video_diag_nr and rrea.video_diag_nz must be positive");
        }
        if (std::isfinite(static_cast<double>(m_video_diag_r_min_m))
            && std::isfinite(static_cast<double>(m_video_diag_r_max_m))
            && m_video_diag_r_max_m <= m_video_diag_r_min_m) {
            amrex::Abort("rrea.video_diag_r_max_m must exceed rrea.video_diag_r_min_m");
        }
        if (std::isfinite(static_cast<double>(m_video_diag_z_min_m))
            && std::isfinite(static_cast<double>(m_video_diag_z_max_m))
            && m_video_diag_z_max_m <= m_video_diag_z_min_m) {
            amrex::Abort("rrea.video_diag_z_max_m must exceed rrea.video_diag_z_min_m");
        }
        if (m_video_diag_energy_threshold_eV <= amrex::Real(0.0)) {
            amrex::Abort("rrea.video_diag_energy_threshold_eV must be positive");
        }
        LoadVideoFrameSchedule();
    }
    if (m_fluid_continuation_export_enable) {
        if (m_fluid_continuation_export_dir.empty()) {
            m_fluid_continuation_export_dir =
                join_path(m_output_dir, "fluid_continuation_handoff");
        }
        if (m_fluid_continuation_export_time_s < amrex::Real(0.0)) {
            amrex::Abort("rrea.fluid_continuation_export_time_s must be non-negative");
        }
    }

    if (m_seed_schedule_path.empty()) {
        amrex::ParmParse pp_electrons("rrea_electrons");
        pp_electrons.query("source_schedule_file", m_seed_schedule_path);
        pp_electrons.query("source_schedule_case_id", m_case_id);
    }

    std::string method = "implicit_conductivity_poisson";
    pp.query("field_update_method", method);
    if (m_enabled && method != "implicit_conductivity_poisson") {
        amrex::Abort("rrea.field_update_method must be implicit_conductivity_poisson");
    }

    pp.query("fluid_attachment_frequency_s", m_advance_config.fluid.attachment_frequency_s);
    // density_scaled_fluid_coefficients (EM/fluid review 2026-07):
    // nu(rho) = attachment_nu2_stp_s*rho + attachment_nu3_stp_s*rho^2 when
    // fluid_attachment_model = density_scaled; the default "constant" keeps
    // the legacy attachment_frequency_s bit-exactly.
    pp.query("fluid_attachment_model", m_advance_config.fluid.attachment_model);
    m_advance_config.fluid.attachment_model =
        lower_copy(m_advance_config.fluid.attachment_model);
    if (m_advance_config.fluid.attachment_model.empty()) {
        m_advance_config.fluid.attachment_model = "constant";
    }
    if (m_advance_config.fluid.attachment_model != "constant"
        && m_advance_config.fluid.attachment_model != "density_scaled") {
        amrex::Abort(
            "rrea.fluid_attachment_model must be 'constant' or 'density_scaled'");
    }
    pp.query("attachment_nu2_stp_s", m_advance_config.fluid.attachment_nu2_stp_s);
    pp.query("attachment_nu3_stp_s", m_advance_config.fluid.attachment_nu3_stp_s);
    if (!std::isfinite(m_advance_config.fluid.attachment_nu2_stp_s)
        || !std::isfinite(m_advance_config.fluid.attachment_nu3_stp_s)
        || m_advance_config.fluid.attachment_nu2_stp_s < 0.0
        || m_advance_config.fluid.attachment_nu3_stp_s < 0.0) {
        amrex::Abort(
            "rrea.attachment_nu2_stp_s / attachment_nu3_stp_s must be finite and non-negative");
    }
    pp.query("fluid_recombination_coefficient_m3_s", m_advance_config.fluid.recombination_coefficient_m3_per_s);
    pp.query("recombination_coefficient_m3_per_s", m_advance_config.fluid.recombination_coefficient_m3_per_s);
    pp.query("electron_mobility_m2_V_s", m_advance_config.fluid.electron_mobility_m2_per_vs);
    pp.query("electron_mobility_m2_per_vs", m_advance_config.fluid.electron_mobility_m2_per_vs);
    pp.query("positive_ion_mobility_m2_V_s", m_advance_config.fluid.positive_ion_mobility_m2_per_vs);
    pp.query("positive_ion_mobility_m2_per_vs", m_advance_config.fluid.positive_ion_mobility_m2_per_vs);
    pp.query("negative_ion_mobility_m2_V_s", m_advance_config.fluid.negative_ion_mobility_m2_per_vs);
    pp.query("negative_ion_mobility_m2_per_vs", m_advance_config.fluid.negative_ion_mobility_m2_per_vs);
    m_advance_config.fluid.ion_drift_enable = query_bool(pp, "ion_drift_enable", false);
    // conduction_charge_persistence_fix: electron drift persists the
    // conduction (screening) charge and defaults ON; disabling it restores
    // the legacy memoryless field response and is for diagnostics only.
    m_advance_config.fluid.electron_drift_enable = query_bool(
        pp,
        "electron_drift_enable",
        m_advance_config.fluid.electron_drift_enable);
    pp.query("electron_mobility_model", m_advance_config.fluid.electron_mobility_model);
    pp.query(
        "electron_reduced_mobility_stp_m2_per_vs",
        m_advance_config.fluid.electron_reduced_mobility_stp_m2_per_vs);
    pp.query("ion_drift_cfl", m_advance_config.fluid.ion_drift_cfl);
    if (m_advance_config.fluid.ion_drift_cfl <= amrex::Real(0.0)
        || m_advance_config.fluid.ion_drift_cfl > amrex::Real(1.0)) {
        amrex::Abort("rrea.ion_drift_cfl must be in (0, 1]");
    }
    pp.query("poisson_relative_tolerance", m_advance_config.poisson.relative_tolerance);
    pp.query("poisson_absolute_tolerance", m_advance_config.poisson.absolute_tolerance);
    pp.query("poisson_max_iter", m_advance_config.poisson.max_mg_iterations);
    pp.query("poisson_max_mg_iterations", m_advance_config.poisson.max_mg_iterations);
    pp.query("initial_field_mode", m_initial_field_mode);
    m_initial_field_mode = lower_copy(m_initial_field_mode);
    if (m_initial_field_mode.empty()) {
        m_initial_field_mode = "constant";
    }
    if (m_initial_field_mode != "constant" && m_initial_field_mode != "altitude_profile") {
        amrex::Abort("rrea.initial_field_mode must be 'constant' or 'altitude_profile'");
    }
    pp.query("acceleration_field_V_m", m_advance_config.field_initializer.ez_acceleration_v_per_m);
    pp.query("acceleration_field_v_per_m", m_advance_config.field_initializer.ez_acceleration_v_per_m);
    amrex::Real profile_e0_peak_v_per_m =
        std::abs(m_advance_config.field_initializer.ez_acceleration_v_per_m);
    int profile_e0_key_count = 0;
    profile_e0_key_count += pp.query("profile_e0_peak_V_m", profile_e0_peak_v_per_m);
    profile_e0_key_count += pp.query("profile_e0_peak_v_per_m", profile_e0_peak_v_per_m);
    if (profile_e0_key_count > 0) {
        m_advance_config.field_initializer.ez_acceleration_v_per_m =
            -std::abs(profile_e0_peak_v_per_m);
    }
    pp.query("acceleration_z_max_m", m_advance_config.field_initializer.acceleration_z_max_m);
    pp.query("profile_altitude_msl_at_z0_m", m_profile_altitude_msl_at_z0_m);
    m_advance_config.field_initializer.profile_altitude_msl_at_z0_m =
        m_profile_altitude_msl_at_z0_m;
    pp.query(
        "profile_phi_integration_step_m",
        m_advance_config.field_initializer.profile_phi_integration_step_m);
    pp.query("field_profile_path", m_field_profile_path);
    std::string field_profile_altitude_column = "altitude_km_MSL";
    std::string field_profile_value_column = "minus_Ez_kV_per_m";
    pp.query("field_profile_altitude_column", field_profile_altitude_column);
    pp.query("field_profile_value_column", field_profile_value_column);
    bool const field_profile_path_provided = !m_field_profile_path.empty();
    if (field_profile_path_provided && m_initial_field_mode != "altitude_profile") {
        amrex::Abort(
            "rrea.field_profile_path requires rrea.initial_field_mode=altitude_profile");
    }
    if (m_initial_field_mode == "altitude_profile") {
        if (m_field_profile_path.empty()) {
            amrex::Abort("rrea.initial_field_mode=altitude_profile requires rrea.field_profile_path");
        }
        if (std::abs(m_advance_config.field_initializer.ez_acceleration_v_per_m)
            <= amrex::Real(0.0)) {
            amrex::Abort("rrea.profile_e0_peak_v_per_m must be non-zero for altitude_profile");
        }
        m_advance_config.field_initializer.use_altitude_profile = true;
        m_advance_config.field_initializer.ez_altitude_profile.LoadCsv(
            m_field_profile_path,
            field_profile_altitude_column,
            field_profile_value_column,
            amrex::Real(1000.0),
            amrex::Real(1000.0));
    }
    pp.query("cloud_current_radius_m", m_cloud_current_radius_m);
    pp.query("cloud_current_z_min_m", m_cloud_current_z_min_m);
    pp.query("cloud_current_z_max_m", m_cloud_current_z_max_m);
    pp.query("cloud_current_closure_mode", m_cloud_current_closure_mode);
    m_cloud_current_closure_mode = lower_copy(m_cloud_current_closure_mode);
    if (m_cloud_current_closure_mode.empty() || m_cloud_current_closure_mode == "smooth") {
        m_cloud_current_closure_mode = "smooth_weighted";
    }
    if (m_cloud_current_closure_mode != "smooth_weighted") {
        amrex::Abort(
            "rrea.cloud_current_closure_mode currently supports only 'smooth_weighted'");
    }
    pp.query("cloud_current_smooth_passes", m_cloud_current_smooth_passes);
    pp.query(
        "cloud_current_min_carrier_volume_fraction",
        m_cloud_current_min_carrier_volume_fraction);
    if (m_cloud_current_smooth_passes < 0) {
        amrex::Abort("rrea.cloud_current_smooth_passes must be non-negative");
    }
    if (!std::isfinite(static_cast<double>(m_cloud_current_min_carrier_volume_fraction))
        || m_cloud_current_min_carrier_volume_fraction < amrex::Real(0.0)) {
        amrex::Abort("rrea.cloud_current_min_carrier_volume_fraction must be finite and non-negative");
    }
    pp.query("profile_active_z_min_m", m_profile_active_z_min_m);
    pp.query("profile_active_z_max_m", m_profile_active_z_max_m);
    pp.query("profile_injection_z_min_m", m_profile_injection_z_min_m);
    pp.query("profile_injection_z_max_m", m_profile_injection_z_max_m);
    auto const validate_optional_z_band =
        [](char const* name, amrex::Real z_min, amrex::Real z_max) {
            bool const min_set = std::isfinite(static_cast<double>(z_min));
            bool const max_set = std::isfinite(static_cast<double>(z_max));
            if (min_set != max_set) {
                amrex::Abort(std::string("rrea.") + name + " requires both z_min_m and z_max_m");
            }
            if (min_set && z_max <= z_min) {
                amrex::Abort(std::string("rrea.") + name + " requires z_max_m > z_min_m");
            }
        };
    validate_optional_z_band(
        "profile_active",
        m_profile_active_z_min_m,
        m_profile_active_z_max_m);
    validate_optional_z_band(
        "profile_injection",
        m_profile_injection_z_min_m,
        m_profile_injection_z_max_m);
    if (m_cloud_current_closure && m_cloud_current_z_max_m <= m_cloud_current_z_min_m) {
        amrex::Abort(
            "rrea.cloud_current_closure=1 requires cloud_current_z_max_m > cloud_current_z_min_m");
    }
    pp.query("cloud_charging_current_density_A_m2", m_cloud_charging_current_density_A_m2);
    pp.query("debug_uniform_ne_low_m3", m_debug_uniform_ne_low_m3);
    pp.query("debug_uniform_ne_radius_m", m_debug_uniform_ne_radius_m);
    pp.query("debug_uniform_ne_z_min_m", m_debug_uniform_ne_z_min_m);
    pp.query("debug_uniform_ne_z_max_m", m_debug_uniform_ne_z_max_m);
    m_debug_uniform_ne_apply_once =
        query_bool(pp, "debug_uniform_ne_apply_once", m_debug_uniform_ne_apply_once);

    m_air_config.low_energy_cutoff_eV = m_low_energy_cutoff_eV;
    m_air_config.photon_cutoff_eV = m_photon_cutoff_eV;
    m_air_config.debug_fixed_ionization_source =
        query_bool(pp, "debug_fixed_ionization_source", false);
    pp.query("fixed_ionization_source_weight", m_air_config.fixed_ionization_source_weight);
    pp.query("fixed_ionization_secondary_eV", m_air_config.fixed_ionization_secondary_eV);
    pp.query("fixed_ionization_loss_eV", m_air_config.fixed_ionization_loss_eV);

    long long parsed_seed = static_cast<long long>(m_rng_seed);
    pp.query("rng_seed", parsed_seed);
    m_rng_seed = static_cast<std::uint64_t>(std::max(parsed_seed, 0LL));
    m_rng_scheme = RreaRng::Scheme();
    std::string air_density_model = "constant_altitude";
    pp.query("air_density_model", air_density_model);
    air_density_model = lower_copy(air_density_model);
    if (air_density_model.empty()) {
        air_density_model = "constant_altitude";
    }
    if (air_density_model != "constant_altitude" && air_density_model != "altitude_profile") {
        amrex::Abort("rrea.air_density_model must be 'constant_altitude' or 'altitude_profile'");
    }
    pp.query("transport_density_ratio", m_transport_density_ratio);
    if (m_transport_density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("rrea.transport_density_ratio must be positive");
    }
    m_advance_config.fluid.transport_density_ratio = m_transport_density_ratio;
    pp.query("density_profile_path", m_density_profile_path);
    pp.query("transport_density_profile_path", m_density_profile_path);
    if (!m_density_profile_path.empty() && air_density_model != "altitude_profile") {
        amrex::Abort(
            "rrea.density_profile_path requires rrea.air_density_model=altitude_profile");
    }
    std::string density_profile_altitude_column = "altitude_km_MSL";
    std::string density_profile_value_column = "neutral_number_density_ratio_to_sea_level";
    pp.query("density_profile_altitude_column", density_profile_altitude_column);
    pp.query("density_profile_value_column", density_profile_value_column);
    m_transport_density_profile_enabled = air_density_model == "altitude_profile";
    if (m_transport_density_profile_enabled) {
        if (m_density_profile_path.empty()) {
            amrex::Abort("rrea.air_density_model=altitude_profile requires rrea.density_profile_path");
        }
        m_transport_density_profile.LoadCsv(
            m_density_profile_path,
            density_profile_altitude_column,
            density_profile_value_column,
            amrex::Real(1000.0),
            amrex::Real(1.0));
    }
    m_air_config.particle_interaction.rng_seed = m_rng_seed;
    m_air_config.particle_interaction.density_ratio = m_transport_density_ratio;
    pp.query("transport_test_mode", m_air_config.particle_interaction.test_mode);
    pp.query("transport_event_weight", m_air_config.particle_interaction.event_weight);
    pp.query("transport_primary_energy_eV", m_air_config.particle_interaction.primary_energy_eV);
    pp.query("transport_secondary_energy_eV", m_air_config.particle_interaction.secondary_energy_eV);
    pp.query("transport_photon_energy_eV", m_air_config.particle_interaction.photon_energy_eV);
    // photon_transport_fix_2026_07/photon_beam_validator: optional test-only
    // monoenergetic photon pencil beam driving the FIX-4A absorption-profile
    // validator.  Default macro count 0 => never injects => production decks are
    // unaffected and byte-identical.
    {
        long long photon_beam_macros = 0;
        pp.query("transport_photon_beam_macros", photon_beam_macros);
        m_air_config.particle_interaction.photon_beam_macros =
            static_cast<std::uint64_t>(std::max(photon_beam_macros, 0LL));
    }
    pp.query(
        "transport_photon_beam_energy_eV",
        m_air_config.particle_interaction.photon_beam_energy_eV);
    pp.query(
        "transport_photon_beam_z0_m",
        m_air_config.particle_interaction.photon_beam_z0_m);
    pp.query(
        "transport_photon_beam_radius_m",
        m_air_config.particle_interaction.photon_beam_radius_m);
    pp.query(
        "transport_photon_beam_weight",
        m_air_config.particle_interaction.photon_beam_weight);
    pp.query(
        "transport_photon_beam_inject_step",
        m_air_config.particle_interaction.photon_beam_inject_step);
    pp.query(
        "transport_max_optical_depth_per_substep",
        m_air_config.particle_interaction.max_optical_depth_per_substep);
    long long max_subcycles =
        static_cast<long long>(m_air_config.particle_interaction.max_subcycles);
    pp.query("transport_max_subcycles", max_subcycles);
    m_air_config.particle_interaction.max_subcycles =
        static_cast<std::uint64_t>(std::max(max_subcycles, 1LL));
    pp.query(
        "transport_table_energy_guard_fraction",
        m_air_config.particle_interaction.table_energy_guard_fraction);
    m_air_config.particle_interaction.debug_disable_photon_feedback =
        query_bool(pp, "debug_disable_photon_feedback", false);
    pp.query(
        "debug_photon_feedback_rate_scale",
        m_air_config.particle_interaction.debug_photon_feedback_rate_scale);
    pp.query(
        "debug_bremsstrahlung_rate_scale",
        m_air_config.particle_interaction.debug_bremsstrahlung_rate_scale);
    pp.query(
        "debug_compton_channel_scale",
        m_air_config.particle_interaction.debug_compton_channel_scale);
    pp.query(
        "debug_photoelectric_channel_scale",
        m_air_config.particle_interaction.debug_photoelectric_channel_scale);
    pp.query(
        "debug_pair_channel_scale",
        m_air_config.particle_interaction.debug_pair_channel_scale);
    pp.query(
        "debug_positron_bremsstrahlung_rate_scale",
        m_air_config.particle_interaction.debug_positron_bremsstrahlung_rate_scale);
    m_air_config.particle_interaction.strict_transport_guards =
        query_bool(pp, "transport_strict_guards", true);

    auto const validate_debug_scale = [](amrex::Real value, char const* name) {
        if (!std::isfinite(static_cast<double>(value)) || value < amrex::Real(0.0)) {
            amrex::Abort(std::string("rrea.") + name + " must be finite and nonnegative");
        }
    };
    validate_debug_scale(
        m_air_config.particle_interaction.debug_photon_feedback_rate_scale,
        "debug_photon_feedback_rate_scale");
    validate_debug_scale(
        m_air_config.particle_interaction.debug_bremsstrahlung_rate_scale,
        "debug_bremsstrahlung_rate_scale");
    validate_debug_scale(
        m_air_config.particle_interaction.debug_compton_channel_scale,
        "debug_compton_channel_scale");
    validate_debug_scale(
        m_air_config.particle_interaction.debug_photoelectric_channel_scale,
        "debug_photoelectric_channel_scale");
    validate_debug_scale(
        m_air_config.particle_interaction.debug_pair_channel_scale,
        "debug_pair_channel_scale");
    validate_debug_scale(
        m_air_config.particle_interaction.debug_positron_bremsstrahlung_rate_scale,
        "debug_positron_bremsstrahlung_rate_scale");

    // photon_transport_fix_2026_07/debug_scale_boost_warning: the per-channel
    // debug scales are applied as call-site *thinning* only (the thinning draw
    // uses PhotonChannel + 1000; see RreaParticleInteraction.cpp).  A value
    // > 1 cannot boost a channel -- it is silently clamped to thinning-only (1.0).
    // Warn so a mistuned debug_transport_sensitivity input is visible instead of
    // being quietly ignored.  (Rate scales above keep >1 boosting semantics.)
    auto const warn_if_channel_boost = [](amrex::Real value, char const* name) {
        if (value > amrex::Real(1.0)) {
            amrex::Warning(
                std::string("rrea.") + name
                + " > 1 is not supported: photon channel debug scales thin only, "
                  "so this value is treated as 1.0 (no boosting).");
        }
    };
    warn_if_channel_boost(
        m_air_config.particle_interaction.debug_compton_channel_scale,
        "debug_compton_channel_scale");
    warn_if_channel_boost(
        m_air_config.particle_interaction.debug_photoelectric_channel_scale,
        "debug_photoelectric_channel_scale");
    warn_if_channel_boost(
        m_air_config.particle_interaction.debug_pair_channel_scale,
        "debug_pair_channel_scale");

    m_parameters_read = true;
}

void RreaWarpXCoupling::InitFromWarpX(WarpX& warpx)
{
    ReadParameters();
    if (!m_enabled || m_initialized) {
        return;
    }

    BuildBindings(warpx);
    LoadSeedSchedule();
    LoadInteractionTables();

    amrex::Vector<RreaEventAccumulatorLevelBinding> event_bindings;
    event_bindings.reserve(m_level_bindings.size());
    for (auto const& binding : m_level_bindings) {
        event_bindings.push_back(RreaEventAccumulatorLevelBinding{
            binding.geom,
            binding.box_array,
            binding.distribution_map});
    }

    m_advance = std::make_unique<RreaAmrexAdvance>(m_level_bindings, 1);
    // offrank_event_deposit_fix: 4 grow cells cover backtracked photon
    // interaction points up to 4 cells off-box (c*dt = 0.75 m needs 1 cell at
    // the production dz = 5 m, 2 at the smoke dz ~ 0.57 m); deposits land in
    // the grow region and SumBoundary routes them to the owning rank.
    m_events = std::make_unique<RreaEventAccumulator>(event_bindings, 4);
    m_air_interaction = std::make_unique<RreaAirInteraction>(m_air_config);
    m_initialized = true;
    LoadPendingCheckpointIfAny();

    amrex::Print() << "RREA coupling initialized: implicit conductivity Poisson"
                   << ", low_energy_cutoff_eV=" << m_low_energy_cutoff_eV
                   << ", replace_warpx_poisson=" << (m_replace_warpx_poisson ? 1 : 0)
                   << ", seed_events=" << m_seed_schedule.Size()
                   << ", seed_sha256=" << m_seed_schedule.Sha256()
                   << ", table_manifest_sha256=" << m_interaction_tables.ManifestSha256()
                   << ", photon_feedback=" << (m_interaction_tables.PhotonFeedbackEnabled() ? 1 : 0)
                   << ", positron_transport=" << (m_positron_transport_input_enabled ? 1 : 0)
                   << ", initial_field_mode=" << m_initial_field_mode
                   << ", density_profile=" << (m_transport_density_profile_enabled ? 1 : 0)
                   << ", altitude_z0_msl_m=" << m_profile_altitude_msl_at_z0_m
                   << ", cloud_current_closure=" << (m_cloud_current_closure ? 1 : 0)
                   << ", cloud_current_radius_m=" << m_cloud_current_radius_m
                   << ", cloud_current_closure_mode=" << m_cloud_current_closure_mode
                   << ", cloud_current_smooth_passes=" << m_cloud_current_smooth_passes
                   << ", rng_scheme=" << m_rng_scheme
                   << "\n";
}

void RreaWarpXCoupling::LoadSeedSchedule()
{
    if (m_schedule_loaded) {
        return;
    }
    // RreaSeedSchedule owns parsing, sorting, and SHA256 provenance.
    if (!m_seed_schedule_path.empty()) {
        m_seed_schedule.Load(m_seed_schedule_path, m_case_id);
    }
    m_schedule_loaded = true;
}

void RreaWarpXCoupling::LoadInteractionTables()
{
    if (m_interaction_tables_loaded) {
        return;
    }
    bool const needs_tables =
        !m_air_config.debug_fixed_ionization_source
        || !m_interaction_table_manifest_path.empty();
    if (!needs_tables) {
        m_interaction_tables_loaded = true;
        return;
    }
    if (m_interaction_table_manifest_path.empty()) {
        amrex::Abort(
            "RREA Milestone C transport requires "
            "rrea.interaction_table_manifest unless debug fixed source is enabled");
    }
    m_interaction_tables.Load(m_interaction_table_manifest_path);
    amrex::Real const manifest_hard_moller_threshold =
        m_interaction_tables.HardMollerSecondaryThresholdEv();
    if (manifest_hard_moller_threshold > amrex::Real(0.0)) {
        if (m_hard_moller_secondary_threshold_input_set) {
            amrex::Real const denom =
                amrex::max(std::abs(manifest_hard_moller_threshold), amrex::Real(1.0));
            if (std::abs(m_hard_moller_secondary_threshold_eV - manifest_hard_moller_threshold)
                / denom > amrex::Real(1.0e-9)) {
                amrex::Abort(
                    "rrea.hard_moller_secondary_threshold_eV does not match "
                    "the selected interaction-table manifest");
            }
        } else {
            m_hard_moller_secondary_threshold_eV = manifest_hard_moller_threshold;
        }
    }
    // cutoff_threshold_coherence_warning (e-/e+ transport review 2026-07, B3):
    // the transport's demotion rule ("demote below the hard-secondary threshold
    // when locally nonrunaway") and the sub-cutoff secondary branches assume
    // low_energy_cutoff_eV < hard_moller_secondary_threshold_eV.  An inverted
    // configuration is not aborted (the branches are convention-correct either
    // way) but is almost certainly a deck mistake -- surface it once.
    if (m_hard_moller_secondary_threshold_eV > amrex::Real(0.0)
        && m_low_energy_cutoff_eV >= m_hard_moller_secondary_threshold_eV) {
        std::ostringstream warn;
        warn << "RREA config: rrea.low_energy_cutoff_eV (" << m_low_energy_cutoff_eV
             << ") >= hard_moller_secondary_threshold_eV ("
             << m_hard_moller_secondary_threshold_eV
             << "); the demotion band is empty and hard secondaries can spawn "
                "below the transport cutoff -- check the deck";
        amrex::Warning(warn.str());
    }
    bool const debug_photon_off =
        m_air_config.particle_interaction.debug_disable_photon_feedback
        || m_air_config.particle_interaction.debug_photon_feedback_rate_scale
            <= amrex::Real(0.0);
    if (!m_photon_feedback_input_enabled && !debug_photon_off) {
        amrex::Abort(
            "the loaded RREA MC/PIC manifest requires "
            "rrea.photon_feedback = 1 unless an explicit debug photon-off run is selected");
    }
    if (!m_positron_transport_input_enabled && !debug_photon_off) {
        amrex::Abort(
            "the loaded RREA MC/PIC manifest requires "
            "rrea.enable_positron_transport = 1 unless an explicit debug photon-off run is selected");
    }

    // photon_transport_fix_2026_07/table_range_startup_guard: fail (or warn) at
    // load time -- not mid-run -- when a configured cutoff sits below a required
    // table's minimum energy.  Photon-side lookups hard-abort out of range
    // (un-clamped Interpolate), so a photon at photon_cutoff_eV < table_min, or an
    // electron just above the brems entry threshold but below the brems table
    // minimum, would abort a long run mid-flight; assert those fail-closed.  The
    // positron MFP lookups instead CLAMP below the table minimum
    // (interpolate_clamped_energy), so a cutoff below their min silently biases the
    // [cutoff, table_min] band rather than crashing -- surface that with a one-time
    // warning (do not hide the low-energy modeling gap) but do not abort.  A tiny
    // relative tolerance avoids a spurious trip when table_min == cutoff exactly.
    amrex::Real const tol = amrex::Real(1.0) + amrex::Real(1.0e-9);
    auto abort_below = [](char const* name, amrex::Real table_min, amrex::Real cutoff) {
        amrex::Abort(
            std::string("RREA transport startup guard: table '") + name
            + "' minimum energy " + std::to_string(table_min)
            + " eV is above the configured cutoff " + std::to_string(cutoff)
            + " eV; a particle at the cutoff would abort this run mid-flight. "
              "Raise the cutoff or extend the table down to the cutoff.");
    };
    auto warn_clamped = [](char const* name, amrex::Real table_min, amrex::Real cutoff) {
        amrex::Warning(
            std::string("RREA transport startup guard: table '") + name
            + "' minimum energy " + std::to_string(table_min)
            + " eV is above the cutoff " + std::to_string(cutoff)
            + " eV; particles in [cutoff, table_min] use the clamped table-minimum "
              "value (that low-energy band's rate is biased, not crashed).");
    };
    amrex::Real lo = amrex::Real(0.0);
    amrex::Real hi = amrex::Real(0.0);
    // Fail-closed: un-clamped photon-side lookups.
    if (m_interaction_tables.TableEnergyRangeEv("photon_interaction_mfp_air", lo, hi)
        && lo > m_photon_cutoff_eV * tol) {
        abort_below("photon_interaction_mfp_air", lo, m_photon_cutoff_eV);
    }
    if (m_interaction_tables.TableEnergyRangeEv("bremsstrahlung_mfp_air", lo, hi)
        && lo > m_photon_cutoff_eV * tol) {
        abort_below("bremsstrahlung_mfp_air", lo, m_photon_cutoff_eV);
    }
    if (m_interaction_tables.PhotonChannelEnergyRangeEv(lo, hi)
        && lo > m_photon_cutoff_eV * tol) {
        abort_below("photon_channel_probabilities_air", lo, m_photon_cutoff_eV);
    }
    if (m_interaction_tables.ConditionalCdfEnergyRangeEv("brems_photon_energy_cdf_air", lo, hi)
        && lo > m_photon_cutoff_eV * tol) {
        abort_below("brems_photon_energy_cdf_air", lo, m_photon_cutoff_eV);
    }
    if (m_interaction_tables.PhotoelectricSubshellEnergyRangeEv(lo, hi)
        && lo > m_photon_cutoff_eV * tol) {
        abort_below("photoelectric_subshell_cdf_air", lo, m_photon_cutoff_eV);
    }
    // Informational: clamped positron MFP lookups.
    if (m_interaction_tables.TableEnergyRangeEv("positron_bremsstrahlung_mfp_air", lo, hi)
        && lo > m_low_energy_cutoff_eV * tol) {
        warn_clamped("positron_bremsstrahlung_mfp_air", lo, m_low_energy_cutoff_eV);
    }
    if (m_interaction_tables.TableEnergyRangeEv("positron_annihilation_mfp_air", lo, hi)
        && lo > m_low_energy_cutoff_eV * tol) {
        warn_clamped("positron_annihilation_mfp_air", lo, m_low_energy_cutoff_eV);
    }
    if (m_interaction_tables.TableEnergyRangeEv("positron_hard_bhabha_mfp_air", lo, hi)
        && lo > m_low_energy_cutoff_eV * tol) {
        warn_clamped("positron_hard_bhabha_mfp_air", lo, m_low_energy_cutoff_eV);
    }
    m_interaction_tables_loaded = true;
}

void RreaWarpXCoupling::LoadPendingCheckpointIfAny()
{
    if (!m_pending_checkpoint_dir.empty()) {
        ReadMeshFields(m_pending_checkpoint_dir);
        ReadMetadata(m_pending_checkpoint_dir);
        ++m_checkpoint_read_count;
        amrex::Print() << "RREA checkpoint restored from "
                       << m_pending_checkpoint_dir
                       << ", next_seed_event=" << m_next_seed_event
                       << ", injected_macro_count=" << m_injected_macro_count
                       << "\n";
        m_pending_checkpoint_dir.clear();
    }
}

void RreaWarpXCoupling::BuildBindings(WarpX& warpx)
{
    using ablastr::fields::Direction;
    using ::warpx::fields::FieldType;

    if (warpx.finestLevel() > 0) {
        amrex::Abort("RREA coupling currently requires amr.max_level = 0");
    }

    auto& fields = warpx.GetMultiFabRegister();
    int const finest_level = warpx.finestLevel();
    m_level_bindings.clear();
    m_rho_pic_old.clear();
    m_div_j_pic.clear();
    m_rho_pic_old_initialized.clear();
    m_native_phi.clear();
    m_native_rho.clear();
    m_native_er.clear();
    m_native_ez.clear();
    m_phi_adapter.clear();
    m_rho_adapter.clear();
    m_er_adapter.clear();
    m_ez_adapter.clear();
    m_density_ratio_fields.clear();
    m_using_field_adapters = false;
    m_level_bindings.reserve(finest_level + 1);
    m_rho_pic_old.reserve(finest_level + 1);
    m_div_j_pic.reserve(finest_level + 1);
    m_rho_pic_old_initialized.reserve(finest_level + 1);
    m_native_phi.reserve(finest_level + 1);
    m_native_rho.reserve(finest_level + 1);
    m_native_er.reserve(finest_level + 1);
    m_native_ez.reserve(finest_level + 1);
    m_phi_adapter.reserve(finest_level + 1);
    m_rho_adapter.reserve(finest_level + 1);
    m_er_adapter.reserve(finest_level + 1);
    m_ez_adapter.reserve(finest_level + 1);
    m_density_ratio_fields.reserve(finest_level + 1);

    for (int lev = 0; lev <= finest_level; ++lev) {
        if (!fields.has(FieldType::phi_fp, lev) || !fields.has(FieldType::rho_fp, lev)
            || !fields.has(FieldType::Efield_fp, Direction{0}, lev)
            || !fields.has(FieldType::Efield_fp, Direction{2}, lev)) {
            amrex::Abort("RREA coupling requires phi_fp, rho_fp, Er, and Ez fields");
        }

        auto* phi = fields.get(FieldType::phi_fp, lev);
        auto* rho = fields.get(FieldType::rho_fp, lev);
        auto* er = fields.get(FieldType::Efield_fp, Direction{0}, lev);
        auto* ez = fields.get(FieldType::Efield_fp, Direction{2}, lev);

        m_native_phi.push_back(phi);
        m_native_rho.push_back(rho);
        m_native_er.push_back(er);
        m_native_ez.push_back(ez);

        // staggering_aware_handoff (EM/fluid review 2026-07): the solver-side
        // grids must be genuinely CELL-CENTERED.  The adapters used to reuse
        // rho's nodal-tagged BoxArray, whose boxes OVERLAP at shared node
        // rows: NGP event deposits on a shared row landed in only one of two
        // diverging fluid copies (partially invisible to the solve), volume
        // integrals double-counted those rows, and MLABecLaplacian -- a
        // cell-centered-only operator per the AMReX docs -- was fed
        // nodal-tagged grids.  convert(ba, cell) recovers the underlying
        // non-overlapping cell boxes (same count/order/DistributionMap, so
        // fab-index alignment with the native fields is preserved).
        bool const compatible = !m_force_field_adapters
            && same_layout(*phi, *rho)
            && same_layout(*phi, *er)
            && same_layout(*phi, *ez)
            && phi->boxArray().ixType().cellCentered();
        amrex::MultiFab* bound_phi = phi;
        amrex::MultiFab const* bound_rho = rho;
        amrex::MultiFab* bound_er = er;
        amrex::MultiFab* bound_ez = ez;
        if (!compatible) {
            m_using_field_adapters = true;
            amrex::BoxArray const cell_ba = amrex::convert(
                rho->boxArray(), amrex::IntVect::TheCellVector());
            m_phi_adapter.push_back(std::make_unique<amrex::MultiFab>(
                cell_ba, rho->DistributionMap(), 1, 1));
            m_rho_adapter.push_back(std::make_unique<amrex::MultiFab>(
                cell_ba, rho->DistributionMap(), 1, 0));
            m_er_adapter.push_back(std::make_unique<amrex::MultiFab>(
                cell_ba, rho->DistributionMap(), 1, 0));
            m_ez_adapter.push_back(std::make_unique<amrex::MultiFab>(
                cell_ba, rho->DistributionMap(), 1, 0));
            m_phi_adapter.back()->setVal(0.0);
            m_rho_adapter.back()->setVal(0.0);
            m_er_adapter.back()->setVal(0.0);
            m_ez_adapter.back()->setVal(0.0);
            bound_phi = m_phi_adapter.back().get();
            bound_rho = m_rho_adapter.back().get();
            bound_er = m_er_adapter.back().get();
            bound_ez = m_ez_adapter.back().get();
        } else {
            m_phi_adapter.push_back(nullptr);
            m_rho_adapter.push_back(nullptr);
            m_er_adapter.push_back(nullptr);
            m_ez_adapter.push_back(nullptr);
        }

        m_rho_pic_old.push_back(std::make_unique<amrex::MultiFab>(
            bound_rho->boxArray(), bound_rho->DistributionMap(), 1, 0));
        m_div_j_pic.push_back(std::make_unique<amrex::MultiFab>(
            bound_rho->boxArray(), bound_rho->DistributionMap(), 1, 0));
        m_rho_pic_old.back()->setVal(0.0);
        m_div_j_pic.back()->setVal(0.0);
        m_rho_pic_old_initialized.push_back(0);

        m_density_ratio_fields.push_back(std::make_unique<amrex::MultiFab>(
            bound_rho->boxArray(), bound_rho->DistributionMap(), 1, 0));
        auto& density_mf = *m_density_ratio_fields.back();
        auto const& geom = warpx.Geom(lev);
        auto const dx = geom.CellSizeArray();
        auto const plo = geom.ProbLoArray();
        for (amrex::MFIter mfi(density_mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto const bx = mfi.tilebox();
            auto const arr = density_mf.array(mfi);
            amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
                amrex::Real const z_m =
                    plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
                amrex::ignore_unused(j);
                amrex::Real const z_m = amrex::Real(0.0);
#endif
                amrex::ignore_unused(i, k);
                arr(i, j, k) = TransportDensityRatioAtZ(z_m);
            });
        }

        // div_j_pic_c_per_m3_s is intentionally nullptr: the Poisson RHS already
        // receives new-time total charge (rho_pic_now + rho_fluid_now), so
        // subtracting dt*div(J_pic) would double-count the PIC charge change.
        // BuildPicCurrentDivergenceFallback still updates m_div_j_pic for
        // diagnostics only.
        m_level_bindings.push_back(RreaAmrexLevelBinding{
            warpx.Geom(lev),
            bound_rho->boxArray(),
            bound_rho->DistributionMap(),
            bound_phi,
            bound_rho,
            nullptr,
            bound_er,
            bound_ez,
            m_density_ratio_fields.back().get()});

        AuditLevelLayouts(lev);
    }
    if (m_using_field_adapters) {
        amrex::Print() << "RREA using cell-centered adapter MultiFabs for WarpX RZ field layouts\n";
    }
}

void RreaWarpXCoupling::RefreshDensityRatioFields()
{
    for (int lev = 0; lev < static_cast<int>(m_density_ratio_fields.size()); ++lev) {
        if (!m_density_ratio_fields[lev] || lev >= static_cast<int>(m_level_bindings.size())) {
            continue;
        }
        auto& density_mf = *m_density_ratio_fields[lev];
        auto const& geom = m_level_bindings[lev].geom;
        auto const dx = geom.CellSizeArray();
        auto const plo = geom.ProbLoArray();
        for (amrex::MFIter mfi(density_mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto const bx = mfi.tilebox();
            auto const arr = density_mf.array(mfi);
            amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
                amrex::Real const z_m =
                    plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
                amrex::ignore_unused(j);
                amrex::Real const z_m = amrex::Real(0.0);
#endif
                amrex::ignore_unused(i, k);
                arr(i, j, k) = TransportDensityRatioAtZ(z_m);
            });
        }
    }
}

void RreaWarpXCoupling::AuditLevelLayouts(int lev) const
{
    auto const& binding = m_level_bindings.at(lev);
    AMREX_ALWAYS_ASSERT(binding.phi != nullptr);
    AMREX_ALWAYS_ASSERT(binding.rho_c_per_m3 != nullptr);
    AMREX_ALWAYS_ASSERT(binding.efield_x != nullptr);
    AMREX_ALWAYS_ASSERT(binding.efield_z != nullptr);
    AMREX_ALWAYS_ASSERT(binding.phi->nComp() == 1);
    AMREX_ALWAYS_ASSERT(binding.rho_c_per_m3->nComp() == 1);
    AMREX_ALWAYS_ASSERT(binding.efield_x->nComp() == 1);
    AMREX_ALWAYS_ASSERT(binding.efield_z->nComp() == 1);
}

void RreaWarpXCoupling::CopyWarpXFieldsToAdapters()
{
    if (!m_using_field_adapters) {
        return;
    }
    for (int lev = 0; lev < static_cast<int>(m_level_bindings.size()); ++lev) {
        if (m_rho_adapter[lev]) {
            // staggering_aware_handoff: node -> cell-center bilinear average
            // (WarpX RZ rho is fully nodal); removes the half-cell charge
            // misregistration relative to the fluid/solver grid.
            interp_native_to_cell(
                *m_native_rho[lev],
                *m_rho_adapter[lev],
                m_level_bindings[lev].geom);
        }
    }
}

void RreaWarpXCoupling::CopyAdaptersToWarpXFields()
{
    if (!m_using_field_adapters) {
        return;
    }
    for (int lev = 0; lev < static_cast<int>(m_level_bindings.size()); ++lev) {
        // staggering_aware_handoff: cell-center -> native staggering
        // (averaging along every native NODE dim, one-sided at physical
        // edges), so the field WarpX gathers sits at the location its
        // deposition/gather kernels assume.
        if (m_phi_adapter[lev]) {
            interp_cell_to_native(
                *m_phi_adapter[lev],
                *m_native_phi[lev],
                m_level_bindings[lev].geom);
        }
        if (m_er_adapter[lev]) {
            interp_cell_to_native(
                *m_er_adapter[lev],
                *m_native_er[lev],
                m_level_bindings[lev].geom);
        }
        if (m_ez_adapter[lev]) {
            interp_cell_to_native(
                *m_ez_adapter[lev],
                *m_native_ez[lev],
                m_level_bindings[lev].geom);
        }
    }
}

void RreaWarpXCoupling::InjectScheduledSeeds(
    WarpX& warpx,
    int step,
    amrex::Real time_s,
    amrex::Real dt_s)
{
    ReadParameters();
    if (!m_enabled) {
        return;
    }
    InitFromWarpX(warpx);
    ++m_injection_hook_count;

    if (dt_s <= amrex::Real(0.0) || m_seed_schedule.Empty()) {
        amrex::ignore_unused(step);
        return;
    }

    amrex::Vector<amrex::ParticleReal> x;
    amrex::Vector<amrex::ParticleReal> y;
    amrex::Vector<amrex::ParticleReal> z;
    amrex::Vector<amrex::ParticleReal> ux;
    amrex::Vector<amrex::ParticleReal> uy;
    amrex::Vector<amrex::ParticleReal> uz;
    amrex::Vector<amrex::ParticleReal> weights;

    amrex::Real const event_window_end = time_s + dt_s;
    while (m_next_seed_event < m_seed_schedule.Size()) {
        auto const& event = m_seed_schedule.Event(m_next_seed_event);
        if (event.time_s < time_s) {
            ++m_next_seed_event;
            continue;
        }
        if (event.time_s >= event_window_end) {
            break;
        }
        x.push_back(static_cast<amrex::ParticleReal>(event.x_m));
        y.push_back(static_cast<amrex::ParticleReal>(event.y_m));
        z.push_back(static_cast<amrex::ParticleReal>(event.z_m));
        amrex::Real event_ux = event.ux;
        amrex::Real event_uy = event.uy;
        amrex::Real event_uz = event.uz;
        amrex::Real const event_u_norm =
            std::sqrt(event_ux * event_ux + event_uy * event_uy + event_uz * event_uz);
        if (event.kinetic_energy_eV > amrex::Real(0.0)
            && event_u_norm > amrex::Real(0.0)
            && event_u_norm < amrex::Real(1.0e6)) {
            amrex::Real const u_mag =
                electron_proper_velocity_from_kinetic_ev(event.kinetic_energy_eV);
            event_ux = u_mag * event_ux / event_u_norm;
            event_uy = u_mag * event_uy / event_u_norm;
            event_uz = u_mag * event_uz / event_u_norm;
        }
        ux.push_back(static_cast<amrex::ParticleReal>(event_ux));
        uy.push_back(static_cast<amrex::ParticleReal>(event_uy));
        uz.push_back(static_cast<amrex::ParticleReal>(event_uz));
        weights.push_back(static_cast<amrex::ParticleReal>(event.weight_real_electrons));
        m_injected_physical_weight += event.weight_real_electrons;
        ++m_next_seed_event;
    }

    long const n = static_cast<long>(x.size());
    if (n == 0) {
        return;
    }

    auto& electrons = warpx.GetPartContainer().GetParticleContainerFromName(m_seed_species_name);
    amrex::Vector<amrex::Vector<amrex::ParticleReal>> attr_real;
    attr_real.push_back(weights);
    amrex::Vector<amrex::Vector<int>> attr_int;
    electrons.AddNParticles(
        0,
        n,
        x,
        y,
        z,
        ux,
        uy,
        uz,
        1,
        attr_real,
        0,
        attr_int,
        // uniqueparticles=0 partitions the global seed list across MPI ranks.
        0);

    m_injected_macro_count += static_cast<std::uint64_t>(n);
    auto const native_count = electrons.TotalNumberOfParticles();
    m_native_seed_particle_count = static_cast<std::uint64_t>(native_count);
    amrex::Print() << "RREA injected native seeds: step=" << step
                   << ", time_s=" << time_s
                   << ", macro_added=" << n
                   << ", injected_macro_count=" << m_injected_macro_count
                   << ", injected_physical_weight=" << m_injected_physical_weight
                   << ", native_" << m_seed_species_name << "_count=" << native_count
                   << "\n";
}

void RreaWarpXCoupling::ResetEventSources(int lev)
{
    if (m_events) {
        m_events->Reset(lev);
    }
}

void RreaWarpXCoupling::AccumulateIonizationEvent(
    int lev,
    amrex::Real r_m,
    amrex::Real z_m,
    amrex::Real event_weight,
    amrex::Real secondary_energy_eV,
    amrex::Real energy_loss_eV)
{
    if (!m_events || event_weight <= amrex::Real(0.0)) {
        return;
    }

    m_events->AddPositiveIonSource(lev, r_m, z_m, event_weight);
    m_step_positive_ion_source_weight += event_weight;
    if (secondary_energy_eV < m_low_energy_cutoff_eV) {
        m_events->AddLowElectronSource(lev, r_m, z_m, event_weight);
        m_step_low_electron_source_weight += event_weight;
    } else {
        // Kinetic secondary creation is the next physics milestone; keeping the
        // event out of ne_low here prevents the old double-counting failure mode.
    }
    m_events->AddIonizationDiagnostic(lev, r_m, z_m, event_weight, energy_loss_eV);
    m_step_ionization_event_weight += event_weight;
}

void RreaWarpXCoupling::AccumulatePositiveIonSourceOnly(
    int lev,
    amrex::Real r_m,
    amrex::Real z_m,
    amrex::Real ion_weight,
    amrex::Real energy_loss_eV)
{
    if (!m_events || ion_weight <= amrex::Real(0.0)) {
        return;
    }
    m_events->AddPositiveIonSource(lev, r_m, z_m, ion_weight);
    m_step_positive_ion_source_weight += ion_weight;
    m_events->AddIonizationDiagnostic(lev, r_m, z_m, ion_weight, energy_loss_eV);
    m_step_ionization_event_weight += ion_weight;
}

void RreaWarpXCoupling::AccumulateLowEnergyElectron(
    int lev,
    amrex::Real r_m,
    amrex::Real z_m,
    amrex::Real electron_weight,
    amrex::Real energy_loss_eV)
{
    if (!m_events || electron_weight <= amrex::Real(0.0)) {
        return;
    }
    m_events->AddLowElectronSource(lev, r_m, z_m, electron_weight);
    m_step_low_electron_source_weight += electron_weight;
    m_events->AddIonizationDiagnostic(
        lev,
        r_m,
        z_m,
        electron_weight,
        amrex::max(energy_loss_eV, amrex::Real(0.0)));
    m_step_ionization_event_weight += electron_weight;
}

void RreaWarpXCoupling::CreateKineticElectron(
    WarpX& warpx,
    amrex::Real x_m,
    amrex::Real y_m,
    amrex::Real z_m,
    amrex::Real ux,
    amrex::Real uy,
    amrex::Real uz,
    amrex::Real weight,
    amrex::Real kinetic_energy_eV)
{
    if (weight <= amrex::Real(0.0)) {
        return;
    }

    amrex::Real px_value = ux;
    amrex::Real py_value = uy;
    amrex::Real pz_value = uz;
    amrex::Real const direction_norm =
        std::sqrt(ux * ux + uy * uy + uz * uz);
    if (kinetic_energy_eV > amrex::Real(0.0)) {
        amrex::Real const u_mag =
            electron_proper_velocity_from_kinetic_ev(kinetic_energy_eV);
        if (direction_norm > amrex::Real(0.0)) {
            px_value = u_mag * ux / direction_norm;
            py_value = u_mag * uy / direction_norm;
            pz_value = u_mag * uz / direction_norm;
        } else {
            px_value = amrex::Real(0.0);
            py_value = amrex::Real(0.0);
            pz_value = u_mag;
        }
    }

    amrex::Vector<amrex::ParticleReal> x{static_cast<amrex::ParticleReal>(x_m)};
    amrex::Vector<amrex::ParticleReal> y{static_cast<amrex::ParticleReal>(y_m)};
    amrex::Vector<amrex::ParticleReal> z{static_cast<amrex::ParticleReal>(z_m)};
    amrex::Vector<amrex::ParticleReal> px{static_cast<amrex::ParticleReal>(px_value)};
    amrex::Vector<amrex::ParticleReal> py{static_cast<amrex::ParticleReal>(py_value)};
    amrex::Vector<amrex::ParticleReal> pz{static_cast<amrex::ParticleReal>(pz_value)};
    amrex::Vector<amrex::ParticleReal> weights{
        static_cast<amrex::ParticleReal>(weight)};
    amrex::Vector<amrex::Vector<amrex::ParticleReal>> attr_real;
    attr_real.push_back(weights);
    amrex::Vector<amrex::Vector<int>> attr_int;

    auto& electrons = warpx.GetPartContainer().GetParticleContainerFromName(m_seed_species_name);
    electrons.AddNParticles(
        0,
        1,
        x,
        y,
        z,
        px,
        py,
        pz,
        1,
        attr_real,
        0,
        attr_int,
        0);
    ++m_kinetic_secondary_electron_count;
    m_kinetic_secondary_weight += weight;
    m_native_seed_particle_count =
        static_cast<std::uint64_t>(electrons.TotalNumberOfParticles());
}

void RreaWarpXCoupling::CreateLocalKineticElectrons(
    WarpX& warpx,
    std::vector<amrex::Real> const& x_m,
    std::vector<amrex::Real> const& y_m,
    std::vector<amrex::Real> const& z_m,
    std::vector<amrex::Real> const& ux,
    std::vector<amrex::Real> const& uy,
    std::vector<amrex::Real> const& uz,
    std::vector<amrex::Real> const& weight,
    std::vector<amrex::Real> const& kinetic_energy_eV,
    int step)
{
    std::size_t const count = x_m.size();
    if (y_m.size() != count || z_m.size() != count || ux.size() != count
        || uy.size() != count || uz.size() != count || weight.size() != count
        || kinetic_energy_eV.size() != count) {
        amrex::Abort("RREA local kinetic electron batch has inconsistent vector sizes");
    }

    amrex::Vector<amrex::ParticleReal> x;
    amrex::Vector<amrex::ParticleReal> y;
    amrex::Vector<amrex::ParticleReal> z;
    amrex::Vector<amrex::ParticleReal> px;
    amrex::Vector<amrex::ParticleReal> py;
    amrex::Vector<amrex::ParticleReal> pz;
    amrex::Vector<amrex::ParticleReal> weights;
    x.reserve(count);
    y.reserve(count);
    z.reserve(count);
    px.reserve(count);
    py.reserve(count);
    pz.reserve(count);
    weights.reserve(count);

    std::vector<std::uint64_t> spawn_hash;
    spawn_hash.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        if (weight[i] <= amrex::Real(0.0)) {
            continue;
        }

        amrex::Real px_value = ux[i];
        amrex::Real py_value = uy[i];
        amrex::Real pz_value = uz[i];
        amrex::Real const direction_norm =
            std::sqrt(px_value * px_value + py_value * py_value + pz_value * pz_value);
        if (kinetic_energy_eV[i] > amrex::Real(0.0)) {
            amrex::Real const u_mag =
                electron_proper_velocity_from_kinetic_ev(kinetic_energy_eV[i]);
            if (direction_norm > amrex::Real(0.0)) {
                px_value = u_mag * px_value / direction_norm;
                py_value = u_mag * py_value / direction_norm;
                pz_value = u_mag * pz_value / direction_norm;
            } else {
                px_value = amrex::Real(0.0);
                py_value = amrex::Real(0.0);
                pz_value = u_mag;
            }
        }

        x.push_back(static_cast<amrex::ParticleReal>(x_m[i]));
        y.push_back(static_cast<amrex::ParticleReal>(y_m[i]));
        z.push_back(static_cast<amrex::ParticleReal>(z_m[i]));
        px.push_back(static_cast<amrex::ParticleReal>(px_value));
        py.push_back(static_cast<amrex::ParticleReal>(py_value));
        pz.push_back(static_cast<amrex::ParticleReal>(pz_value));
        weights.push_back(static_cast<amrex::ParticleReal>(weight[i]));
        std::uint64_t h = roulette_splitmix64(roulette_bits64(z_m[i]));
        h = roulette_splitmix64(h ^ roulette_bits64(pz_value));
        h = roulette_splitmix64(h ^ roulette_bits64(weight[i]));
        spawn_hash.push_back(h);
    }

    amrex::Long global_spawn_count = static_cast<amrex::Long>(x.size());
    amrex::ParallelDescriptor::ReduceLongSum(global_spawn_count);
    if (global_spawn_count == 0) {
        return;
    }

    auto& electrons = warpx.GetPartContainer().GetParticleContainerFromName(m_seed_species_name);

    // electron_positron_macro_cap: rrea.max_electron_macros now actually caps
    // the batched kinetic-secondary population via the same weight-conserving
    // roulette as photons.  <= 0 means no cap (branch never taken; collective
    // TotalNumberOfParticles is called on all ranks in the same globally
    // identical branch).  Seeds and the singular CreateKineticElectron path
    // remain uncapped.
    amrex::Real p_survive = amrex::Real(1.0);
    if (m_max_electron_macros > 0) {
        amrex::Long const current_global = electrons.TotalNumberOfParticles(true, false);
        p_survive = macro_cap_survival_probability(
            current_global, global_spawn_count, m_max_electron_macros);
    }
    if (p_survive < amrex::Real(1.0)) {
        auto const ledger = apply_macro_roulette(
            p_survive,
            RngSeed(),
            step,
            RreaRngChannel::ElectronThinningRoulette,
            spawn_hash,
            x, y, z, px, py, pz, weights);
        m_electron_roulette_killed_count += ledger.killed_count;
        m_electron_roulette_killed_weight += ledger.killed_weight;
        m_electron_roulette_boost_weight += ledger.boost_weight;
    }

    // Total over the final (post-roulette, boosted) survivor weights.  With no
    // cap this is the same sum in the same order as before -> bit-identical.
    amrex::Real total_weight = amrex::Real(0.0);
    for (std::size_t j = 0; j < weights.size(); ++j) {
        total_weight += static_cast<amrex::Real>(weights[j]);
    }

    amrex::Vector<amrex::Vector<amrex::ParticleReal>> attr_real;
    attr_real.push_back(weights);
    amrex::Vector<amrex::Vector<int>> attr_int;
    electrons.AddNParticles(
        0,
        static_cast<long>(x.size()),
        x,
        y,
        z,
        px,
        py,
        pz,
        1,
        attr_real,
        0,
        attr_int,
        // Production secondaries are rank-local Monte Carlo events. All ranks
        // still call this collectively so AddNParticles/Redistribute cannot
        // diverge when only one rank samples a hard secondary.
        1);

    m_kinetic_secondary_electron_count += static_cast<std::uint64_t>(x.size());
    m_kinetic_secondary_weight += total_weight;
    m_native_seed_particle_count =
        static_cast<std::uint64_t>(electrons.TotalNumberOfParticles());
}

void RreaWarpXCoupling::CreateLocalKineticPositrons(
    WarpX& warpx,
    std::vector<amrex::Real> const& x_m,
    std::vector<amrex::Real> const& y_m,
    std::vector<amrex::Real> const& z_m,
    std::vector<amrex::Real> const& ux,
    std::vector<amrex::Real> const& uy,
    std::vector<amrex::Real> const& uz,
    std::vector<amrex::Real> const& weight,
    std::vector<amrex::Real> const& kinetic_energy_eV,
    int step)
{
    std::size_t const count = x_m.size();
    if (y_m.size() != count || z_m.size() != count || ux.size() != count
        || uy.size() != count || uz.size() != count || weight.size() != count
        || kinetic_energy_eV.size() != count) {
        amrex::Abort("RREA local kinetic positron batch has inconsistent vector sizes");
    }

    amrex::Vector<amrex::ParticleReal> x;
    amrex::Vector<amrex::ParticleReal> y;
    amrex::Vector<amrex::ParticleReal> z;
    amrex::Vector<amrex::ParticleReal> px;
    amrex::Vector<amrex::ParticleReal> py;
    amrex::Vector<amrex::ParticleReal> pz;
    amrex::Vector<amrex::ParticleReal> weights;
    x.reserve(count);
    y.reserve(count);
    z.reserve(count);
    px.reserve(count);
    py.reserve(count);
    pz.reserve(count);
    weights.reserve(count);

    std::vector<std::uint64_t> spawn_hash;
    spawn_hash.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        if (weight[i] <= amrex::Real(0.0)) {
            continue;
        }
        amrex::Real px_value = ux[i];
        amrex::Real py_value = uy[i];
        amrex::Real pz_value = uz[i];
        amrex::Real const direction_norm =
            std::sqrt(px_value * px_value + py_value * py_value + pz_value * pz_value);
        if (kinetic_energy_eV[i] > amrex::Real(0.0)) {
            amrex::Real const u_mag =
                electron_proper_velocity_from_kinetic_ev(kinetic_energy_eV[i]);
            if (direction_norm > amrex::Real(0.0)) {
                px_value = u_mag * px_value / direction_norm;
                py_value = u_mag * py_value / direction_norm;
                pz_value = u_mag * pz_value / direction_norm;
            } else {
                px_value = amrex::Real(0.0);
                py_value = amrex::Real(0.0);
                pz_value = u_mag;
            }
        }
        x.push_back(static_cast<amrex::ParticleReal>(x_m[i]));
        y.push_back(static_cast<amrex::ParticleReal>(y_m[i]));
        z.push_back(static_cast<amrex::ParticleReal>(z_m[i]));
        px.push_back(static_cast<amrex::ParticleReal>(px_value));
        py.push_back(static_cast<amrex::ParticleReal>(py_value));
        pz.push_back(static_cast<amrex::ParticleReal>(pz_value));
        weights.push_back(static_cast<amrex::ParticleReal>(weight[i]));
        std::uint64_t h = roulette_splitmix64(roulette_bits64(z_m[i]));
        h = roulette_splitmix64(h ^ roulette_bits64(pz_value));
        h = roulette_splitmix64(h ^ roulette_bits64(weight[i]));
        spawn_hash.push_back(h);
    }

    amrex::Long global_spawn_count = static_cast<amrex::Long>(x.size());
    amrex::ParallelDescriptor::ReduceLongSum(global_spawn_count);
    if (global_spawn_count == 0) {
        return;
    }

    auto& positrons = warpx.GetPartContainer().GetParticleContainerFromName(m_positron_species_name);

    // electron_positron_macro_cap: rrea.max_positron_macros roulette, same
    // collectivity contract as the electron/photon caps.
    amrex::Real p_survive = amrex::Real(1.0);
    if (m_max_positron_macros > 0) {
        amrex::Long const current_global = positrons.TotalNumberOfParticles(true, false);
        p_survive = macro_cap_survival_probability(
            current_global, global_spawn_count, m_max_positron_macros);
    }
    if (p_survive < amrex::Real(1.0)) {
        auto const ledger = apply_macro_roulette(
            p_survive,
            RngSeed(),
            step,
            RreaRngChannel::PositronThinningRoulette,
            spawn_hash,
            x, y, z, px, py, pz, weights);
        m_positron_roulette_killed_count += ledger.killed_count;
        m_positron_roulette_killed_weight += ledger.killed_weight;
        m_positron_roulette_boost_weight += ledger.boost_weight;
    }

    amrex::Real total_weight = amrex::Real(0.0);
    for (std::size_t j = 0; j < weights.size(); ++j) {
        total_weight += static_cast<amrex::Real>(weights[j]);
    }

    amrex::Vector<amrex::Vector<amrex::ParticleReal>> attr_real;
    attr_real.push_back(weights);
    amrex::Vector<amrex::Vector<int>> attr_int;
    positrons.AddNParticles(
        0,
        static_cast<long>(x.size()),
        x,
        y,
        z,
        px,
        py,
        pz,
        1,
        attr_real,
        0,
        attr_int,
        1);
    m_positron_created_count += static_cast<std::uint64_t>(x.size());
    m_positron_created_weight += total_weight;
}

void RreaWarpXCoupling::CreatePhoton(
    WarpX& warpx,
    amrex::Real x_m,
    amrex::Real y_m,
    amrex::Real z_m,
    amrex::Real ux,
    amrex::Real uy,
    amrex::Real uz,
    amrex::Real weight,
    amrex::Real photon_energy_eV)
{
    if (weight <= amrex::Real(0.0) || photon_energy_eV <= amrex::Real(0.0)) {
        return;
    }

    amrex::Vector<amrex::ParticleReal> x{static_cast<amrex::ParticleReal>(x_m)};
    amrex::Vector<amrex::ParticleReal> y{static_cast<amrex::ParticleReal>(y_m)};
    amrex::Vector<amrex::ParticleReal> z{static_cast<amrex::ParticleReal>(z_m)};
    amrex::Real const direction_norm = std::sqrt(ux * ux + uy * uy + uz * uz);
    amrex::Real const scale = direction_norm > amrex::Real(0.0)
        ? photon_energy_eV / direction_norm
        : photon_energy_eV;
    amrex::Vector<amrex::ParticleReal> px{static_cast<amrex::ParticleReal>(ux * scale)};
    amrex::Vector<amrex::ParticleReal> py{static_cast<amrex::ParticleReal>(uy * scale)};
    amrex::Vector<amrex::ParticleReal> pz{static_cast<amrex::ParticleReal>(
        direction_norm > amrex::Real(0.0) ? uz * scale : photon_energy_eV)};
    amrex::Vector<amrex::ParticleReal> weights{
        static_cast<amrex::ParticleReal>(weight)};
    amrex::Vector<amrex::Vector<amrex::ParticleReal>> attr_real;
    attr_real.push_back(weights);
    amrex::Vector<amrex::Vector<int>> attr_int;

    auto& photons = warpx.GetPartContainer().GetParticleContainerFromName(m_photon_species_name);
    photons.AddNParticles(
        0,
        1,
        x,
        y,
        z,
        px,
        py,
        pz,
        1,
        attr_real,
        0,
        attr_int,
        0);
    ++m_photon_created_count;
    m_photon_created_weight += weight;
    m_transport_photon_energy_eV += weight * photon_energy_eV;
}

void RreaWarpXCoupling::CreateLocalPhotons(
    WarpX& warpx,
    std::vector<amrex::Real> const& x_m,
    std::vector<amrex::Real> const& y_m,
    std::vector<amrex::Real> const& z_m,
    std::vector<amrex::Real> const& ux,
    std::vector<amrex::Real> const& uy,
    std::vector<amrex::Real> const& uz,
    std::vector<amrex::Real> const& weight,
    std::vector<amrex::Real> const& photon_energy_eV,
    int step)
{
    std::size_t const count = x_m.size();
    if (y_m.size() != count || z_m.size() != count || ux.size() != count
        || uy.size() != count || uz.size() != count || weight.size() != count
        || photon_energy_eV.size() != count) {
        amrex::Abort("RREA local photon batch has inconsistent vector sizes");
    }

    amrex::Vector<amrex::ParticleReal> x;
    amrex::Vector<amrex::ParticleReal> y;
    amrex::Vector<amrex::ParticleReal> z;
    amrex::Vector<amrex::ParticleReal> px;
    amrex::Vector<amrex::ParticleReal> py;
    amrex::Vector<amrex::ParticleReal> pz;
    amrex::Vector<amrex::ParticleReal> weights;
    x.reserve(count);
    y.reserve(count);
    z.reserve(count);
    px.reserve(count);
    py.reserve(count);
    pz.reserve(count);
    weights.reserve(count);

    // photon_transport_fix_2026_07/photon_macro_roulette: keep a per-surviving-
    // macro energy (for the energy ledger) and a payload-derived hash that keys the
    // roulette draw.  Hashing (z, energy, weight) decorrelates draws for macros
    // with identical payloads (e.g. paired 511 keV annihilation photons).  Note
    // the RNG key ALSO folds in the vector index j below, so the survival
    // decision is deterministic per run but NOT invariant under per-rank spawn
    // reordering (photon review 2026-07 -- comment corrected, behavior unchanged).
    std::vector<amrex::Real> energies;
    std::vector<std::uint64_t> spawn_hash;
    energies.reserve(count);
    spawn_hash.reserve(count);
    auto const bits64 = [](amrex::Real v) {
        double const d = static_cast<double>(v);
        std::uint64_t u = 0;
        std::memcpy(&u, &d, sizeof(u));
        return u;
    };
    auto const splitmix64 = [](std::uint64_t v) {
        v += 0x9e3779b97f4a7c15ULL;
        v = (v ^ (v >> 30)) * 0xbf58476d1ce4e5b9ULL;
        v = (v ^ (v >> 27)) * 0x94d049bb133111ebULL;
        return v ^ (v >> 31);
    };

    for (std::size_t i = 0; i < count; ++i) {
        if (weight[i] <= amrex::Real(0.0) || photon_energy_eV[i] <= amrex::Real(0.0)) {
            continue;
        }
        amrex::Real const direction_norm =
            std::sqrt(ux[i] * ux[i] + uy[i] * uy[i] + uz[i] * uz[i]);
        amrex::Real const scale = direction_norm > amrex::Real(0.0)
            ? photon_energy_eV[i] / direction_norm
            : photon_energy_eV[i];
        x.push_back(static_cast<amrex::ParticleReal>(x_m[i]));
        y.push_back(static_cast<amrex::ParticleReal>(y_m[i]));
        z.push_back(static_cast<amrex::ParticleReal>(z_m[i]));
        px.push_back(static_cast<amrex::ParticleReal>(ux[i] * scale));
        py.push_back(static_cast<amrex::ParticleReal>(uy[i] * scale));
        pz.push_back(static_cast<amrex::ParticleReal>(
            direction_norm > amrex::Real(0.0) ? uz[i] * scale : photon_energy_eV[i]));
        weights.push_back(static_cast<amrex::ParticleReal>(weight[i]));
        energies.push_back(photon_energy_eV[i]);
        std::uint64_t h = splitmix64(bits64(z_m[i]));
        h = splitmix64(h ^ bits64(photon_energy_eV[i]));
        h = splitmix64(h ^ bits64(weight[i]));
        spawn_hash.push_back(h);
    }

    amrex::Long global_spawn_count = static_cast<amrex::Long>(x.size());
    amrex::ParallelDescriptor::ReduceLongSum(global_spawn_count);
    if (global_spawn_count == 0) {
        return;
    }

    auto& photons = warpx.GetPartContainer().GetParticleContainerFromName(m_photon_species_name);

    // photon_transport_fix_2026_07/photon_macro_roulette: cap the photon macro
    // population with a weight-conserving Russian roulette.  max_photon_macros <= 0
    // means "no cap" (default -> bit-identical, and the collective below is not
    // called).  Every input to p_survive is a GLOBAL scalar (collective current
    // count + reduced candidate count + the manifest cap), so all ranks compute the
    // SAME survival probability and apply it to their own local macros; the
    // collective TotalNumberOfParticles is called on all ranks within the same
    // (globally identical) branch to avoid deadlock.  A p_floor keeps feedback from
    // ever being fully suppressed, so the population may overshoot the cap by up to
    // one batch -- documented tradeoff.
    amrex::Real p_survive = amrex::Real(1.0);
    if (m_max_photon_macros > 0) {
        amrex::Long const current_global = photons.TotalNumberOfParticles(true, false);
        amrex::Long const cap = static_cast<amrex::Long>(m_max_photon_macros);
        if (current_global + global_spawn_count > cap) {
            constexpr amrex::Real p_floor = amrex::Real(0.01);
            amrex::Real const room = static_cast<amrex::Real>(cap - current_global);
            amrex::Real const candidates = static_cast<amrex::Real>(global_spawn_count);
            p_survive = amrex::min(
                amrex::Real(1.0),
                amrex::max(room / amrex::max(candidates, amrex::Real(1.0)), p_floor));
        }
    }

    if (p_survive < amrex::Real(1.0)) {
        amrex::Real const inv_p = amrex::Real(1.0) / p_survive;
        std::size_t keep = 0;
        for (std::size_t j = 0; j < spawn_hash.size(); ++j) {
            amrex::Real const u = RreaRng::Uniform01(RreaRngKey{
                RngSeed(),
                spawn_hash[j],
                static_cast<std::uint64_t>(std::max(step, 0)),
                static_cast<std::uint64_t>(j),
                static_cast<std::uint64_t>(RreaRngChannel::ThinningRoulette)});
            amrex::Real const w_orig = static_cast<amrex::Real>(weights[j]);
            if (u < p_survive) {
                // survivor: compact into slot `keep` (keep <= j) with boosted weight
                x[keep] = x[j];
                y[keep] = y[j];
                z[keep] = z[j];
                px[keep] = px[j];
                py[keep] = py[j];
                pz[keep] = pz[j];
                weights[keep] = static_cast<amrex::ParticleReal>(w_orig * inv_p);
                energies[keep] = energies[j];
                m_photon_roulette_boost_weight += w_orig * (inv_p - amrex::Real(1.0));
                ++keep;
            } else {
                m_photon_roulette_killed_count += 1;
                m_photon_roulette_killed_weight += w_orig;
            }
        }
        x.resize(keep);
        y.resize(keep);
        z.resize(keep);
        px.resize(keep);
        py.resize(keep);
        pz.resize(keep);
        weights.resize(keep);
        energies.resize(keep);
    }

    // Totals over the final (post-roulette, boosted) survivor arrays.  With no cap
    // this is the same sum in the same order as before -> bit-identical.
    amrex::Real total_weight = amrex::Real(0.0);
    amrex::Real total_energy = amrex::Real(0.0);
    for (std::size_t j = 0; j < weights.size(); ++j) {
        total_weight += static_cast<amrex::Real>(weights[j]);
        total_energy += static_cast<amrex::Real>(weights[j]) * energies[j];
    }

    amrex::Vector<amrex::Vector<amrex::ParticleReal>> attr_real;
    attr_real.push_back(weights);
    amrex::Vector<amrex::Vector<int>> attr_int;
    photons.AddNParticles(
        0,
        static_cast<long>(x.size()),
        x,
        y,
        z,
        px,
        py,
        pz,
        1,
        attr_real,
        0,
        attr_int,
        1);
    m_photon_created_count += static_cast<std::uint64_t>(x.size());
    m_photon_created_weight += total_weight;
    m_transport_photon_energy_eV += total_energy;
}

void RreaWarpXCoupling::RecordTransportIonization(
    amrex::Real event_weight,
    amrex::Real energy_loss_eV,
    bool low_energy_secondary,
    bool kinetic_secondary)
{
    if (event_weight <= amrex::Real(0.0)) {
        return;
    }
    m_transport_ionization_weight += event_weight;
    m_transport_energy_loss_eV += event_weight * amrex::max(energy_loss_eV, amrex::Real(0.0));
    if (low_energy_secondary) {
        m_transport_low_secondary_weight += event_weight;
    }
    if (kinetic_secondary) {
        m_transport_kinetic_secondary_weight += event_weight;
    }
}

void RreaWarpXCoupling::RecordContinuousLossPartition(
    amrex::Real event_weight,
    amrex::Real parent_drag_loss_eV,
    amrex::Real ion_pair_source_loss_eV,
    amrex::Real explicit_hard_moller_loss_eV)
{
    if (event_weight <= amrex::Real(0.0)) {
        return;
    }
    m_parent_drag_loss_eV += event_weight
        * amrex::max(parent_drag_loss_eV, amrex::Real(0.0));
    m_ion_pair_source_loss_eV += event_weight
        * amrex::max(ion_pair_source_loss_eV, amrex::Real(0.0));
    m_restricted_collision_loss_eV += event_weight
        * amrex::max(ion_pair_source_loss_eV, amrex::Real(0.0));
    m_explicit_hard_moller_energy_loss_eV += event_weight
        * amrex::max(explicit_hard_moller_loss_eV, amrex::Real(0.0));
}

void RreaWarpXCoupling::RecordHardMollerExpectation(amrex::Real expected_event_weight)
{
    if (expected_event_weight > amrex::Real(0.0)) {
        m_hard_moller_expected_event_weight += expected_event_weight;
    }
}

void RreaWarpXCoupling::RecordHardMollerEvent(
    amrex::Real event_weight,
    amrex::Real secondary_energy_eV)
{
    if (event_weight <= amrex::Real(0.0)) {
        return;
    }
    ++m_hard_moller_event_count;
    m_hard_moller_event_weight += event_weight;
    if (secondary_energy_eV >= m_low_energy_cutoff_eV) {
        m_direct_hard_moller_electron_weight += event_weight;
    }
    m_hard_moller_secondary_energy_weighted_sum_eV +=
        event_weight * amrex::max(secondary_energy_eV, amrex::Real(0.0));
    m_hard_moller_secondary_energy_weight_sum += event_weight;
    m_hard_moller_secondary_energy_max_eV =
        amrex::max(m_hard_moller_secondary_energy_max_eV, secondary_energy_eV);
}

void RreaWarpXCoupling::RecordPhotonInteraction(
    amrex::Real event_weight,
    amrex::Real photon_energy_eV)
{
    if (event_weight <= amrex::Real(0.0)) {
        return;
    }
    ++m_photon_interaction_count;
    m_photon_interaction_weight += event_weight;
    m_transport_photon_energy_eV += event_weight * amrex::max(photon_energy_eV, amrex::Real(0.0));
}

void RreaWarpXCoupling::RecordBremsPhoton(
    amrex::Real event_weight,
    amrex::Real photon_energy_eV)
{
    if (event_weight <= amrex::Real(0.0) || photon_energy_eV <= amrex::Real(0.0)) {
        return;
    }
    ++m_electron_brems_photon_count;
    ++m_total_brems_photon_count;
    m_electron_brems_photon_weight += event_weight;
    m_electron_brems_photon_energy_eV += event_weight * photon_energy_eV;
    m_total_brems_photon_weight += event_weight;
    m_total_brems_photon_energy_eV += event_weight * photon_energy_eV;
    m_transport_photon_energy_eV += event_weight * photon_energy_eV;
}

void RreaWarpXCoupling::RecordComptonInteraction(
    amrex::Real event_weight,
    amrex::Real photon_energy_eV,
    amrex::Real recoil_energy_eV)
{
    RecordPhotonInteraction(event_weight, photon_energy_eV);
    ++m_compton_interaction_count;
    m_compton_interaction_weight += event_weight;
    if (recoil_energy_eV > amrex::Real(0.0)) {
        m_photon_seeded_electron_weight += event_weight;
        if (recoil_energy_eV >= m_low_energy_cutoff_eV) {
            m_photon_seeded_kinetic_electron_weight += event_weight;
            m_compton_kinetic_electron_weight += event_weight;
        } else {
            m_photon_seeded_low_electron_weight += event_weight;
            m_compton_low_electron_weight += event_weight;
        }
    }
    m_transport_energy_loss_eV += event_weight * amrex::max(recoil_energy_eV, amrex::Real(0.0));
}

void RreaWarpXCoupling::RecordPhotoelectricInteraction(
    amrex::Real event_weight,
    amrex::Real photon_energy_eV,
    amrex::Real electron_energy_eV)
{
    RecordPhotonInteraction(event_weight, photon_energy_eV);
    ++m_photoelectric_interaction_count;
    m_photoelectric_interaction_weight += event_weight;
    if (electron_energy_eV > amrex::Real(0.0)) {
        m_photon_seeded_electron_weight += event_weight;
        if (electron_energy_eV >= m_low_energy_cutoff_eV) {
            m_photon_seeded_kinetic_electron_weight += event_weight;
            m_photoelectric_kinetic_electron_weight += event_weight;
        } else {
            m_photon_seeded_low_electron_weight += event_weight;
            m_photoelectric_low_electron_weight += event_weight;
        }
    }
    m_photon_absorbed_energy_eV += event_weight * amrex::max(photon_energy_eV, amrex::Real(0.0));
    // Photoelectric absorption transfers the full photon energy to local
    // charged/relaxation energy. The photoelectron kinetic energy excludes the
    // shell binding energy, so using electron_energy_eV here undercounts the
    // transport energy ledger for shell-resolved schema-4 events.
    m_transport_energy_loss_eV += event_weight * amrex::max(photon_energy_eV, amrex::Real(0.0));
}

void RreaWarpXCoupling::RecordPairProduction(
    amrex::Real event_weight,
    amrex::Real photon_energy_eV,
    amrex::Real electron_energy_eV,
    amrex::Real positron_energy_eV,
    amrex::Real recoil_electron_energy_eV,
    amrex::Real local_deposit_energy_eV,
    bool triplet_channel)
{
    RecordPhotonInteraction(event_weight, photon_energy_eV);
    ++m_pair_production_count;
    m_pair_production_weight += event_weight;
    if (triplet_channel) {
        ++m_pair_triplet_count;
        m_pair_triplet_weight += event_weight;
    } else {
        ++m_pair_nuclear_count;
        m_pair_nuclear_weight += event_weight;
    }
    if (electron_energy_eV > amrex::Real(0.0)) {
        m_photon_seeded_electron_weight += event_weight;
        if (electron_energy_eV >= m_low_energy_cutoff_eV) {
            m_photon_seeded_kinetic_electron_weight += event_weight;
            m_pair_kinetic_electron_weight += event_weight;
        } else {
            m_photon_seeded_low_electron_weight += event_weight;
            m_pair_low_electron_weight += event_weight;
        }
    }
    m_photon_seeded_positron_weight += event_weight;
    if (positron_energy_eV >= m_low_energy_cutoff_eV) {
        m_photon_seeded_kinetic_positron_weight += event_weight;
        m_pair_kinetic_positron_weight += event_weight;
    } else {
        m_photon_seeded_below_cutoff_positron_weight += event_weight;
        m_pair_below_cutoff_positron_weight += event_weight;
    }
    if (triplet_channel && recoil_electron_energy_eV > amrex::Real(0.0)) {
        m_photon_seeded_electron_weight += event_weight;
        if (recoil_electron_energy_eV >= m_low_energy_cutoff_eV) {
            m_photon_seeded_kinetic_electron_weight += event_weight;
            m_pair_triplet_recoil_kinetic_electron_weight += event_weight;
        } else {
            m_photon_seeded_low_electron_weight += event_weight;
            m_pair_triplet_recoil_low_electron_weight += event_weight;
        }
    }
    m_pair_recoil_electron_energy_eV += event_weight
        * amrex::max(recoil_electron_energy_eV, amrex::Real(0.0));
    m_pair_local_deposit_energy_eV += event_weight
        * amrex::max(local_deposit_energy_eV, amrex::Real(0.0));
    m_photon_absorbed_energy_eV += event_weight * amrex::max(photon_energy_eV, amrex::Real(0.0));
    m_transport_energy_loss_eV += event_weight
        * (amrex::max(electron_energy_eV, amrex::Real(0.0))
           + amrex::max(positron_energy_eV, amrex::Real(0.0))
           + amrex::max(recoil_electron_energy_eV, amrex::Real(0.0))
           + amrex::max(local_deposit_energy_eV, amrex::Real(0.0)));
}

void RreaWarpXCoupling::RecordPositronTransport(
    amrex::Real event_weight,
    amrex::Real energy_loss_eV,
    bool thermalized)
{
    if (event_weight <= amrex::Real(0.0)) {
        return;
    }
    m_positron_transport_energy_loss_eV += event_weight
        * amrex::max(energy_loss_eV, amrex::Real(0.0));
    if (thermalized) {
        ++m_positron_thermalized_count;
    }
}

void RreaWarpXCoupling::RecordPositronBhabhaEvent(
    amrex::Real event_weight,
    amrex::Real secondary_electron_energy_eV,
    bool kinetic_secondary)
{
    if (event_weight <= amrex::Real(0.0)) {
        return;
    }
    ++m_positron_bhabha_event_count;
    m_positron_bhabha_event_weight += event_weight;
    m_positron_bhabha_secondary_energy_eV += event_weight
        * amrex::max(secondary_electron_energy_eV, amrex::Real(0.0));
    if (kinetic_secondary) {
        m_positron_bhabha_kinetic_secondary_weight += event_weight;
    }
}

void RreaWarpXCoupling::RecordPositronBremsPhoton(
    amrex::Real event_weight,
    amrex::Real photon_energy_eV)
{
    if (event_weight <= amrex::Real(0.0) || photon_energy_eV <= amrex::Real(0.0)) {
        return;
    }
    ++m_positron_brems_event_count;
    ++m_total_brems_photon_count;
    m_positron_brems_event_weight += event_weight;
    m_positron_brems_photon_energy_eV += event_weight * photon_energy_eV;
    m_total_brems_photon_weight += event_weight;
    m_total_brems_photon_energy_eV += event_weight * photon_energy_eV;
    m_transport_photon_energy_eV += event_weight * photon_energy_eV;
}

void RreaWarpXCoupling::RecordPositronAnnihilation(
    amrex::Real event_weight,
    amrex::Real local_deposit_energy_eV,
    amrex::Real photon1_energy_eV,
    amrex::Real photon2_energy_eV,
    bool at_rest_or_below_cutoff)
{
    if (event_weight <= amrex::Real(0.0)) {
        return;
    }
    ++m_positron_annihilation_count;
    if (at_rest_or_below_cutoff) {
        ++m_positron_annihilation_at_rest_count;
    } else {
        ++m_positron_annihilation_in_flight_count;
    }
    m_positron_annihilation_weight += event_weight;
    m_positron_annihilation_photon_energy_eV += event_weight
        * (amrex::max(photon1_energy_eV, amrex::Real(0.0))
           + amrex::max(photon2_energy_eV, amrex::Real(0.0)));
    m_positron_annihilation_local_deposit_eV += event_weight
        * amrex::max(local_deposit_energy_eV, amrex::Real(0.0));
}

void RreaWarpXCoupling::RecordTransportGuardMetrics(
    amrex::Real hard_moller_tau,
    amrex::Real brems_tau,
    amrex::Real photon_tau,
    amrex::Real positron_tau,
    std::uint64_t subcycles,
    amrex::Real electron_energy_eV,
    amrex::Real photon_energy_eV,
    amrex::Real positron_energy_eV,
    amrex::Real table_energy_guard_fraction,
    bool optical_depth_violation,
    bool strict_abort)
{
    m_max_transport_hard_moller_tau =
        amrex::max(m_max_transport_hard_moller_tau, hard_moller_tau);
    m_max_transport_brems_tau = amrex::max(m_max_transport_brems_tau, brems_tau);
    m_max_transport_photon_tau = amrex::max(m_max_transport_photon_tau, photon_tau);
    m_max_transport_positron_tau = amrex::max(m_max_transport_positron_tau, positron_tau);
    m_max_transport_subcycles = std::max(m_max_transport_subcycles, subcycles);
    m_max_transport_electron_energy_eV =
        amrex::max(m_max_transport_electron_energy_eV, electron_energy_eV);
    m_max_transport_photon_energy_seen_eV =
        amrex::max(m_max_transport_photon_energy_seen_eV, photon_energy_eV);
    m_max_transport_positron_energy_eV =
        amrex::max(m_max_transport_positron_energy_eV, positron_energy_eV);
    m_max_transport_table_energy_guard_fraction =
        amrex::max(m_max_transport_table_energy_guard_fraction, table_energy_guard_fraction);
    if (optical_depth_violation) {
        ++m_transport_optical_depth_violation_count;
    }
    if (strict_abort) {
        ++m_strict_transport_abort_count;
    }
}

amrex::Real RreaWarpXCoupling::LowEnergyCutoffEv() const noexcept
{
    return m_low_energy_cutoff_eV;
}

amrex::Real RreaWarpXCoupling::InjectedPhysicalWeight() const noexcept
{
    return m_injected_physical_weight;
}

amrex::Real RreaWarpXCoupling::KineticSecondaryWeight() const noexcept
{
    return m_kinetic_secondary_weight;
}

amrex::Real RreaWarpXCoupling::PhotonCreatedWeight() const noexcept
{
    return m_photon_created_weight;
}

RreaInteractionTables const& RreaWarpXCoupling::InteractionTables() const noexcept
{
    return m_interaction_tables;
}

RreaFieldSample RreaWarpXCoupling::GatherFieldRZ(
    int lev,
    amrex::Real r_m,
    amrex::Real z_m) const
{
    RreaFieldSample sample;
    if (lev < 0 || lev >= static_cast<int>(m_level_bindings.size())) {
        return sample;
    }
    auto const& binding = m_level_bindings[lev];
    if (binding.efield_x == nullptr || binding.efield_z == nullptr) {
        return sample;
    }

    auto const& geom = binding.geom;
    auto const& domain = geom.Domain();
    auto const prob_lo = geom.ProbLoArray();
    auto const dx = geom.CellSizeArray();
    // staggering_aware_handoff: bilinear interpolation in the cell-centered
    // solver fields (was nearest-cell).  Informational field-work ledger and
    // startup guard only -- the WarpX pusher remains the sole owner of field
    // kinematics.  The 2x2 stencil is clamped to the owning fab's valid box
    // intersected with the domain, so no ghost/MPI access is needed; at box
    // edges this degrades gracefully toward a one-sided value.
    amrex::Real const fx = (r_m - prob_lo[0]) / dx[0] - amrex::Real(0.5);
    amrex::Real const fz = (z_m - prob_lo[1]) / dx[1] - amrex::Real(0.5);
    int const ir0 = static_cast<int>(std::floor(static_cast<double>(fx)));
    int const iz0 = static_cast<int>(std::floor(static_cast<double>(fz)));
    amrex::Real const tx = fx - static_cast<amrex::Real>(ir0);
    amrex::Real const tz = fz - static_cast<amrex::Real>(iz0);
    int ir = std::max(domain.smallEnd(0), std::min(domain.bigEnd(0), ir0));
    int iz = std::max(domain.smallEnd(1), std::min(domain.bigEnd(1), iz0));
    amrex::IntVect const iv(AMREX_D_DECL(ir, iz, 0));

    for (amrex::MFIter mfi(*binding.efield_z, false); mfi.isValid(); ++mfi) {
        auto const valid = mfi.validbox() & domain;
        if (!valid.contains(iv)) {
            continue;
        }
        auto const clamp_i = [&](int i) {
            return std::max(valid.smallEnd(0), std::min(valid.bigEnd(0), i));
        };
        auto const clamp_j = [&](int j) {
            return std::max(valid.smallEnd(1), std::min(valid.bigEnd(1), j));
        };
        int const i0 = clamp_i(ir0);
        int const i1 = clamp_i(ir0 + 1);
        int const j0 = clamp_j(iz0);
        int const j1 = clamp_j(iz0 + 1);
        auto const bilinear = [&](amrex::Array4<amrex::Real const> const& f) {
            return (amrex::Real(1.0) - tx)
                       * ((amrex::Real(1.0) - tz) * f(i0, j0, 0)
                          + tz * f(i0, j1, 0))
                   + tx * ((amrex::Real(1.0) - tz) * f(i1, j0, 0)
                           + tz * f(i1, j1, 0));
        };
        sample.ez_v_per_m = bilinear(binding.efield_z->const_array(mfi));
        if (binding.efield_x->boxArray()[mfi.index()].contains(iv)) {
            sample.er_v_per_m = bilinear(binding.efield_x->const_array(mfi));
        }
        return sample;
    }
    return sample;
}

void RreaWarpXCoupling::RefreshNativeParticleCounts(WarpX& warpx)
{
    if (!m_enabled) {
        return;
    }
    auto& electrons = warpx.GetPartContainer().GetParticleContainerFromName(m_seed_species_name);
    m_native_seed_particle_count =
        static_cast<std::uint64_t>(electrons.TotalNumberOfParticles());
}

void RreaWarpXCoupling::BuildPicCurrentDivergenceFallback(amrex::Real dt_s)
{
    if (!m_use_div_j_fallback) {
        return;
    }
    for (int lev = 0; lev < static_cast<int>(m_level_bindings.size()); ++lev) {
        auto const& rho_now = *m_level_bindings[lev].rho_c_per_m3;
        auto& rho_old = *m_rho_pic_old[lev];
        auto& div_j = *m_div_j_pic[lev];
        if (m_rho_pic_old_initialized[lev] == 0) {
            amrex::MultiFab::Copy(rho_old, rho_now, 0, 0, 1, 0);
            div_j.setVal(0.0);
            m_rho_pic_old_initialized[lev] = 1;
            amrex::Print() << "RREA initialized rho_pic_old history at level "
                           << lev
                           << "; first div_j_pic fallback is zeroed\n";
            continue;
        }
        amrex::MultiFab::Copy(div_j, rho_old, 0, 0, 1, 0);
        amrex::MultiFab::Subtract(div_j, rho_now, 0, 0, 1, 0);
        div_j.mult(amrex::Real(1.0) / dt_s, 0, 1, 0);
        amrex::MultiFab::Copy(rho_old, rho_now, 0, 0, 1, 0);
    }
}

void RreaWarpXCoupling::ApplyDebugUniformLowEnergyDensity()
{
    if (!m_advance || m_debug_uniform_ne_low_m3 <= amrex::Real(0.0)) {
        return;
    }
    // debug_uniform_ne_apply_once: impose the debug plasma blob at the first
    // hook call only, so drift/conduction charge evolution is observable in
    // relaxation validations instead of being wiped by re-imposition.
    if (m_debug_uniform_ne_apply_once && m_debug_uniform_ne_applied) {
        return;
    }
    m_debug_uniform_ne_applied = true;
    if (m_debug_uniform_ne_radius_m <= amrex::Real(0.0)) {
        amrex::Abort("rrea.debug_uniform_ne_radius_m must be positive");
    }
    for (int lev = 0; lev < static_cast<int>(m_level_bindings.size()); ++lev) {
        auto& fluid = m_advance->Fluid(lev);
        auto& ne_mf = fluid.LowElectronDensity();
        auto& np_mf = fluid.PositiveIonDensity();
        auto& nn_mf = fluid.NegativeIonDensity();
        auto const& geom = m_level_bindings[lev].geom;
        auto const dx = geom.CellSizeArray();
        auto const plo = geom.ProbLoArray();
        for (amrex::MFIter mfi(ne_mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto const bx = mfi.tilebox();
            auto const ne = ne_mf.array(mfi);
            auto const np = np_mf.array(mfi);
            auto const nn = nn_mf.array(mfi);
            amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
                amrex::Real const z =
                    plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
                amrex::Real const z = amrex::Real(0.0);
#endif
                amrex::Real const r =
                    plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
                bool const inside = z >= m_debug_uniform_ne_z_min_m
                    && z <= m_debug_uniform_ne_z_max_m
                    && r <= m_debug_uniform_ne_radius_m;
                ne(i, j, k) = inside ? m_debug_uniform_ne_low_m3 : amrex::Real(0.0);
                np(i, j, k) = inside ? m_debug_uniform_ne_low_m3 : amrex::Real(0.0);
                nn(i, j, k) = amrex::Real(0.0);
            });
        }
    }
}

// ApplyCloudCurrentClosure was split into ComputeCloudCurrentClosureTarget
// (pre-solve: builds sigma_cloud) and RecordCloudCurrentClosureDiagnostics
// (post-solve: reports achieved fraction).  This keeps the Poisson solve
// Gauss's-law-consistent by enhancing conductivity before the solve instead
// of scaling E after the solve.
void RreaWarpXCoupling::ComputeCloudCurrentClosureTarget(amrex::Real dt_s)
{
    if (!m_cloud_current_closure || !m_advance || dt_s <= amrex::Real(0.0)) {
        return;
    }
    if (m_level_bindings.empty()) {
        return;
    }
    if (m_cloud_current_radius_m <= amrex::Real(0.0)) {
        amrex::Abort("rrea.cloud_current_radius_m must be positive when cloud_current_closure=1");
    }
    if (m_cloud_current_z_max_m <= m_cloud_current_z_min_m) {
        amrex::Abort(
            "rrea.cloud_current_z_max_m must exceed cloud_current_z_min_m when cloud_current_closure=1");
    }

    ++m_cloud_current_closure_count;

    m_cloud_current_last_mode_code = 1;
    m_cloud_current_last_carrier_code = 0;
    m_cloud_current_last_fallback_used = false;
    m_cloud_current_last_weight_volume_m3 = amrex::Real(0.0);
    m_cloud_current_last_effective_weighted_volume_m3 = amrex::Real(0.0);
    m_cloud_current_last_weight_min = amrex::Real(0.0);
    m_cloud_current_last_weight_max = amrex::Real(0.0);
    m_cloud_current_last_weight_mean = amrex::Real(0.0);
    m_cloud_current_last_active_volume_m3 = amrex::Real(0.0);
    m_cloud_current_last_mean_sigma_S_m = amrex::Real(0.0);
    m_cloud_current_last_target_mean_fraction =
        std::numeric_limits<amrex::Real>::quiet_NaN();
    m_cloud_current_last_target_apply_fraction =
        std::numeric_limits<amrex::Real>::quiet_NaN();
    m_cloud_current_last_achieved_weighted_mean_fraction =
        std::numeric_limits<amrex::Real>::quiet_NaN();
    m_cloud_current_last_achieved_unweighted_active_fraction =
        std::numeric_limits<amrex::Real>::quiet_NaN();
    m_cloud_current_last_distribution_alpha = amrex::Real(0.0);

    amrex::Real const tiny = amrex::Real(1.0e-300);
    amrex::Real const radial_sigma_m = amrex::max(m_cloud_current_radius_m, tiny);
    amrex::Real const z_span_m = amrex::max(
        m_cloud_current_z_max_m - m_cloud_current_z_min_m,
        tiny);
    amrex::Real const z_center_m =
        amrex::Real(0.5) * (m_cloud_current_z_min_m + m_cloud_current_z_max_m);
    amrex::Real const z_sigma_m =
        amrex::max(amrex::Real(0.5) * z_span_m, radial_sigma_m);

    auto const nonnegative_finite = [](amrex::Real value) noexcept -> amrex::Real {
        return std::isfinite(static_cast<double>(value))
            ? amrex::max(value, amrex::Real(0.0))
            : amrex::Real(0.0);
    };
    auto const smooth_channel_weight =
        [=](amrex::Real r, amrex::Real z) noexcept -> amrex::Real {
        amrex::Real const rr = r / radial_sigma_m;
        amrex::Real const zz = (z - z_center_m) / z_sigma_m;
        amrex::Real const exponent =
            amrex::max(
                -amrex::Real(0.5) * (rr * rr + zz * zz),
                amrex::Real(-80.0));
        return std::exp(exponent);
    };
    auto const effective_volume =
        [](amrex::Real weighted_volume, amrex::Real weighted_volume2) noexcept
        -> amrex::Real {
        return weighted_volume > amrex::Real(0.0)
            && weighted_volume2 > amrex::Real(0.0)
            ? weighted_volume * weighted_volume / weighted_volume2
            : amrex::Real(0.0);
    };

    amrex::Real sigma_peak = amrex::Real(0.0);
    amrex::Real n_pos_peak = amrex::Real(0.0);
    amrex::Real gaussian_weight_volume = amrex::Real(0.0);
    amrex::Real gaussian_weight2_volume = amrex::Real(0.0);
    for (int lev = 0; lev < static_cast<int>(m_level_bindings.size()); ++lev) {
        auto const& fluid = m_advance->Fluid(lev);
        auto const& sigma_mf = fluid.Conductivity();
        auto const& n_pos_mf = fluid.PositiveIonDensity();
        auto const& geom = m_level_bindings[lev].geom;
        auto const dx = geom.CellSizeArray();
        auto const plo = geom.ProbLoArray();
        for (amrex::MFIter mfi(sigma_mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto const bx = mfi.tilebox();
            auto const sigma_arr = sigma_mf.const_array(mfi);
            auto const n_pos_arr = n_pos_mf.const_array(mfi);
            amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
                amrex::Real const z =
                    plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
                amrex::Real const z = amrex::Real(0.0);
#endif
                amrex::Real const r =
                    plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
                amrex::Real const g = smooth_channel_weight(r, z);
                amrex::Real const volume = cell_volume_rz(geom, i, j);
                gaussian_weight_volume += g * volume;
                gaussian_weight2_volume += g * g * volume;
                sigma_peak = amrex::max(
                    sigma_peak,
                    nonnegative_finite(sigma_arr(i, j, k)));
                n_pos_peak = amrex::max(
                    n_pos_peak,
                    nonnegative_finite(n_pos_arr(i, j, k)));
            });
        }
    }
    amrex::ParallelDescriptor::ReduceRealMax(sigma_peak);
    amrex::ParallelDescriptor::ReduceRealMax(n_pos_peak);
    amrex::ParallelDescriptor::ReduceRealSum(gaussian_weight_volume);
    amrex::ParallelDescriptor::ReduceRealSum(gaussian_weight2_volume);

    amrex::Real const gaussian_effective_volume =
        effective_volume(gaussian_weight_volume, gaussian_weight2_volume);
    if (gaussian_weight_volume <= amrex::Real(0.0)
        || gaussian_effective_volume <= amrex::Real(0.0)) {
        return;
    }

    amrex::Real sigma_raw_weight_volume = amrex::Real(0.0);
    amrex::Real sigma_raw_weight2_volume = amrex::Real(0.0);
    amrex::Real n_pos_raw_weight_volume = amrex::Real(0.0);
    amrex::Real n_pos_raw_weight2_volume = amrex::Real(0.0);
    for (int lev = 0; lev < static_cast<int>(m_level_bindings.size()); ++lev) {
        auto const& fluid = m_advance->Fluid(lev);
        auto const& sigma_mf = fluid.Conductivity();
        auto const& n_pos_mf = fluid.PositiveIonDensity();
        auto const& geom = m_level_bindings[lev].geom;
        auto const dx = geom.CellSizeArray();
        auto const plo = geom.ProbLoArray();
        for (amrex::MFIter mfi(sigma_mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto const bx = mfi.tilebox();
            auto const sigma_arr = sigma_mf.const_array(mfi);
            auto const n_pos_arr = n_pos_mf.const_array(mfi);
            amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
                amrex::Real const z =
                    plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
                amrex::Real const z = amrex::Real(0.0);
#endif
                amrex::Real const r =
                    plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
                amrex::Real const g = smooth_channel_weight(r, z);
                amrex::Real const volume = cell_volume_rz(geom, i, j);
                if (sigma_peak > amrex::Real(0.0)) {
                    amrex::Real const raw =
                        g * nonnegative_finite(sigma_arr(i, j, k)) / sigma_peak;
                    sigma_raw_weight_volume += raw * volume;
                    sigma_raw_weight2_volume += raw * raw * volume;
                }
                if (n_pos_peak > amrex::Real(0.0)) {
                    amrex::Real const raw =
                        g * nonnegative_finite(n_pos_arr(i, j, k)) / n_pos_peak;
                    n_pos_raw_weight_volume += raw * volume;
                    n_pos_raw_weight2_volume += raw * raw * volume;
                }
            });
        }
    }
    amrex::ParallelDescriptor::ReduceRealSum(sigma_raw_weight_volume);
    amrex::ParallelDescriptor::ReduceRealSum(sigma_raw_weight2_volume);
    amrex::ParallelDescriptor::ReduceRealSum(n_pos_raw_weight_volume);
    amrex::ParallelDescriptor::ReduceRealSum(n_pos_raw_weight2_volume);

    amrex::Real const min_carrier_effective_volume =
        amrex::max(m_cloud_current_min_carrier_volume_fraction, amrex::Real(0.0))
        * gaussian_effective_volume;
    amrex::Real const sigma_effective_volume =
        effective_volume(sigma_raw_weight_volume, sigma_raw_weight2_volume);
    amrex::Real const n_pos_effective_volume =
        effective_volume(n_pos_raw_weight_volume, n_pos_raw_weight2_volume);

    int carrier_code = 3;
    if (sigma_peak > amrex::Real(0.0)
        && sigma_raw_weight_volume > amrex::Real(0.0)
        && sigma_effective_volume >= min_carrier_effective_volume) {
        carrier_code = 1;
    } else if (n_pos_peak > amrex::Real(0.0)
        && n_pos_raw_weight_volume > amrex::Real(0.0)
        && n_pos_effective_volume >= min_carrier_effective_volume) {
        carrier_code = 2;
    }
    m_cloud_current_last_carrier_code = carrier_code;
    m_cloud_current_last_fallback_used = carrier_code == 3;

    amrex::Vector<std::unique_ptr<amrex::MultiFab>> weights;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> scratch;
    weights.reserve(m_level_bindings.size());
    scratch.reserve(m_level_bindings.size());
    for (auto const& binding : m_level_bindings) {
        weights.push_back(std::make_unique<amrex::MultiFab>(
            binding.box_array,
            binding.distribution_map,
            1,
            1));
        scratch.push_back(std::make_unique<amrex::MultiFab>(
            binding.box_array,
            binding.distribution_map,
            1,
            1));
        weights.back()->setVal(amrex::Real(0.0));
        scratch.back()->setVal(amrex::Real(0.0));
    }

    for (int lev = 0; lev < static_cast<int>(m_level_bindings.size()); ++lev) {
        auto const& fluid = m_advance->Fluid(lev);
        auto const& sigma_mf = fluid.Conductivity();
        auto const& n_pos_mf = fluid.PositiveIonDensity();
        auto const& geom = m_level_bindings[lev].geom;
        auto const dx = geom.CellSizeArray();
        auto const plo = geom.ProbLoArray();
        for (amrex::MFIter mfi(*weights[lev], amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto const bx = mfi.tilebox();
            auto const sigma_arr = sigma_mf.const_array(mfi);
            auto const n_pos_arr = n_pos_mf.const_array(mfi);
            auto const weight_arr = weights[lev]->array(mfi);
            amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
                amrex::Real const z =
                    plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
                amrex::Real const z = amrex::Real(0.0);
#endif
                amrex::Real const r =
                    plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
                amrex::Real raw = smooth_channel_weight(r, z);
                if (carrier_code == 1) {
                    raw *= sigma_peak > amrex::Real(0.0)
                        ? nonnegative_finite(sigma_arr(i, j, k)) / sigma_peak
                        : amrex::Real(0.0);
                } else if (carrier_code == 2) {
                    raw *= n_pos_peak > amrex::Real(0.0)
                        ? nonnegative_finite(n_pos_arr(i, j, k)) / n_pos_peak
                        : amrex::Real(0.0);
                }
                weight_arr(i, j, k) =
                    std::isfinite(static_cast<double>(raw))
                    ? amrex::max(raw, amrex::Real(0.0))
                    : amrex::Real(0.0);
            });
        }
        weights[lev]->FillBoundary(m_level_bindings[lev].geom.periodicity());
    }

    for (int pass = 0; pass < m_cloud_current_smooth_passes; ++pass) {
        for (int lev = 0; lev < static_cast<int>(m_level_bindings.size()); ++lev) {
            auto const& geom = m_level_bindings[lev].geom;
            auto const domain = geom.Domain();
            for (amrex::MFIter mfi(*weights[lev], amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                auto const bx = mfi.tilebox();
                auto const in = weights[lev]->const_array(mfi);
                auto const out = scratch[lev]->array(mfi);
                amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
                    int const im = i > domain.smallEnd(0) ? i - 1 : i;
                    int const ip = i < domain.bigEnd(0) ? i + 1 : i;
#if (AMREX_SPACEDIM >= 2)
                    int const jm = j > domain.smallEnd(1) ? j - 1 : j;
                    int const jp = j < domain.bigEnd(1) ? j + 1 : j;
                    amrex::Real const value =
                        amrex::Real(0.5) * in(i, j, k)
                        + amrex::Real(0.125) * (
                            in(im, j, k) + in(ip, j, k)
                            + in(i, jm, k) + in(i, jp, k));
#else
                    amrex::Real const value =
                        amrex::Real(0.5) * in(i, j, k)
                        + amrex::Real(0.25) * (in(im, j, k) + in(ip, j, k));
#endif
                    out(i, j, k) =
                        std::isfinite(static_cast<double>(value))
                        ? amrex::max(value, amrex::Real(0.0))
                        : amrex::Real(0.0);
                });
            }
            scratch[lev]->FillBoundary(geom.periodicity());
        }
        weights.swap(scratch);
    }

    amrex::Real weight_volume = amrex::Real(0.0);
    amrex::Real weight2_volume = amrex::Real(0.0);
    amrex::Real total_volume = amrex::Real(0.0);
    amrex::Real weighted_sigma_sum = amrex::Real(0.0);
    amrex::Real weighted_abs_e_sum = amrex::Real(0.0);
    amrex::Real weighted_abs_e_weight2_sum = amrex::Real(0.0);
    amrex::Real active_abs_e_before_sum = amrex::Real(0.0);
    amrex::Real active_volume = amrex::Real(0.0);
    amrex::Real weight_min = std::numeric_limits<amrex::Real>::infinity();
    amrex::Real weight_max = amrex::Real(0.0);
    for (int lev = 0; lev < static_cast<int>(m_level_bindings.size()); ++lev) {
        auto const& sigma_mf = m_advance->Fluid(lev).Conductivity();
        auto const& ez_mf = *m_level_bindings[lev].efield_z;
        auto const& geom = m_level_bindings[lev].geom;
        auto const dx = geom.CellSizeArray();
        auto const plo = geom.ProbLoArray();
        for (amrex::MFIter mfi(*weights[lev], amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto const bx = mfi.tilebox();
            auto const weight_arr = weights[lev]->const_array(mfi);
            auto const sigma_arr = sigma_mf.const_array(mfi);
            auto const ez_arr = ez_mf.const_array(mfi);
            amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
                amrex::Real const z =
                    plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
                amrex::Real const z = amrex::Real(0.0);
#endif
                amrex::Real const r =
                    plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
                amrex::Real const volume = cell_volume_rz(geom, i, j);
                amrex::Real const weight =
                    nonnegative_finite(weight_arr(i, j, k));
                amrex::Real const abs_e = std::abs(ez_arr(i, j, k));
                total_volume += volume;
                weight_volume += weight * volume;
                weight2_volume += weight * weight * volume;
                weighted_sigma_sum += weight
                    * nonnegative_finite(sigma_arr(i, j, k)) * volume;
                weighted_abs_e_sum += weight * abs_e * volume;
                weighted_abs_e_weight2_sum += weight * weight * abs_e * volume;
                weight_min = amrex::min(weight_min, weight);
                weight_max = amrex::max(weight_max, weight);
                if (r <= m_cloud_current_radius_m
                    && z >= m_cloud_current_z_min_m
                    && z <= m_cloud_current_z_max_m) {
                    active_abs_e_before_sum += abs_e * volume;
                    active_volume += volume;
                }
            });
        }
    }
    amrex::ParallelDescriptor::ReduceRealSum(weight_volume);
    amrex::ParallelDescriptor::ReduceRealSum(weight2_volume);
    amrex::ParallelDescriptor::ReduceRealSum(total_volume);
    amrex::ParallelDescriptor::ReduceRealSum(weighted_sigma_sum);
    amrex::ParallelDescriptor::ReduceRealSum(weighted_abs_e_sum);
    amrex::ParallelDescriptor::ReduceRealSum(weighted_abs_e_weight2_sum);
    amrex::ParallelDescriptor::ReduceRealSum(active_abs_e_before_sum);
    amrex::ParallelDescriptor::ReduceRealSum(active_volume);
    amrex::ParallelDescriptor::ReduceRealMin(weight_min);
    amrex::ParallelDescriptor::ReduceRealMax(weight_max);

    if (!std::isfinite(static_cast<double>(weight_min))) {
        weight_min = amrex::Real(0.0);
    }
    m_cloud_current_last_weight_volume_m3 = weight_volume;
    m_cloud_current_last_effective_weighted_volume_m3 =
        effective_volume(weight_volume, weight2_volume);
    m_cloud_current_last_weight_min = weight_min;
    m_cloud_current_last_weight_max = weight_max;
    m_cloud_current_last_weight_mean =
        total_volume > amrex::Real(0.0) ? weight_volume / total_volume : amrex::Real(0.0);
    m_cloud_current_last_active_volume_m3 = active_volume;

    if (weight_volume <= amrex::Real(0.0)
        || weight_max <= amrex::Real(0.0)
        || weighted_abs_e_sum <= amrex::Real(0.0)) {
        return;
    }

    amrex::Real const mean_sigma = weighted_sigma_sum / weight_volume;
    amrex::Real const current_mean_abs_e_v_per_m =
        weighted_abs_e_sum / weight_volume;
    m_cloud_current_last_mean_sigma_S_m = mean_sigma;

    if (!m_cloud_abs_e_initialized) {
        m_cloud_initial_abs_e_v_per_m = current_mean_abs_e_v_per_m;
        m_cloud_initial_active_abs_e_v_per_m =
            active_volume > amrex::Real(0.0)
            ? active_abs_e_before_sum / active_volume
            : current_mean_abs_e_v_per_m;
        m_cloud_abs_e_v_per_m = m_cloud_initial_abs_e_v_per_m;
        m_cloud_abs_e_initialized = true;
    }

    amrex::Real const numerator =
        m_cloud_abs_e_v_per_m
        + dt_s * amrex::max(m_cloud_charging_current_density_A_m2, amrex::Real(0.0))
            / static_cast<amrex::Real>(eps0);
    amrex::Real const denominator =
        amrex::Real(1.0)
        + mean_sigma * dt_s / static_cast<amrex::Real>(eps0);
    m_cloud_abs_e_v_per_m =
        amrex::max(numerator / amrex::max(denominator, amrex::Real(1.0)), amrex::Real(0.0));

    amrex::Real const target_apply_fraction =
        current_mean_abs_e_v_per_m > amrex::Real(0.0)
        ? m_cloud_abs_e_v_per_m / current_mean_abs_e_v_per_m
        : amrex::Real(1.0);
    if (!std::isfinite(static_cast<double>(target_apply_fraction))
        || target_apply_fraction < amrex::Real(0.0)) {
        amrex::Abort("RREA cloud-current closure produced a non-finite or negative target fraction");
    }
    m_cloud_current_last_target_apply_fraction = target_apply_fraction;
    m_cloud_current_last_target_mean_fraction =
        m_cloud_initial_abs_e_v_per_m > amrex::Real(0.0)
        ? m_cloud_abs_e_v_per_m / m_cloud_initial_abs_e_v_per_m
        : std::numeric_limits<amrex::Real>::quiet_NaN();

    amrex::Real alpha = amrex::Real(0.0);
    if (weighted_abs_e_weight2_sum > amrex::Real(0.0)) {
        alpha = (m_cloud_abs_e_v_per_m - current_mean_abs_e_v_per_m)
            * weight_volume / weighted_abs_e_weight2_sum;
    }
    if (!std::isfinite(static_cast<double>(alpha))) {
        amrex::Abort("RREA cloud-current closure produced a non-finite weight coefficient");
    }
    if (alpha < amrex::Real(0.0)
        && weight_max > amrex::Real(0.0)
        && amrex::Real(1.0) + alpha * weight_max < amrex::Real(0.0)) {
        alpha = -amrex::Real(1.0) / weight_max;
    }
    m_cloud_current_last_distribution_alpha = alpha;

    // Build the cloud conductivity enhancement that, when added to sigma
    // before the Poisson solve, drives the implicit-conductivity update
    // toward the target field reduction WITHOUT violating Gauss's law.
    // For each cell the implicit solve gives approximately
    //     E_new ~= E_old * eps0 / (eps0 + dt*(sigma + sigma_cloud))
    // so to achieve E_new = scale * E_old we need
    //     sigma_cloud = (eps0 + dt*sigma) * (1/scale - 1) / dt.
    // This is an approximation (the Poisson solve is non-local), but the
    // solved field is always Gauss's-law-consistent.  The achieved fraction
    // is reported by RecordCloudCurrentClosureDiagnostics after the solve.
    if (m_cloud_sigma_enhancement.empty()) {
        m_cloud_sigma_enhancement.reserve(m_level_bindings.size());
        for (auto const& binding : m_level_bindings) {
            m_cloud_sigma_enhancement.push_back(std::make_unique<amrex::MultiFab>(
                binding.box_array,
                binding.distribution_map,
                1,
                0));
        }
    }
    for (int lev = 0; lev < static_cast<int>(m_level_bindings.size()); ++lev) {
        auto const& sigma_mf = m_advance->Fluid(lev).Conductivity();
        auto const& geom = m_level_bindings[lev].geom;
        auto& cloud_sigma = *m_cloud_sigma_enhancement[lev];
        for (amrex::MFIter mfi(cloud_sigma, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto const bx = mfi.tilebox();
            auto const weight_arr = weights[lev]->const_array(mfi);
            auto const sigma_arr = sigma_mf.const_array(mfi);
            auto const cloud_arr = cloud_sigma.array(mfi);
            amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
                amrex::Real const weight = nonnegative_finite(weight_arr(i, j, k));
                amrex::Real const scale =
                    amrex::max(amrex::Real(1.0) + alpha * weight, amrex::Real(1.0e-30));
                amrex::Real const sigma_local = nonnegative_finite(sigma_arr(i, j, k));
                amrex::Real const beta_local =
                    static_cast<amrex::Real>(eps0) + dt_s * sigma_local;
                amrex::Real const sigma_cloud =
                    scale < amrex::Real(1.0)
                        ? beta_local * (amrex::Real(1.0) / scale - amrex::Real(1.0)) / dt_s
                        : amrex::Real(0.0);
                cloud_arr(i, j, k) = std::isfinite(static_cast<double>(sigma_cloud))
                    ? amrex::max(sigma_cloud, amrex::Real(0.0))
                    : amrex::Real(0.0);
            });
        }
    }
    m_cloud_current_last_pre_solve_target_scale = target_apply_fraction;
}

void RreaWarpXCoupling::RecordCloudCurrentClosureDiagnostics()
{
    if (!m_cloud_current_closure || !m_advance) {
        return;
    }
    if (m_level_bindings.empty() || !m_cloud_abs_e_initialized) {
        return;
    }

    amrex::Real achieved_weighted_abs_e_sum = amrex::Real(0.0);
    amrex::Real achieved_active_abs_e_sum = amrex::Real(0.0);
    amrex::Real weight_volume = amrex::Real(0.0);
    amrex::Real active_volume = amrex::Real(0.0);
    for (int lev = 0; lev < static_cast<int>(m_level_bindings.size()); ++lev) {
        auto& ez = *m_level_bindings[lev].efield_z;
        auto const& fluid = m_advance->Fluid(lev);
        auto const& sigma_mf = fluid.Conductivity();
        auto const& geom = m_level_bindings[lev].geom;
        auto const dx = geom.CellSizeArray();
        auto const plo = geom.ProbLoArray();
        for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto const bx = mfi.tilebox();
            auto const ez_arr = ez.const_array(mfi);
            auto const sigma_arr = sigma_mf.const_array(mfi);
            amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
                amrex::Real const z =
                    plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
                amrex::Real const z = amrex::Real(0.0);
#endif
                amrex::Real const r =
                    plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
                amrex::Real const volume = cell_volume_rz(geom, i, j);
                amrex::Real const abs_e_after = std::abs(ez_arr(i, j, k));
                amrex::Real const sigma_local = nonnegative_finite(sigma_arr(i, j, k));
                // Use sigma as the weight proxy for diagnostics so we don't
                // need the (now-destroyed) smooth weights field.
                achieved_weighted_abs_e_sum += sigma_local * abs_e_after * volume;
                weight_volume += sigma_local * volume;
                if (r <= m_cloud_current_radius_m
                    && z >= m_cloud_current_z_min_m
                    && z <= m_cloud_current_z_max_m) {
                    achieved_active_abs_e_sum += abs_e_after * volume;
                    active_volume += volume;
                }
            });
        }
    }
    amrex::ParallelDescriptor::ReduceRealSum(achieved_weighted_abs_e_sum);
    amrex::ParallelDescriptor::ReduceRealSum(achieved_active_abs_e_sum);
    amrex::ParallelDescriptor::ReduceRealSum(weight_volume);
    amrex::ParallelDescriptor::ReduceRealSum(active_volume);

    amrex::Real const achieved_weighted_mean =
        weight_volume > amrex::Real(0.0)
        ? achieved_weighted_abs_e_sum / weight_volume
        : amrex::Real(0.0);
    m_cloud_current_last_achieved_weighted_mean_fraction =
        m_cloud_initial_abs_e_v_per_m > amrex::Real(0.0)
        ? achieved_weighted_mean / m_cloud_initial_abs_e_v_per_m
        : std::numeric_limits<amrex::Real>::quiet_NaN();
    m_cloud_current_last_achieved_unweighted_active_fraction =
        active_volume > amrex::Real(0.0)
        && m_cloud_initial_active_abs_e_v_per_m > amrex::Real(0.0)
        ? (achieved_active_abs_e_sum / active_volume)
            / m_cloud_initial_active_abs_e_v_per_m
        : std::numeric_limits<amrex::Real>::quiet_NaN();
}
bool RreaWarpXCoupling::AllRhoPicOldInitialized() const
{
    return std::all_of(
        m_rho_pic_old_initialized.begin(),
        m_rho_pic_old_initialized.end(),
        [](int value) { return value != 0; });
}

void RreaWarpXCoupling::TraceMPI(
    char const* stage,
    int lev,
    int step,
    amrex::Real time_s) const
{
    if (!m_debug_mpi_trace) {
        return;
    }
    std::string const trace_dir = m_debug_mpi_trace_dir.empty()
        ? join_path(m_output_dir, "mpi_trace")
        : m_debug_mpi_trace_dir;
    create_dir_all(trace_dir);

    int const rank = amrex::ParallelDescriptor::MyProc();
    int const nprocs = amrex::ParallelDescriptor::NProcs();
    std::string const path = join_path(trace_dir, amrex::Concatenate("rank_", rank, 4) + ".log");
    std::ofstream out(path, std::ios::app);
    out << "rank=" << rank
        << " nprocs=" << nprocs
        << " stage=" << stage
        << " step=" << step
        << " time_s=" << std::setprecision(17) << time_s
        << " level=" << lev
        << " initialized=" << (m_initialized ? 1 : 0)
        << " replace=" << (ReplacesWarpXPoisson() ? 1 : 0)
        << " adapters=" << (m_using_field_adapters ? 1 : 0)
        << " levels=" << m_level_bindings.size()
        << " div_j_fallback=" << (m_use_div_j_fallback ? 1 : 0)
        << " transport_disabled=" << (m_debug_disable_transport ? 1 : 0)
        << " diagnostics_disabled=" << (m_debug_disable_diagnostics ? 1 : 0)
        << " skip_poisson=" << (m_debug_skip_poisson_solve ? 1 : 0)
        << " copyback_disabled=" << (m_debug_disable_field_copyback ? 1 : 0)
        << " checkpoint_disabled=" << (m_debug_disable_checkpoint ? 1 : 0)
        << "\n";

    for (int ilev = 0; ilev < static_cast<int>(m_level_bindings.size()); ++ilev) {
        auto const& binding = m_level_bindings[ilev];
        out << "rank=" << rank
            << " stage=" << stage
            << " level_summary=" << ilev
            << " local_tiles=" << local_fab_count(*binding.rho_c_per_m3)
            << " rho_ba_hash=" << hash_box_array(binding.rho_c_per_m3->boxArray())
            << " rho_dm_hash=" << hash_distribution_mapping(binding.rho_c_per_m3->DistributionMap())
            << " phi_ba_hash=" << hash_box_array(binding.phi->boxArray())
            << " phi_dm_hash=" << hash_distribution_mapping(binding.phi->DistributionMap())
            << " er_ba_hash=" << hash_box_array(binding.efield_x->boxArray())
            << " er_dm_hash=" << hash_distribution_mapping(binding.efield_x->DistributionMap())
            << " ez_ba_hash=" << hash_box_array(binding.efield_z->boxArray())
            << " ez_dm_hash=" << hash_distribution_mapping(binding.efield_z->DistributionMap())
            << "\n";
    }
    out.flush();
}

void RreaWarpXCoupling::DebugBarrierTrace(
    char const* stage,
    int lev,
    int step,
    amrex::Real time_s) const
{
    if (!m_debug_mpi_trace) {
        return;
    }
    amrex::ParallelDescriptor::Barrier();
    TraceMPI(stage, lev, step, time_s);
}

void RreaWarpXCoupling::ValidateMPIConsensus(char const* name, int local_value) const
{
    int min_value = local_value;
    int max_value = local_value;
    amrex::ParallelDescriptor::ReduceIntMin(min_value);
    amrex::ParallelDescriptor::ReduceIntMax(max_value);
    if (min_value != max_value) {
        std::ostringstream message;
        message << "RREA MPI mismatch: " << name
                << " local=" << local_value
                << " min=" << min_value
                << " max=" << max_value;
        amrex::Abort(message.str());
    }
}

bool RreaWarpXCoupling::BeforeFieldSolve(
    WarpX& warpx,
    amrex::Real dt_s,
    int step,
    amrex::Real time_s)
{
    ABLASTR_PROFILE("RreaWarpXCoupling::BeforeFieldSolve");
    ReadParameters();
    DebugBarrierTrace("BeforeFieldSolve.enter", -1, step, time_s);
    DebugBarrierTrace("ReadParameters.done", -1, step, time_s);
    ValidateMPIConsensus("rrea.enable", m_enabled ? 1 : 0);
    ValidateMPIConsensus("rrea.replace_warpx_poisson", m_replace_warpx_poisson ? 1 : 0);
    ValidateMPIConsensus("m_initialized_preinit", m_initialized ? 1 : 0);
    if (!ReplacesWarpXPoisson()) {
        return false;
    }
    DebugBarrierTrace("InitFromWarpX.enter", -1, step, time_s);
    InitFromWarpX(warpx);
    DebugBarrierTrace("InitFromWarpX.done", -1, step, time_s);
    RefreshDensityRatioFields();
    ValidateMPIConsensus("m_initialized", m_initialized ? 1 : 0);
    ValidateMPIConsensus("m_using_field_adapters", m_using_field_adapters ? 1 : 0);
    ValidateMPIConsensus("m_level_bindings_size", static_cast<int>(m_level_bindings.size()));
    ValidateMPIConsensus("m_use_div_j_fallback", m_use_div_j_fallback ? 1 : 0);
    ValidateMPIConsensus("m_debug_disable_transport", m_debug_disable_transport ? 1 : 0);
    ValidateMPIConsensus("m_debug_disable_diagnostics", m_debug_disable_diagnostics ? 1 : 0);
    ValidateMPIConsensus("m_debug_skip_poisson_solve", m_debug_skip_poisson_solve ? 1 : 0);
    ValidateMPIConsensus("m_debug_disable_field_copyback", m_debug_disable_field_copyback ? 1 : 0);
    ValidateMPIConsensus("m_debug_disable_checkpoint", m_debug_disable_checkpoint ? 1 : 0);
    ValidateMPIConsensus("m_cloud_current_closure", m_cloud_current_closure ? 1 : 0);
    ValidateMPIConsensus("m_events_present", m_events ? 1 : 0);
    ValidateMPIConsensus("m_advance_present", m_advance ? 1 : 0);

    ++m_before_field_solve_count;
    ++m_poisson_replaced_count;

    if (dt_s <= amrex::Real(0.0)) {
        amrex::Abort("RREA coupling requires positive dt");
    }
    m_last_dt_s = dt_s;

    amrex::Print() << "RREA replacing WarpX electrostatic Poisson: step="
                   << step
                   << ", time_s=" << time_s
                   << ", dt_s=" << dt_s
                   << ", hook_call_count=" << m_before_field_solve_count
                   << ", poisson_replaced_count=" << m_poisson_replaced_count
                   << "\n";

    DebugBarrierTrace("AirInteraction.enter", -1, step, time_s);
    if (!m_debug_disable_transport && m_air_interaction) {
        m_air_interaction->Apply(warpx, *this, step, time_s, dt_s);
    }
    DebugBarrierTrace("AirInteraction.done", -1, step, time_s);

    // pic_charge_deposit_fix (EM/fluid review 2026-07): in the electrostatic
    // branch of WarpX::OneStep, PushParticlesandDeposit runs with
    // skip_deposition=true -- the stock design deposits rho inside
    // ElectrostaticSolver::ComputeSpaceChargeField, which this hook REPLACES.
    // Until now rho_fp therefore stayed identically zero in the coupled path:
    // the kinetic electron/positron space charge (seeds and the avalanche
    // head) never entered the field solve, leaving the fluid ion trail
    // unbalanced by +e*(transported kinetic weight).  Mirror the stock
    // sequence here: zero+deposit all species at their current (post-push,
    // post-transport) positions, then SyncRho (guard-cell sum, RZ inverse
    // volume scaling).  Running AFTER the transport also folds this step's
    // freshly spawned secondaries into the solve, closing part of the
    // documented one-step charge race (PHYSICS_FIX_2026_07 follow-up 6).
    {
        using ablastr::fields::Direction;
        using ::warpx::fields::FieldType;
        auto& fields = warpx.GetMultiFabRegister();
        bool const skip_lev0_coarse_patch = true;
        const ablastr::fields::MultiLevelScalarField rho_fp =
            fields.get_mr_levels(FieldType::rho_fp, warpx.finestLevel());
        const ablastr::fields::MultiLevelScalarField rho_cp =
            fields.get_mr_levels(
                FieldType::rho_cp, warpx.finestLevel(), skip_lev0_coarse_patch);
        warpx.GetPartContainer().DepositCharge(rho_fp, amrex::Real(0.0));
        amrex::Vector<std::unique_ptr<amrex::MultiFab>> rho_buf(
            warpx.finestLevel() + 1);
        warpx.SyncRho(rho_fp, rho_cp, amrex::GetVecOfPtrs(rho_buf));
    }
    DebugBarrierTrace("DepositCharge.done", -1, step, time_s);

    CopyWarpXFieldsToAdapters();
    DebugBarrierTrace("CopyWarpXFieldsToAdapters.done", -1, step, time_s);
    BuildPicCurrentDivergenceFallback(dt_s);
    DebugBarrierTrace("BuildPicCurrentDivergenceFallback.done", -1, step, time_s);

    for (int lev = 0; lev <= m_events->FinestLevel(); ++lev) {
        DebugBarrierTrace("EventNormalize.enter", lev, step, time_s);
        m_events->NormalizeAndSync(lev, dt_s);
        DebugBarrierTrace("EventNormalize.done", lev, step, time_s);
        auto& fluid = m_advance->Fluid(lev);
        amrex::MultiFab::Copy(
            fluid.LowElectronSourceRate(),
            m_events->LowElectronSourceRate(lev),
            0,
            0,
            1,
            0);
        amrex::MultiFab::Copy(
            fluid.PositiveIonSourceRate(),
            m_events->PositiveIonSourceRate(lev),
            0,
            0,
            1,
            0);
        amrex::MultiFab::Copy(
            fluid.DirectNegativeIonSourceRate(),
            m_events->DirectNegativeIonSourceRate(lev),
            0,
            0,
            1,
            0);
    }

    if (m_debug_skip_poisson_solve) {
        DebugBarrierTrace("AdvanceOneStep.skipped", -1, step, time_s);
    } else {
        DebugBarrierTrace("DebugUniformLowEnergyDensity.enter", -1, step, time_s);
        ApplyDebugUniformLowEnergyDensity();
        DebugBarrierTrace(
            m_debug_uniform_ne_low_m3 > amrex::Real(0.0)
                ? "DebugUniformLowEnergyDensity.done"
                : "DebugUniformLowEnergyDensity.skipped",
            -1,
            step,
            time_s);
        DebugBarrierTrace("CloudCurrentClosureTarget.enter", -1, step, time_s);
        ComputeCloudCurrentClosureTarget(dt_s);
        DebugBarrierTrace(
            m_cloud_current_closure ? "CloudCurrentClosureTarget.done" : "CloudCurrentClosureTarget.skipped",
            -1,
            step,
            time_s);
        // Pass cloud sigma enhancement to the advance config so the Poisson
        // solver sees the enhanced conductivity during the solve.
        m_advance_config.cloud_sigma_enhancement.clear();
        for (int lev = 0; lev < static_cast<int>(m_cloud_sigma_enhancement.size()); ++lev) {
            m_advance_config.cloud_sigma_enhancement.push_back(
                m_cloud_sigma_enhancement[lev].get());
        }
        DebugBarrierTrace("AdvanceOneStep.enter", -1, step, time_s);
        m_advance->AdvanceOneStep(dt_s, m_advance_config);
        DebugBarrierTrace("AdvanceOneStep.done", -1, step, time_s);
        DebugBarrierTrace("CloudCurrentClosureDiagnostics.enter", -1, step, time_s);
        RecordCloudCurrentClosureDiagnostics();
        DebugBarrierTrace(
            m_cloud_current_closure ? "CloudCurrentClosureDiagnostics.done" : "CloudCurrentClosureDiagnostics.skipped",
            -1,
            step,
            time_s);
    }

    if (m_debug_disable_field_copyback) {
        DebugBarrierTrace("CopyAdaptersToWarpXFields.skipped", -1, step, time_s);
        DebugBarrierTrace("FillBoundary.skipped", -1, step, time_s);
    } else if (m_debug_skip_poisson_solve) {
        DebugBarrierTrace("CopyAdaptersToWarpXFields.skipped_no_solve", -1, step, time_s);
        DebugBarrierTrace("FillBoundary.skipped_no_solve", -1, step, time_s);
    } else if (!m_debug_skip_poisson_solve) {
        CopyAdaptersToWarpXFields();
        DebugBarrierTrace("CopyAdaptersToWarpXFields.done", -1, step, time_s);
        DebugBarrierTrace("FillBoundary.enter", -1, step, time_s);
        for (int lev = 0; lev < static_cast<int>(m_level_bindings.size()); ++lev) {
            auto const& periodicity = m_level_bindings[lev].geom.periodicity();
            m_native_phi[lev]->FillBoundary(periodicity);
            m_native_er[lev]->FillBoundary(periodicity);
            m_native_ez[lev]->FillBoundary(periodicity);
        }
        DebugBarrierTrace("FillBoundary.done", -1, step, time_s);
    }

    if (m_video_diag_enable) {
        DebugBarrierTrace("VideoDiagnostics.enter", -1, step, time_s);
        MaybeWriteVideoFrame(warpx, step, time_s);
        DebugBarrierTrace("VideoDiagnostics.done", -1, step, time_s);
    } else {
        DebugBarrierTrace("VideoDiagnostics.skipped", -1, step, time_s);
    }

    if (m_fluid_continuation_export_enable) {
        DebugBarrierTrace("FluidContinuationExport.enter", -1, step, time_s);
        MaybeWriteFluidContinuationExport(step, time_s);
        DebugBarrierTrace(
            m_fluid_continuation_export_written
                ? "FluidContinuationExport.done_or_already_written"
                : "FluidContinuationExport.pending",
            -1,
            step,
            time_s);
    } else {
        DebugBarrierTrace("FluidContinuationExport.skipped", -1, step, time_s);
    }

    if (!m_debug_disable_diagnostics && m_diag_interval > 0 && step % m_diag_interval == 0) {
        DebugBarrierTrace("WriteDiagnostics.enter", -1, step, time_s);
        WriteDiagnostics(m_output_dir, step, time_s);
        DebugBarrierTrace("WriteDiagnostics.done", -1, step, time_s);
    } else {
        DebugBarrierTrace("WriteDiagnostics.skipped", -1, step, time_s);
    }

    for (int lev = 0; lev <= m_events->FinestLevel(); ++lev) {
        m_events->Reset(lev);
    }
    m_step_low_electron_source_weight = amrex::Real(0.0);
    m_step_positive_ion_source_weight = amrex::Real(0.0);
    m_step_direct_negative_ion_source_weight = amrex::Real(0.0);
    m_step_ionization_event_weight = amrex::Real(0.0);
    DebugBarrierTrace("BeforeFieldSolve.return_true", -1, step, time_s);
    return true;
}

void RreaWarpXCoupling::WriteMeshFields(std::string const& dir) const
{
    if (!m_initialized || !m_advance || !m_events) {
        return;
    }
    create_dir_all(dir);
    for (int lev = 0; lev <= m_advance->FinestLevel(); ++lev) {
        auto const& fluid = m_advance->Fluid(lev);
        std::string const level_dir = join_path(dir, amrex::Concatenate("Level_", lev, 1));
        create_dir_all(level_dir);
        amrex::VisMF::Write(fluid.LowElectronDensity(), join_path(level_dir, "ne_low"));
        amrex::VisMF::Write(fluid.PositiveIonDensity(), join_path(level_dir, "n_pos"));
        amrex::VisMF::Write(fluid.NegativeIonDensity(), join_path(level_dir, "n_neg"));
        amrex::VisMF::Write(fluid.FluidChargeDensity(), join_path(level_dir, "rho_fluid"));
        amrex::VisMF::Write(fluid.Conductivity(), join_path(level_dir, "sigma"));
        amrex::VisMF::Write(fluid.MaxwellTime(), join_path(level_dir, "tau_m"));
        amrex::VisMF::Write(
            m_events->LowElectronSourceRate(lev),
            join_path(level_dir, "S_low_electron"));
        amrex::VisMF::Write(
            m_events->PositiveIonSourceRate(lev),
            join_path(level_dir, "S_positive_ion"));
        amrex::VisMF::Write(
            m_events->DirectNegativeIonSourceRate(lev),
            join_path(level_dir, "S_direct_negative_ion"));
        amrex::VisMF::Write(
            m_events->IonizationEventCount(lev),
            join_path(level_dir, "ionization_event_count"));
        amrex::VisMF::Write(
            m_events->EnergyLossDensityEvPerM3(lev),
            join_path(level_dir, "energy_loss_density_ev_per_m3"));
        amrex::VisMF::Write(*m_rho_pic_old[lev], join_path(level_dir, "rho_pic_old"));
        amrex::VisMF::Write(*m_div_j_pic[lev], join_path(level_dir, "div_j_pic"));
    }
}

void RreaWarpXCoupling::ReadMeshFields(std::string const& dir)
{
    if (!m_initialized || !m_advance || !m_events) {
        m_pending_checkpoint_dir = dir;
        return;
    }
    std::string const metadata = join_path(join_path(dir, "rrea_checkpoint"), "metadata.json");
    std::string const root = amrex::FileExists(metadata)
        ? join_path(dir, "rrea_checkpoint")
        : dir;
    if (!amrex::FileExists(join_path(root, "Level_0/ne_low_H"))
        && !amrex::FileExists(join_path(root, "Level_0/ne_low/Header"))) {
        return;
    }
    for (int lev = 0; lev <= m_advance->FinestLevel(); ++lev) {
        auto& fluid = m_advance->Fluid(lev);
        std::string const level_dir = join_path(root, amrex::Concatenate("Level_", lev, 1));
        amrex::VisMF::Read(fluid.LowElectronDensity(), join_path(level_dir, "ne_low"));
        amrex::VisMF::Read(fluid.PositiveIonDensity(), join_path(level_dir, "n_pos"));
        amrex::VisMF::Read(fluid.NegativeIonDensity(), join_path(level_dir, "n_neg"));
        amrex::VisMF::Read(fluid.FluidChargeDensity(), join_path(level_dir, "rho_fluid"));
        amrex::VisMF::Read(fluid.Conductivity(), join_path(level_dir, "sigma"));
        amrex::VisMF::Read(fluid.MaxwellTime(), join_path(level_dir, "tau_m"));
        amrex::VisMF::Read(
            m_events->LowElectronSourceRate(lev),
            join_path(level_dir, "S_low_electron"));
        amrex::VisMF::Read(
            m_events->PositiveIonSourceRate(lev),
            join_path(level_dir, "S_positive_ion"));
        amrex::VisMF::Read(
            m_events->DirectNegativeIonSourceRate(lev),
            join_path(level_dir, "S_direct_negative_ion"));
        amrex::VisMF::Read(
            m_events->IonizationEventCount(lev),
            join_path(level_dir, "ionization_event_count"));
        amrex::VisMF::Read(
            m_events->EnergyLossDensityEvPerM3(lev),
            join_path(level_dir, "energy_loss_density_ev_per_m3"));
        amrex::VisMF::Read(*m_rho_pic_old[lev], join_path(level_dir, "rho_pic_old"));
        amrex::VisMF::Read(*m_div_j_pic[lev], join_path(level_dir, "div_j_pic"));
        m_rho_pic_old_initialized[lev] = 1;
    }
}

void RreaWarpXCoupling::WriteMetadata(std::string const& dir) const
{
    std::uint64_t const global_kinetic_secondary_electron_count =
        global_count_sum(m_kinetic_secondary_electron_count);
    std::uint64_t const global_photon_created_count =
        global_count_sum(m_photon_created_count);
    std::uint64_t const global_photon_interaction_count =
        global_count_sum(m_photon_interaction_count);
    std::uint64_t const global_electron_brems_photon_count =
        global_count_sum(m_electron_brems_photon_count);
    std::uint64_t const global_total_brems_photon_count =
        global_count_sum(m_total_brems_photon_count);
    std::uint64_t const global_positron_created_count =
        global_count_sum(m_positron_created_count);
    std::uint64_t const global_compton_interaction_count =
        global_count_sum(m_compton_interaction_count);
    std::uint64_t const global_photoelectric_interaction_count =
        global_count_sum(m_photoelectric_interaction_count);
    std::uint64_t const global_pair_production_count =
        global_count_sum(m_pair_production_count);
    std::uint64_t const global_pair_nuclear_count =
        global_count_sum(m_pair_nuclear_count);
    std::uint64_t const global_pair_triplet_count =
        global_count_sum(m_pair_triplet_count);
    std::uint64_t const global_positron_thermalized_count =
        global_count_sum(m_positron_thermalized_count);
    std::uint64_t const global_positron_bhabha_event_count =
        global_count_sum(m_positron_bhabha_event_count);
    std::uint64_t const global_positron_brems_event_count =
        global_count_sum(m_positron_brems_event_count);
    std::uint64_t const global_positron_annihilation_count =
        global_count_sum(m_positron_annihilation_count);
    std::uint64_t const global_positron_annihilation_at_rest_count =
        global_count_sum(m_positron_annihilation_at_rest_count);
    std::uint64_t const global_positron_annihilation_in_flight_count =
        global_count_sum(m_positron_annihilation_in_flight_count);
    std::uint64_t const global_thinned_particle_count =
        global_count_sum(m_thinned_particle_count);
    std::uint64_t const global_split_particle_count =
        global_count_sum(m_split_particle_count);
    std::uint64_t const global_hard_moller_event_count =
        global_count_sum(m_hard_moller_event_count);
    amrex::Real const global_kinetic_secondary_weight =
        global_real_sum(m_kinetic_secondary_weight);
    amrex::Real const global_photon_created_weight =
        global_real_sum(m_photon_created_weight);
    std::uint64_t const global_photon_roulette_killed_count =
        global_count_sum(m_photon_roulette_killed_count);
    amrex::Real const global_photon_roulette_killed_weight =
        global_real_sum(m_photon_roulette_killed_weight);
    amrex::Real const global_photon_roulette_boost_weight =
        global_real_sum(m_photon_roulette_boost_weight);
    std::uint64_t const global_offrank_ghost_deposit_count =
        global_count_sum(m_events ? m_events->OffrankGhostDepositCount() : 0);
    std::uint64_t const global_offrank_clamp_count =
        global_count_sum(m_events ? m_events->OffrankClampCount() : 0);
    std::uint64_t const global_electron_roulette_killed_count =
        global_count_sum(m_electron_roulette_killed_count);
    amrex::Real const global_electron_roulette_killed_weight =
        global_real_sum(m_electron_roulette_killed_weight);
    amrex::Real const global_electron_roulette_boost_weight =
        global_real_sum(m_electron_roulette_boost_weight);
    std::uint64_t const global_positron_roulette_killed_count =
        global_count_sum(m_positron_roulette_killed_count);
    amrex::Real const global_positron_roulette_killed_weight =
        global_real_sum(m_positron_roulette_killed_weight);
    amrex::Real const global_positron_roulette_boost_weight =
        global_real_sum(m_positron_roulette_boost_weight);
    amrex::Real const global_photon_interaction_weight =
        global_real_sum(m_photon_interaction_weight);
    amrex::Real const global_electron_brems_photon_weight =
        global_real_sum(m_electron_brems_photon_weight);
    amrex::Real const global_electron_brems_photon_energy_eV =
        global_real_sum(m_electron_brems_photon_energy_eV);
    amrex::Real const global_total_brems_photon_weight =
        global_real_sum(m_total_brems_photon_weight);
    amrex::Real const global_total_brems_photon_energy_eV =
        global_real_sum(m_total_brems_photon_energy_eV);
    amrex::Real const global_transport_ionization_weight =
        global_real_sum(m_transport_ionization_weight);
    amrex::Real const global_transport_low_secondary_weight =
        global_real_sum(m_transport_low_secondary_weight);
    amrex::Real const global_transport_kinetic_secondary_weight =
        global_real_sum(m_transport_kinetic_secondary_weight);
    amrex::Real const global_transport_energy_loss_eV =
        global_real_sum(m_transport_energy_loss_eV);
    amrex::Real const global_transport_photon_energy_eV =
        global_real_sum(m_transport_photon_energy_eV);
    amrex::Real const global_hard_moller_event_weight =
        global_real_sum(m_hard_moller_event_weight);
    amrex::Real const global_direct_hard_moller_electron_weight =
        global_real_sum(m_direct_hard_moller_electron_weight);
    amrex::Real const global_hard_moller_expected_event_weight =
        global_real_sum(m_hard_moller_expected_event_weight);
    amrex::Real const global_hard_moller_secondary_energy_weighted_sum_eV =
        global_real_sum(m_hard_moller_secondary_energy_weighted_sum_eV);
    amrex::Real const global_hard_moller_secondary_energy_weight_sum =
        global_real_sum(m_hard_moller_secondary_energy_weight_sum);
    amrex::Real const global_hard_moller_secondary_energy_max_eV =
        global_real_max(m_hard_moller_secondary_energy_max_eV);
    amrex::Real const global_hard_moller_secondary_energy_mean_eV =
        global_hard_moller_secondary_energy_weight_sum > amrex::Real(0.0)
        ? global_hard_moller_secondary_energy_weighted_sum_eV
            / global_hard_moller_secondary_energy_weight_sum
        : amrex::Real(0.0);
    amrex::Real const global_parent_drag_loss_eV =
        global_real_sum(m_parent_drag_loss_eV);
    amrex::Real const global_ion_pair_source_loss_eV =
        global_real_sum(m_ion_pair_source_loss_eV);
    amrex::Real const global_restricted_collision_loss_eV =
        global_real_sum(m_restricted_collision_loss_eV);
    amrex::Real const global_explicit_hard_moller_energy_loss_eV =
        global_real_sum(m_explicit_hard_moller_energy_loss_eV);
    amrex::Real const global_positron_created_weight =
        global_real_sum(m_positron_created_weight);
    amrex::Real const global_compton_interaction_weight =
        global_real_sum(m_compton_interaction_weight);
    amrex::Real const global_photoelectric_interaction_weight =
        global_real_sum(m_photoelectric_interaction_weight);
    amrex::Real const global_pair_production_weight =
        global_real_sum(m_pair_production_weight);
    amrex::Real const global_pair_nuclear_weight =
        global_real_sum(m_pair_nuclear_weight);
    amrex::Real const global_pair_triplet_weight =
        global_real_sum(m_pair_triplet_weight);
    amrex::Real const global_pair_recoil_electron_energy_eV =
        global_real_sum(m_pair_recoil_electron_energy_eV);
    amrex::Real const global_pair_local_deposit_energy_eV =
        global_real_sum(m_pair_local_deposit_energy_eV);
    amrex::Real const global_photon_seeded_electron_weight =
        global_real_sum(m_photon_seeded_electron_weight);
    amrex::Real const global_photon_seeded_positron_weight =
        global_real_sum(m_photon_seeded_positron_weight);
    amrex::Real const global_photon_seeded_kinetic_electron_weight =
        global_real_sum(m_photon_seeded_kinetic_electron_weight);
    amrex::Real const global_photon_seeded_low_electron_weight =
        global_real_sum(m_photon_seeded_low_electron_weight);
    amrex::Real const global_photon_seeded_kinetic_positron_weight =
        global_real_sum(m_photon_seeded_kinetic_positron_weight);
    amrex::Real const global_photon_seeded_below_cutoff_positron_weight =
        global_real_sum(m_photon_seeded_below_cutoff_positron_weight);
    amrex::Real const global_compton_kinetic_electron_weight =
        global_real_sum(m_compton_kinetic_electron_weight);
    amrex::Real const global_compton_low_electron_weight =
        global_real_sum(m_compton_low_electron_weight);
    amrex::Real const global_photoelectric_kinetic_electron_weight =
        global_real_sum(m_photoelectric_kinetic_electron_weight);
    amrex::Real const global_photoelectric_low_electron_weight =
        global_real_sum(m_photoelectric_low_electron_weight);
    amrex::Real const global_pair_kinetic_electron_weight =
        global_real_sum(m_pair_kinetic_electron_weight);
    amrex::Real const global_pair_low_electron_weight =
        global_real_sum(m_pair_low_electron_weight);
    amrex::Real const global_pair_kinetic_positron_weight =
        global_real_sum(m_pair_kinetic_positron_weight);
    amrex::Real const global_pair_below_cutoff_positron_weight =
        global_real_sum(m_pair_below_cutoff_positron_weight);
    amrex::Real const global_pair_triplet_recoil_kinetic_electron_weight =
        global_real_sum(m_pair_triplet_recoil_kinetic_electron_weight);
    amrex::Real const global_pair_triplet_recoil_low_electron_weight =
        global_real_sum(m_pair_triplet_recoil_low_electron_weight);
    amrex::Real const global_photon_absorbed_energy_eV =
        global_real_sum(m_photon_absorbed_energy_eV);
    amrex::Real const global_positron_transport_energy_loss_eV =
        global_real_sum(m_positron_transport_energy_loss_eV);
    amrex::Real const global_positron_bhabha_event_weight =
        global_real_sum(m_positron_bhabha_event_weight);
    amrex::Real const global_positron_bhabha_secondary_energy_eV =
        global_real_sum(m_positron_bhabha_secondary_energy_eV);
    amrex::Real const global_positron_bhabha_kinetic_secondary_weight =
        global_real_sum(m_positron_bhabha_kinetic_secondary_weight);
    amrex::Real const global_positron_brems_event_weight =
        global_real_sum(m_positron_brems_event_weight);
    amrex::Real const global_positron_brems_photon_energy_eV =
        global_real_sum(m_positron_brems_photon_energy_eV);
    amrex::Real const global_positron_annihilation_weight =
        global_real_sum(m_positron_annihilation_weight);
    amrex::Real const global_positron_annihilation_photon_energy_eV =
        global_real_sum(m_positron_annihilation_photon_energy_eV);
    amrex::Real const global_positron_annihilation_local_deposit_eV =
        global_real_sum(m_positron_annihilation_local_deposit_eV);
    amrex::Real const global_thinning_weight_delta =
        global_real_sum(m_thinning_weight_delta);
    amrex::Real const global_thinning_energy_delta_eV =
        global_real_sum(m_thinning_energy_delta_eV);
    amrex::Real const global_max_transport_hard_moller_tau =
        global_real_max(m_max_transport_hard_moller_tau);
    amrex::Real const global_max_transport_brems_tau =
        global_real_max(m_max_transport_brems_tau);
    amrex::Real const global_max_transport_photon_tau =
        global_real_max(m_max_transport_photon_tau);
    amrex::Real const global_max_transport_positron_tau =
        global_real_max(m_max_transport_positron_tau);
    amrex::Real const global_max_transport_optical_depth = amrex::max(
        amrex::max(global_max_transport_hard_moller_tau, global_max_transport_brems_tau),
        amrex::max(global_max_transport_photon_tau, global_max_transport_positron_tau));
    amrex::Real const global_max_transport_electron_energy_eV =
        global_real_max(m_max_transport_electron_energy_eV);
    amrex::Real const global_max_transport_photon_energy_seen_eV =
        global_real_max(m_max_transport_photon_energy_seen_eV);
    amrex::Real const global_max_transport_positron_energy_eV =
        global_real_max(m_max_transport_positron_energy_eV);
    amrex::Real const global_max_transport_table_energy_guard_fraction =
        global_real_max(m_max_transport_table_energy_guard_fraction);
    std::uint64_t const global_max_transport_subcycles =
        static_cast<std::uint64_t>(
            global_real_max(static_cast<amrex::Real>(m_max_transport_subcycles)));
    std::uint64_t const global_transport_optical_depth_violation_count =
        global_count_sum(m_transport_optical_depth_violation_count);
    std::uint64_t const global_strict_transport_abort_count =
        global_count_sum(m_strict_transport_abort_count);

    if (!amrex::ParallelDescriptor::IOProcessor()) {
        return;
    }
    std::ofstream output(join_path(dir, "metadata.json"));
    if (!output) {
        amrex::FileOpenFailed(join_path(dir, "metadata.json"));
    }
    output << std::setprecision(17);
    output << "{\n";
    output << "  \"schema\": \"rrea_milestone_c_checkpoint_v1\",\n";
    output << "  \"case_id\": \"" << json_escape(m_case_id) << "\",\n";
    output << "  \"seed_schedule_path\": \"" << json_escape(m_seed_schedule.Path()) << "\",\n";
    output << "  \"seed_schedule_sha256\": \"" << json_escape(m_seed_schedule.Sha256()) << "\",\n";
    output << "  \"interaction_table_manifest_path\": \""
           << json_escape(m_interaction_tables.ManifestPath()) << "\",\n";
    output << "  \"interaction_table_manifest_sha256\": \""
           << json_escape(m_interaction_tables.ManifestSha256()) << "\",\n";
    output << "  \"interaction_table_class\": \""
           << json_escape(m_interaction_tables.TableClass()) << "\",\n";
    output << "  \"photon_feedback_enabled\": "
           << (m_interaction_tables.PhotonFeedbackEnabled() ? 1 : 0) << ",\n";
    output << "  \"positron_transport_enabled\": "
           << (m_positron_transport_input_enabled ? 1 : 0) << ",\n";
    output << "  \"rng_scheme\": \"" << json_escape(m_rng_scheme) << "\",\n";
    output << "  \"rng_seed\": " << m_rng_seed << ",\n";
    output << "  \"hard_moller_secondary_threshold_eV\": "
           << m_hard_moller_secondary_threshold_eV << ",\n";
    output << "  \"hard_moller_mfp_scale\": "
           << m_interaction_tables.HardMollerMfpScale() << ",\n";
    output << "  \"electron_collision_loss_scale\": "
           << m_interaction_tables.ElectronCollisionLossScale() << ",\n";
    output << "  \"electron_scattering_theta_scale\": "
           << m_interaction_tables.ElectronScatteringThetaScale() << ",\n";
    {
        auto const& sensitivity = rrea::DebugTransportSensitivityOptions();
        output << "  \"debug_transport_sensitivity_active\": "
               << (sensitivity.enable ? 1 : 0) << ",\n";
        output << "  \"debug_scale_electron_collision_loss\": "
               << sensitivity.electron_collision_loss << ",\n";
        output << "  \"debug_scale_hard_moller_mfp\": "
               << sensitivity.hard_moller_mfp << ",\n";
        output << "  \"debug_scale_hard_moller_energy_loss\": "
               << sensitivity.hard_moller_energy_loss << ",\n";
        output << "  \"debug_scale_electron_scattering_theta\": "
               << sensitivity.electron_scattering_theta << ",\n";
        output << "  \"debug_scale_electron_wentzel_mfp\": "
               << sensitivity.electron_wentzel_mfp << ",\n";
        output << "  \"debug_scale_hard_moller_secondary_excess_energy\": "
               << sensitivity.hard_moller_secondary_excess_energy << ",\n";
    }
    {
        auto const& particle_debug = m_air_config.particle_interaction;
        output << "  \"debug_disable_photon_feedback_active\": "
               << (particle_debug.debug_disable_photon_feedback ? 1 : 0) << ",\n";
        output << "  \"debug_photon_feedback_rate_scale\": "
               << particle_debug.debug_photon_feedback_rate_scale << ",\n";
        output << "  \"debug_bremsstrahlung_rate_scale\": "
               << particle_debug.debug_bremsstrahlung_rate_scale << ",\n";
        output << "  \"debug_compton_channel_scale\": "
               << particle_debug.debug_compton_channel_scale << ",\n";
        output << "  \"debug_photoelectric_channel_scale\": "
               << particle_debug.debug_photoelectric_channel_scale << ",\n";
        output << "  \"debug_pair_channel_scale\": "
               << particle_debug.debug_pair_channel_scale << ",\n";
        output << "  \"debug_positron_bremsstrahlung_rate_scale\": "
               << particle_debug.debug_positron_bremsstrahlung_rate_scale << ",\n";
    }
    output << "  \"fluid_attachment_model\": \""
           << json_escape(m_advance_config.fluid.attachment_model) << "\",\n";
    output << "  \"attachment_frequency_s\": "
           << m_advance_config.fluid.attachment_frequency_s << ",\n";
    output << "  \"attachment_nu2_stp_s\": "
           << m_advance_config.fluid.attachment_nu2_stp_s << ",\n";
    output << "  \"attachment_nu3_stp_s\": "
           << m_advance_config.fluid.attachment_nu3_stp_s << ",\n";
    output << "  \"electron_mobility_model\": \""
           << json_escape(m_advance_config.fluid.electron_mobility_model) << "\",\n";
    output << "  \"electron_mobility_m2_per_vs\": "
           << m_advance_config.fluid.electron_mobility_m2_per_vs << ",\n";
    output << "  \"electron_reduced_mobility_stp_m2_per_vs\": "
           << m_advance_config.fluid.electron_reduced_mobility_stp_m2_per_vs << ",\n";
    output << "  \"ion_drift_enable\": "
           << (m_advance_config.fluid.ion_drift_enable ? 1 : 0) << ",\n";
    output << "  \"ion_mobility_model_input\": \"" << json_escape(m_ion_mobility_model)
           << "\",\n";
    output << "  \"cxx_low_energy_mobility_model_effective\": \""
           << json_escape(m_advance_config.fluid.ion_mobility_model) << "\",\n";
    output << "  \"positive_ion_mobility_m2_per_vs\": "
           << m_advance_config.fluid.positive_ion_mobility_m2_per_vs << ",\n";
    output << "  \"negative_ion_mobility_m2_per_vs\": "
           << m_advance_config.fluid.negative_ion_mobility_m2_per_vs << ",\n";
    output << "  \"positive_ion_reduced_mobility_stp_m2_per_vs\": "
           << m_positive_ion_reduced_mobility_stp_m2_per_vs << ",\n";
    output << "  \"negative_ion_reduced_mobility_stp_m2_per_vs\": "
           << m_negative_ion_reduced_mobility_stp_m2_per_vs << ",\n";
    output << "  \"ion_mobility_density_ratio_floor\": "
           << m_ion_mobility_density_ratio_floor << ",\n";
    output << "  \"ion_drift_cfl\": "
           << m_advance_config.fluid.ion_drift_cfl << ",\n";
    output << "  \"transport_density_ratio\": " << m_transport_density_ratio << ",\n";
    output << "  \"initial_field_mode\": \"" << json_escape(m_initial_field_mode) << "\",\n";
    output << "  \"field_profile_path\": \"" << json_escape(m_field_profile_path) << "\",\n";
    output << "  \"density_profile_path\": \"" << json_escape(m_density_profile_path) << "\",\n";
    output << "  \"profile_altitude_msl_at_z0_m\": " << m_profile_altitude_msl_at_z0_m << ",\n";
    output << "  \"transport_density_profile_enabled\": "
           << (m_transport_density_profile_enabled ? 1 : 0) << ",\n";
    output << "  \"profile_e0_peak_v_per_m\": "
           << std::abs(m_advance_config.field_initializer.ez_acceleration_v_per_m) << ",\n";
    output << "  \"cloud_current_closure\": " << (m_cloud_current_closure ? 1 : 0) << ",\n";
    output << "  \"cloud_current_radius_m\": " << m_cloud_current_radius_m << ",\n";
    output << "  \"cloud_current_z_min_m\": " << m_cloud_current_z_min_m << ",\n";
    output << "  \"cloud_current_z_max_m\": " << m_cloud_current_z_max_m << ",\n";
    output << "  \"cloud_charging_current_density_A_m2\": "
           << m_cloud_charging_current_density_A_m2 << ",\n";
    output << "  \"cloud_abs_e_initialized\": " << (m_cloud_abs_e_initialized ? 1 : 0) << ",\n";
    output << "  \"cloud_abs_e_v_per_m\": " << m_cloud_abs_e_v_per_m << ",\n";
    output << "  \"cloud_initial_abs_e_v_per_m\": " << m_cloud_initial_abs_e_v_per_m << ",\n";
    output << "  \"debug_uniform_ne_low_m3\": " << m_debug_uniform_ne_low_m3 << ",\n";
    output << "  \"debug_uniform_ne_radius_m\": " << m_debug_uniform_ne_radius_m << ",\n";
    output << "  \"seed_species_name\": \"" << json_escape(m_seed_species_name) << "\",\n";
    output << "  \"photon_species_name\": \"" << json_escape(m_photon_species_name) << "\",\n";
    output << "  \"positron_species_name\": \"" << json_escape(m_positron_species_name) << "\",\n";
    output << "  \"next_seed_event\": " << m_next_seed_event << ",\n";
    output << "  \"injected_macro_count\": " << m_injected_macro_count << ",\n";
    output << "  \"native_seed_particle_count\": " << m_native_seed_particle_count << ",\n";
    output << "  \"injected_physical_weight\": " << m_injected_physical_weight << ",\n";
    output << "  \"kinetic_secondary_electron_count\": " << global_kinetic_secondary_electron_count << ",\n";
    output << "  \"kinetic_secondary_weight\": " << global_kinetic_secondary_weight << ",\n";
    output << "  \"photon_created_count\": " << global_photon_created_count << ",\n";
    output << "  \"photon_created_weight\": " << global_photon_created_weight << ",\n";
    output << "  \"photon_roulette_killed_count\": " << global_photon_roulette_killed_count << ",\n";
    output << "  \"photon_roulette_killed_weight\": " << global_photon_roulette_killed_weight << ",\n";
    output << "  \"photon_roulette_boost_weight\": " << global_photon_roulette_boost_weight << ",\n";
    output << "  \"offrank_event_ghost_deposit_count\": "
           << global_offrank_ghost_deposit_count << ",\n";
    output << "  \"offrank_event_clamp_count\": "
           << global_offrank_clamp_count << ",\n";
    output << "  \"electron_roulette_killed_count\": "
           << global_electron_roulette_killed_count << ",\n";
    output << "  \"electron_roulette_killed_weight\": "
           << global_electron_roulette_killed_weight << ",\n";
    output << "  \"electron_roulette_boost_weight\": "
           << global_electron_roulette_boost_weight << ",\n";
    output << "  \"positron_roulette_killed_count\": "
           << global_positron_roulette_killed_count << ",\n";
    output << "  \"positron_roulette_killed_weight\": "
           << global_positron_roulette_killed_weight << ",\n";
    output << "  \"positron_roulette_boost_weight\": "
           << global_positron_roulette_boost_weight << ",\n";
    output << "  \"photon_interaction_count\": " << global_photon_interaction_count << ",\n";
    output << "  \"photon_interaction_weight\": " << global_photon_interaction_weight << ",\n";
    output << "  \"electron_brems_photon_count\": " << global_electron_brems_photon_count << ",\n";
    output << "  \"electron_brems_photon_weight\": " << global_electron_brems_photon_weight << ",\n";
    output << "  \"electron_brems_photon_energy_eV\": "
           << global_electron_brems_photon_energy_eV << ",\n";
    output << "  \"total_brems_photon_count\": " << global_total_brems_photon_count << ",\n";
    output << "  \"total_brems_photon_weight\": " << global_total_brems_photon_weight << ",\n";
    output << "  \"total_brems_photon_energy_eV\": "
           << global_total_brems_photon_energy_eV << ",\n";
    output << "  \"positron_created_count\": " << global_positron_created_count << ",\n";
    output << "  \"positron_created_weight\": " << global_positron_created_weight << ",\n";
    output << "  \"compton_interaction_count\": " << global_compton_interaction_count << ",\n";
    output << "  \"compton_interaction_weight\": " << global_compton_interaction_weight << ",\n";
    output << "  \"photoelectric_interaction_count\": " << global_photoelectric_interaction_count << ",\n";
    output << "  \"photoelectric_interaction_weight\": " << global_photoelectric_interaction_weight << ",\n";
    output << "  \"pair_production_count\": " << global_pair_production_count << ",\n";
    output << "  \"pair_nuclear_count\": " << global_pair_nuclear_count << ",\n";
    output << "  \"pair_triplet_count\": " << global_pair_triplet_count << ",\n";
    output << "  \"pair_production_weight\": " << global_pair_production_weight << ",\n";
    output << "  \"pair_nuclear_weight\": " << global_pair_nuclear_weight << ",\n";
    output << "  \"pair_triplet_weight\": " << global_pair_triplet_weight << ",\n";
    output << "  \"pair_recoil_electron_energy_eV\": " << global_pair_recoil_electron_energy_eV << ",\n";
    output << "  \"pair_local_deposit_energy_eV\": " << global_pair_local_deposit_energy_eV << ",\n";
    output << "  \"photon_seeded_electron_weight\": " << global_photon_seeded_electron_weight << ",\n";
    output << "  \"photon_seeded_positron_weight\": " << global_photon_seeded_positron_weight << ",\n";
    output << "  \"photon_seeded_kinetic_electron_weight\": "
           << global_photon_seeded_kinetic_electron_weight << ",\n";
    output << "  \"photon_seeded_low_electron_weight\": "
           << global_photon_seeded_low_electron_weight << ",\n";
    output << "  \"photon_seeded_kinetic_positron_weight\": "
           << global_photon_seeded_kinetic_positron_weight << ",\n";
    output << "  \"photon_seeded_below_cutoff_positron_weight\": "
           << global_photon_seeded_below_cutoff_positron_weight << ",\n";
    output << "  \"compton_kinetic_electron_weight\": "
           << global_compton_kinetic_electron_weight << ",\n";
    output << "  \"compton_low_electron_weight\": "
           << global_compton_low_electron_weight << ",\n";
    output << "  \"photoelectric_kinetic_electron_weight\": "
           << global_photoelectric_kinetic_electron_weight << ",\n";
    output << "  \"photoelectric_low_electron_weight\": "
           << global_photoelectric_low_electron_weight << ",\n";
    output << "  \"pair_kinetic_electron_weight\": "
           << global_pair_kinetic_electron_weight << ",\n";
    output << "  \"pair_low_electron_weight\": "
           << global_pair_low_electron_weight << ",\n";
    output << "  \"pair_kinetic_positron_weight\": "
           << global_pair_kinetic_positron_weight << ",\n";
    output << "  \"pair_below_cutoff_positron_weight\": "
           << global_pair_below_cutoff_positron_weight << ",\n";
    output << "  \"pair_triplet_recoil_kinetic_electron_weight\": "
           << global_pair_triplet_recoil_kinetic_electron_weight << ",\n";
    output << "  \"pair_triplet_recoil_low_electron_weight\": "
           << global_pair_triplet_recoil_low_electron_weight << ",\n";
    output << "  \"photon_absorbed_energy_eV\": " << global_photon_absorbed_energy_eV << ",\n";
    output << "  \"positron_transport_energy_loss_eV\": " << global_positron_transport_energy_loss_eV << ",\n";
    output << "  \"positron_thermalized_count\": " << global_positron_thermalized_count << ",\n";
    output << "  \"positron_bhabha_event_count\": " << global_positron_bhabha_event_count << ",\n";
    output << "  \"positron_bhabha_event_weight\": " << global_positron_bhabha_event_weight << ",\n";
    output << "  \"positron_bhabha_secondary_energy_eV\": "
           << global_positron_bhabha_secondary_energy_eV << ",\n";
    output << "  \"positron_bhabha_kinetic_secondary_weight\": "
           << global_positron_bhabha_kinetic_secondary_weight << ",\n";
    output << "  \"positron_brems_event_count\": " << global_positron_brems_event_count << ",\n";
    output << "  \"positron_brems_event_weight\": " << global_positron_brems_event_weight << ",\n";
    output << "  \"positron_brems_photon_energy_eV\": "
           << global_positron_brems_photon_energy_eV << ",\n";
    output << "  \"positron_annihilation_count\": " << global_positron_annihilation_count << ",\n";
    output << "  \"positron_annihilation_at_rest_count\": "
           << global_positron_annihilation_at_rest_count << ",\n";
    output << "  \"positron_annihilation_in_flight_count\": "
           << global_positron_annihilation_in_flight_count << ",\n";
    output << "  \"positron_annihilation_weight\": " << global_positron_annihilation_weight << ",\n";
    output << "  \"positron_annihilation_photon_energy_eV\": "
           << global_positron_annihilation_photon_energy_eV << ",\n";
    output << "  \"positron_annihilation_local_deposit_eV\": "
           << global_positron_annihilation_local_deposit_eV << ",\n";
    output << "  \"thinned_particle_count\": " << global_thinned_particle_count << ",\n";
    output << "  \"split_particle_count\": " << global_split_particle_count << ",\n";
    output << "  \"thinning_weight_delta\": " << global_thinning_weight_delta << ",\n";
    output << "  \"thinning_energy_delta_eV\": " << global_thinning_energy_delta_eV << ",\n";
    output << "  \"transport_ionization_weight\": " << global_transport_ionization_weight << ",\n";
    output << "  \"transport_low_secondary_weight\": " << global_transport_low_secondary_weight << ",\n";
    output << "  \"transport_kinetic_secondary_weight\": " << global_transport_kinetic_secondary_weight << ",\n";
    output << "  \"transport_energy_loss_eV\": " << global_transport_energy_loss_eV << ",\n";
    output << "  \"hard_moller_event_count\": " << global_hard_moller_event_count << ",\n";
    output << "  \"hard_moller_event_weight\": " << global_hard_moller_event_weight << ",\n";
    output << "  \"direct_hard_moller_electron_weight\": "
           << global_direct_hard_moller_electron_weight << ",\n";
    output << "  \"hard_moller_expected_event_weight\": "
           << global_hard_moller_expected_event_weight << ",\n";
    output << "  \"hard_moller_sampled_secondary_energy_mean_eV\": "
           << global_hard_moller_secondary_energy_mean_eV << ",\n";
    output << "  \"hard_moller_sampled_secondary_energy_max_eV\": "
           << global_hard_moller_secondary_energy_max_eV << ",\n";
    output << "  \"parent_drag_loss_eV\": "
           << global_parent_drag_loss_eV << ",\n";
    output << "  \"ion_pair_source_loss_eV\": "
           << global_ion_pair_source_loss_eV << ",\n";
    output << "  \"restricted_collision_loss_eV\": "
           << global_restricted_collision_loss_eV << ",\n";
    output << "  \"explicit_hard_moller_energy_loss_eV\": "
           << global_explicit_hard_moller_energy_loss_eV << ",\n";
    output << "  \"transport_photon_energy_eV\": " << global_transport_photon_energy_eV << ",\n";
    output << "  \"max_transport_hard_moller_tau\": " << global_max_transport_hard_moller_tau << ",\n";
    output << "  \"max_transport_brems_tau\": " << global_max_transport_brems_tau << ",\n";
    output << "  \"max_transport_photon_tau\": " << global_max_transport_photon_tau << ",\n";
    output << "  \"max_transport_positron_tau\": " << global_max_transport_positron_tau << ",\n";
    output << "  \"max_transport_subcycles\": " << global_max_transport_subcycles << ",\n";
    output << "  \"transport_optical_depth_violation_count\": "
           << global_transport_optical_depth_violation_count << ",\n";
    output << "  \"max_electron_energy_eV\": " << global_max_transport_electron_energy_eV << ",\n";
    output << "  \"max_photon_energy_eV\": " << global_max_transport_photon_energy_seen_eV << ",\n";
    output << "  \"max_positron_energy_eV\": " << global_max_transport_positron_energy_eV << ",\n";
    output << "  \"max_table_energy_guard_fraction\": "
           << global_max_transport_table_energy_guard_fraction << ",\n";
    output << "  \"strict_transport_abort\": "
           << (global_strict_transport_abort_count > 0 ? 1 : 0) << ",\n";
    output << "  \"injection_hook_count\": " << m_injection_hook_count << ",\n";
    output << "  \"before_field_solve_count\": " << m_before_field_solve_count << ",\n";
    output << "  \"poisson_replaced_count\": " << m_poisson_replaced_count << ",\n";
    output << "  \"diagnostics_write_count\": " << m_diagnostics_write_count << ",\n";
    output << "  \"checkpoint_write_count\": " << m_checkpoint_write_count << ",\n";
    output << "  \"checkpoint_read_count\": " << m_checkpoint_read_count << ",\n";
    output << "  \"cloud_current_closure_count\": " << m_cloud_current_closure_count << ",\n";
    output << "  \"video_frame_write_count\": " << m_video_frame_write_count << ",\n";
    output << "  \"rho_pic_old_initialized\": "
           << (AllRhoPicOldInitialized() ? 1 : 0) << "\n";
    output << "}\n";
}

void RreaWarpXCoupling::ReadMetadata(std::string const& dir)
{
    std::string const checkpoint_dir = join_path(dir, "rrea_checkpoint");
    std::string const metadata = amrex::FileExists(join_path(checkpoint_dir, "metadata.json"))
        ? join_path(checkpoint_dir, "metadata.json")
        : join_path(dir, "metadata.json");
    if (!amrex::FileExists(metadata)) {
        return;
    }
    std::ifstream input(metadata);
    std::string text(
        (std::istreambuf_iterator<char>(input)),
        std::istreambuf_iterator<char>());
    std::string const saved_sha = json_string_value(text, "seed_schedule_sha256");
    if (!saved_sha.empty() && !m_seed_schedule.Sha256().empty()
        && saved_sha != m_seed_schedule.Sha256()) {
        amrex::Abort("RREA seed schedule SHA256 mismatch during restart");
    }
    std::string const saved_manifest_sha =
        json_string_value(text, "interaction_table_manifest_sha256");
    if (!saved_manifest_sha.empty() && !m_interaction_tables.ManifestSha256().empty()
        && saved_manifest_sha != m_interaction_tables.ManifestSha256()) {
        amrex::Abort("RREA interaction table manifest SHA256 mismatch during restart");
    }
    m_next_seed_event = json_number_value<std::size_t>(
        text,
        "next_seed_event",
        m_next_seed_event);
    m_injected_macro_count = json_number_value<std::uint64_t>(
        text,
        "injected_macro_count",
        m_injected_macro_count);
    m_native_seed_particle_count = json_number_value<std::uint64_t>(
        text,
        "native_seed_particle_count",
        m_native_seed_particle_count);
    m_injected_physical_weight = json_number_value<amrex::Real>(
        text,
        "injected_physical_weight",
        m_injected_physical_weight);
    m_kinetic_secondary_electron_count = json_number_value<std::uint64_t>(
        text,
        "kinetic_secondary_electron_count",
        m_kinetic_secondary_electron_count);
    m_kinetic_secondary_weight = json_number_value<amrex::Real>(
        text,
        "kinetic_secondary_weight",
        m_kinetic_secondary_weight);
    m_photon_created_count = json_number_value<std::uint64_t>(
        text,
        "photon_created_count",
        m_photon_created_count);
    m_photon_created_weight = json_number_value<amrex::Real>(
        text,
        "photon_created_weight",
        m_photon_created_weight);
    m_photon_interaction_count = json_number_value<std::uint64_t>(
        text,
        "photon_interaction_count",
        m_photon_interaction_count);
    m_photon_interaction_weight = json_number_value<amrex::Real>(
        text,
        "photon_interaction_weight",
        m_photon_interaction_weight);
    m_electron_brems_photon_count = json_number_value<std::uint64_t>(
        text,
        "electron_brems_photon_count",
        m_electron_brems_photon_count);
    m_electron_brems_photon_weight = json_number_value<amrex::Real>(
        text,
        "electron_brems_photon_weight",
        m_electron_brems_photon_weight);
    m_electron_brems_photon_energy_eV = json_number_value<amrex::Real>(
        text,
        "electron_brems_photon_energy_eV",
        m_electron_brems_photon_energy_eV);
    m_total_brems_photon_count = json_number_value<std::uint64_t>(
        text,
        "total_brems_photon_count",
        m_total_brems_photon_count);
    m_total_brems_photon_weight = json_number_value<amrex::Real>(
        text,
        "total_brems_photon_weight",
        m_total_brems_photon_weight);
    m_total_brems_photon_energy_eV = json_number_value<amrex::Real>(
        text,
        "total_brems_photon_energy_eV",
        m_total_brems_photon_energy_eV);
    m_positron_created_count = json_number_value<std::uint64_t>(
        text,
        "positron_created_count",
        m_positron_created_count);
    m_positron_created_weight = json_number_value<amrex::Real>(
        text,
        "positron_created_weight",
        m_positron_created_weight);
    m_compton_interaction_count = json_number_value<std::uint64_t>(
        text,
        "compton_interaction_count",
        m_compton_interaction_count);
    m_compton_interaction_weight = json_number_value<amrex::Real>(
        text,
        "compton_interaction_weight",
        m_compton_interaction_weight);
    m_photoelectric_interaction_count = json_number_value<std::uint64_t>(
        text,
        "photoelectric_interaction_count",
        m_photoelectric_interaction_count);
    m_photoelectric_interaction_weight = json_number_value<amrex::Real>(
        text,
        "photoelectric_interaction_weight",
        m_photoelectric_interaction_weight);
    m_pair_production_count = json_number_value<std::uint64_t>(
        text,
        "pair_production_count",
        m_pair_production_count);
    m_pair_nuclear_count = json_number_value<std::uint64_t>(
        text,
        "pair_nuclear_count",
        m_pair_nuclear_count);
    m_pair_triplet_count = json_number_value<std::uint64_t>(
        text,
        "pair_triplet_count",
        m_pair_triplet_count);
    m_pair_production_weight = json_number_value<amrex::Real>(
        text,
        "pair_production_weight",
        m_pair_production_weight);
    m_pair_nuclear_weight = json_number_value<amrex::Real>(
        text,
        "pair_nuclear_weight",
        m_pair_nuclear_weight);
    m_pair_triplet_weight = json_number_value<amrex::Real>(
        text,
        "pair_triplet_weight",
        m_pair_triplet_weight);
    m_pair_recoil_electron_energy_eV = json_number_value<amrex::Real>(
        text,
        "pair_recoil_electron_energy_eV",
        m_pair_recoil_electron_energy_eV);
    m_pair_local_deposit_energy_eV = json_number_value<amrex::Real>(
        text,
        "pair_local_deposit_energy_eV",
        m_pair_local_deposit_energy_eV);
    m_photon_seeded_electron_weight = json_number_value<amrex::Real>(
        text,
        "photon_seeded_electron_weight",
        m_photon_seeded_electron_weight);
    m_photon_seeded_positron_weight = json_number_value<amrex::Real>(
        text,
        "photon_seeded_positron_weight",
        m_photon_seeded_positron_weight);
    m_photon_seeded_kinetic_electron_weight = json_number_value<amrex::Real>(
        text,
        "photon_seeded_kinetic_electron_weight",
        m_photon_seeded_kinetic_electron_weight);
    m_photon_seeded_low_electron_weight = json_number_value<amrex::Real>(
        text,
        "photon_seeded_low_electron_weight",
        m_photon_seeded_low_electron_weight);
    m_photon_seeded_kinetic_positron_weight = json_number_value<amrex::Real>(
        text,
        "photon_seeded_kinetic_positron_weight",
        m_photon_seeded_kinetic_positron_weight);
    m_photon_seeded_below_cutoff_positron_weight = json_number_value<amrex::Real>(
        text,
        "photon_seeded_below_cutoff_positron_weight",
        m_photon_seeded_below_cutoff_positron_weight);
    m_compton_kinetic_electron_weight = json_number_value<amrex::Real>(
        text,
        "compton_kinetic_electron_weight",
        m_compton_kinetic_electron_weight);
    m_compton_low_electron_weight = json_number_value<amrex::Real>(
        text,
        "compton_low_electron_weight",
        m_compton_low_electron_weight);
    m_photoelectric_kinetic_electron_weight = json_number_value<amrex::Real>(
        text,
        "photoelectric_kinetic_electron_weight",
        m_photoelectric_kinetic_electron_weight);
    m_photoelectric_low_electron_weight = json_number_value<amrex::Real>(
        text,
        "photoelectric_low_electron_weight",
        m_photoelectric_low_electron_weight);
    m_pair_kinetic_electron_weight = json_number_value<amrex::Real>(
        text,
        "pair_kinetic_electron_weight",
        m_pair_kinetic_electron_weight);
    m_pair_low_electron_weight = json_number_value<amrex::Real>(
        text,
        "pair_low_electron_weight",
        m_pair_low_electron_weight);
    m_pair_kinetic_positron_weight = json_number_value<amrex::Real>(
        text,
        "pair_kinetic_positron_weight",
        m_pair_kinetic_positron_weight);
    m_pair_below_cutoff_positron_weight = json_number_value<amrex::Real>(
        text,
        "pair_below_cutoff_positron_weight",
        m_pair_below_cutoff_positron_weight);
    m_pair_triplet_recoil_kinetic_electron_weight = json_number_value<amrex::Real>(
        text,
        "pair_triplet_recoil_kinetic_electron_weight",
        m_pair_triplet_recoil_kinetic_electron_weight);
    m_pair_triplet_recoil_low_electron_weight = json_number_value<amrex::Real>(
        text,
        "pair_triplet_recoil_low_electron_weight",
        m_pair_triplet_recoil_low_electron_weight);
    m_photon_absorbed_energy_eV = json_number_value<amrex::Real>(
        text,
        "photon_absorbed_energy_eV",
        m_photon_absorbed_energy_eV);
    m_positron_transport_energy_loss_eV = json_number_value<amrex::Real>(
        text,
        "positron_transport_energy_loss_eV",
        m_positron_transport_energy_loss_eV);
    m_positron_thermalized_count = json_number_value<std::uint64_t>(
        text,
        "positron_thermalized_count",
        m_positron_thermalized_count);
    m_positron_bhabha_event_count = json_number_value<std::uint64_t>(
        text,
        "positron_bhabha_event_count",
        m_positron_bhabha_event_count);
    m_positron_bhabha_event_weight = json_number_value<amrex::Real>(
        text,
        "positron_bhabha_event_weight",
        m_positron_bhabha_event_weight);
    m_positron_bhabha_secondary_energy_eV = json_number_value<amrex::Real>(
        text,
        "positron_bhabha_secondary_energy_eV",
        m_positron_bhabha_secondary_energy_eV);
    m_positron_bhabha_kinetic_secondary_weight = json_number_value<amrex::Real>(
        text,
        "positron_bhabha_kinetic_secondary_weight",
        m_positron_bhabha_kinetic_secondary_weight);
    m_positron_brems_event_count = json_number_value<std::uint64_t>(
        text,
        "positron_brems_event_count",
        m_positron_brems_event_count);
    m_positron_brems_event_weight = json_number_value<amrex::Real>(
        text,
        "positron_brems_event_weight",
        m_positron_brems_event_weight);
    m_positron_brems_photon_energy_eV = json_number_value<amrex::Real>(
        text,
        "positron_brems_photon_energy_eV",
        m_positron_brems_photon_energy_eV);
    m_positron_annihilation_count = json_number_value<std::uint64_t>(
        text,
        "positron_annihilation_count",
        m_positron_annihilation_count);
    m_positron_annihilation_at_rest_count = json_number_value<std::uint64_t>(
        text,
        "positron_annihilation_at_rest_count",
        m_positron_annihilation_at_rest_count);
    m_positron_annihilation_in_flight_count = json_number_value<std::uint64_t>(
        text,
        "positron_annihilation_in_flight_count",
        m_positron_annihilation_in_flight_count);
    m_positron_annihilation_weight = json_number_value<amrex::Real>(
        text,
        "positron_annihilation_weight",
        m_positron_annihilation_weight);
    m_positron_annihilation_photon_energy_eV = json_number_value<amrex::Real>(
        text,
        "positron_annihilation_photon_energy_eV",
        m_positron_annihilation_photon_energy_eV);
    m_positron_annihilation_local_deposit_eV = json_number_value<amrex::Real>(
        text,
        "positron_annihilation_local_deposit_eV",
        m_positron_annihilation_local_deposit_eV);
    m_thinned_particle_count = json_number_value<std::uint64_t>(
        text,
        "thinned_particle_count",
        m_thinned_particle_count);
    m_split_particle_count = json_number_value<std::uint64_t>(
        text,
        "split_particle_count",
        m_split_particle_count);
    m_thinning_weight_delta = json_number_value<amrex::Real>(
        text,
        "thinning_weight_delta",
        m_thinning_weight_delta);
    m_thinning_energy_delta_eV = json_number_value<amrex::Real>(
        text,
        "thinning_energy_delta_eV",
        m_thinning_energy_delta_eV);
    m_transport_ionization_weight = json_number_value<amrex::Real>(
        text,
        "transport_ionization_weight",
        m_transport_ionization_weight);
    m_transport_low_secondary_weight = json_number_value<amrex::Real>(
        text,
        "transport_low_secondary_weight",
        m_transport_low_secondary_weight);
    m_transport_kinetic_secondary_weight = json_number_value<amrex::Real>(
        text,
        "transport_kinetic_secondary_weight",
        m_transport_kinetic_secondary_weight);
    m_transport_energy_loss_eV = json_number_value<amrex::Real>(
        text,
        "transport_energy_loss_eV",
        m_transport_energy_loss_eV);
    m_hard_moller_secondary_threshold_eV = json_number_value<amrex::Real>(
        text,
        "hard_moller_secondary_threshold_eV",
        m_hard_moller_secondary_threshold_eV);
    m_hard_moller_event_count = json_number_value<std::uint64_t>(
        text,
        "hard_moller_event_count",
        m_hard_moller_event_count);
    m_hard_moller_event_weight = json_number_value<amrex::Real>(
        text,
        "hard_moller_event_weight",
        m_hard_moller_event_weight);
    m_direct_hard_moller_electron_weight = json_number_value<amrex::Real>(
        text,
        "direct_hard_moller_electron_weight",
        m_direct_hard_moller_electron_weight);
    m_hard_moller_expected_event_weight = json_number_value<amrex::Real>(
        text,
        "hard_moller_expected_event_weight",
        m_hard_moller_expected_event_weight);
    m_hard_moller_secondary_energy_max_eV = json_number_value<amrex::Real>(
        text,
        "hard_moller_sampled_secondary_energy_max_eV",
        m_hard_moller_secondary_energy_max_eV);
    m_parent_drag_loss_eV = json_number_value<amrex::Real>(
        text,
        "parent_drag_loss_eV",
        m_parent_drag_loss_eV);
    m_ion_pair_source_loss_eV = json_number_value<amrex::Real>(
        text,
        "ion_pair_source_loss_eV",
        m_ion_pair_source_loss_eV);
    m_restricted_collision_loss_eV = json_number_value<amrex::Real>(
        text,
        "restricted_collision_loss_eV",
        m_restricted_collision_loss_eV);
    m_explicit_hard_moller_energy_loss_eV = json_number_value<amrex::Real>(
        text,
        "explicit_hard_moller_energy_loss_eV",
        m_explicit_hard_moller_energy_loss_eV);
    m_transport_photon_energy_eV = json_number_value<amrex::Real>(
        text,
        "transport_photon_energy_eV",
        m_transport_photon_energy_eV);
    m_max_transport_hard_moller_tau = json_number_value<amrex::Real>(
        text,
        "max_transport_hard_moller_tau",
        m_max_transport_hard_moller_tau);
    m_max_transport_brems_tau = json_number_value<amrex::Real>(
        text,
        "max_transport_brems_tau",
        m_max_transport_brems_tau);
    m_max_transport_photon_tau = json_number_value<amrex::Real>(
        text,
        "max_transport_photon_tau",
        m_max_transport_photon_tau);
    m_max_transport_positron_tau = json_number_value<amrex::Real>(
        text,
        "max_transport_positron_tau",
        m_max_transport_positron_tau);
    m_max_transport_subcycles = json_number_value<std::uint64_t>(
        text,
        "max_transport_subcycles",
        m_max_transport_subcycles);
    m_transport_optical_depth_violation_count = json_number_value<std::uint64_t>(
        text,
        "transport_optical_depth_violation_count",
        m_transport_optical_depth_violation_count);
    m_max_transport_electron_energy_eV = json_number_value<amrex::Real>(
        text,
        "max_electron_energy_eV",
        m_max_transport_electron_energy_eV);
    m_max_transport_photon_energy_seen_eV = json_number_value<amrex::Real>(
        text,
        "max_photon_energy_eV",
        m_max_transport_photon_energy_seen_eV);
    m_max_transport_positron_energy_eV = json_number_value<amrex::Real>(
        text,
        "max_positron_energy_eV",
        m_max_transport_positron_energy_eV);
    m_max_transport_table_energy_guard_fraction = json_number_value<amrex::Real>(
        text,
        "max_table_energy_guard_fraction",
        m_max_transport_table_energy_guard_fraction);
    m_strict_transport_abort_count = json_number_value<std::uint64_t>(
        text,
        "strict_transport_abort",
        m_strict_transport_abort_count);
    m_injection_hook_count = json_number_value<std::uint64_t>(
        text,
        "injection_hook_count",
        m_injection_hook_count);
    m_before_field_solve_count = json_number_value<std::uint64_t>(
        text,
        "before_field_solve_count",
        m_before_field_solve_count);
    m_poisson_replaced_count = json_number_value<std::uint64_t>(
        text,
        "poisson_replaced_count",
        m_poisson_replaced_count);
    m_diagnostics_write_count = json_number_value<std::uint64_t>(
        text,
        "diagnostics_write_count",
        m_diagnostics_write_count);
    m_checkpoint_write_count = json_number_value<std::uint64_t>(
        text,
        "checkpoint_write_count",
        m_checkpoint_write_count);
    m_checkpoint_read_count = json_number_value<std::uint64_t>(
        text,
        "checkpoint_read_count",
        m_checkpoint_read_count);
    m_cloud_current_closure_count = json_number_value<std::uint64_t>(
        text,
        "cloud_current_closure_count",
        m_cloud_current_closure_count);
    int const cloud_initialized = json_number_value<int>(
        text,
        "cloud_abs_e_initialized",
        m_cloud_abs_e_initialized ? 1 : 0);
    m_cloud_abs_e_initialized = cloud_initialized != 0;
    m_cloud_abs_e_v_per_m = json_number_value<amrex::Real>(
        text,
        "cloud_abs_e_v_per_m",
        m_cloud_abs_e_v_per_m);
    m_cloud_initial_abs_e_v_per_m = json_number_value<amrex::Real>(
        text,
        "cloud_initial_abs_e_v_per_m",
        m_cloud_initial_abs_e_v_per_m);
    int const rho_initialized = json_number_value<int>(
        text,
        "rho_pic_old_initialized",
        -1);
    if (rho_initialized >= 0) {
        for (auto& value : m_rho_pic_old_initialized) {
            value = rho_initialized != 0 ? 1 : 0;
        }
    }
}

void RreaWarpXCoupling::LoadVideoFrameSchedule()
{
    if (m_video_schedule_loaded) {
        return;
    }
    if (!m_video_diag_enable) {
        m_video_schedule_loaded = true;
        return;
    }
    if (!amrex::FileExists(m_video_diag_frame_schedule_path)) {
        amrex::Abort(
            "RREA video frame schedule file not found: "
            + m_video_diag_frame_schedule_path);
    }

    std::ifstream input(m_video_diag_frame_schedule_path);
    if (!input) {
        amrex::FileOpenFailed(m_video_diag_frame_schedule_path);
    }
    std::string header;
    if (!std::getline(input, header)) {
        amrex::Abort("RREA video frame schedule is empty: " + m_video_diag_frame_schedule_path);
    }
    auto const columns = split_csv_line(header);
    int const capture_index_col = column_index(columns, "capture_index", 0);
    int const step_col = column_index(columns, "step", 1);
    int const time_col = column_index(columns, "target_time_s", 2);
    if (step_col < 0 || step_col >= static_cast<int>(columns.size())) {
        amrex::Abort("RREA video frame schedule requires a step column");
    }

    m_video_frames.clear();
    std::string line;
    int row = 1;
    while (std::getline(input, line)) {
        ++row;
        if (line.empty()) {
            continue;
        }
        auto const fields = split_csv_line(line);
        if (step_col >= static_cast<int>(fields.size())) {
            amrex::Abort(
                "RREA video frame schedule row has too few columns: row "
                + std::to_string(row));
        }
        RreaVideoFrameRequest request;
        request.capture_index =
            capture_index_col < static_cast<int>(fields.size())
            ? std::stoi(fields[capture_index_col])
            : static_cast<int>(m_video_frames.size());
        request.step = std::stoi(fields[step_col]);
        request.target_time_s =
            time_col < static_cast<int>(fields.size())
            ? static_cast<amrex::Real>(std::stod(fields[time_col]))
            : amrex::Real(0.0);
        if (request.step < 0) {
            amrex::Abort("RREA video frame schedule contains a negative step");
        }
        m_video_frames.push_back(request);
    }
    std::sort(
        m_video_frames.begin(),
        m_video_frames.end(),
        [](RreaVideoFrameRequest const& lhs, RreaVideoFrameRequest const& rhs) {
            if (lhs.step != rhs.step) {
                return lhs.step < rhs.step;
            }
            return lhs.capture_index < rhs.capture_index;
        });
    m_next_video_frame = 0;
    m_video_schedule_loaded = true;
    amrex::Print() << "RREA video diagnostic loaded "
                   << m_video_frames.size()
                   << " frame requests from "
                   << m_video_diag_frame_schedule_path
                   << "\n";
}

void RreaWarpXCoupling::MaybeWriteVideoFrame(
    WarpX& warpx,
    int step,
    amrex::Real time_s)
{
    if (!m_video_diag_enable || !m_initialized || m_level_bindings.empty()) {
        return;
    }
    LoadVideoFrameSchedule();
    while (m_next_video_frame < m_video_frames.size()
           && m_video_frames[m_next_video_frame].step < step) {
        ++m_next_video_frame;
    }
    if (m_next_video_frame >= m_video_frames.size()
        || m_video_frames[m_next_video_frame].step != step) {
        return;
    }

    auto const& binding = m_level_bindings[0];
    auto const prob_lo = binding.geom.ProbLoArray();
    auto const prob_hi = binding.geom.ProbHiArray();
    amrex::Real const domain_r_min_m = prob_lo[0];
    amrex::Real const domain_r_max_m = prob_hi[0];
#if (AMREX_SPACEDIM >= 2)
    amrex::Real const domain_z_min_m = prob_lo[1];
    amrex::Real const domain_z_max_m = prob_hi[1];
#else
    amrex::Real const domain_z_min_m = amrex::Real(0.0);
    amrex::Real const domain_z_max_m = amrex::Real(1.0);
#endif
    amrex::Real const r_min_m =
        std::isfinite(static_cast<double>(m_video_diag_r_min_m))
        ? amrex::max(domain_r_min_m, m_video_diag_r_min_m)
        : domain_r_min_m;
    amrex::Real const r_max_m =
        std::isfinite(static_cast<double>(m_video_diag_r_max_m))
        ? amrex::min(domain_r_max_m, m_video_diag_r_max_m)
        : domain_r_max_m;
    amrex::Real const z_min_m =
        std::isfinite(static_cast<double>(m_video_diag_z_min_m))
        ? amrex::max(domain_z_min_m, m_video_diag_z_min_m)
        : domain_z_min_m;
    amrex::Real const z_max_m =
        std::isfinite(static_cast<double>(m_video_diag_z_max_m))
        ? amrex::min(domain_z_max_m, m_video_diag_z_max_m)
        : domain_z_max_m;
    if (r_max_m <= r_min_m || z_max_m <= z_min_m) {
        amrex::Abort("RREA video diagnostic requires positive RZ extents");
    }

    int const nr = m_video_diag_nr;
    int const nz = m_video_diag_nz;
    std::size_t const cell_count =
        static_cast<std::size_t>(nr) * static_cast<std::size_t>(nz);
    std::vector<amrex::Real> electron_weight(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> positive_ion_density_volume_sum(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> positive_ion_volume(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> field_volume_sum(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> field_volume(cell_count, amrex::Real(0.0));
    VideoParticleMoments particle_moments;
    VideoFieldDirectionMoments field_moments;
    amrex::Real const video_dr = (r_max_m - r_min_m) / static_cast<amrex::Real>(nr);
    amrex::Real const video_dz = (z_max_m - z_min_m) / static_cast<amrex::Real>(nz);
    amrex::Real const active_z_min =
        std::isfinite(static_cast<double>(m_profile_active_z_min_m))
        ? m_profile_active_z_min_m
        : z_min_m;
    amrex::Real const active_z_max =
        std::isfinite(static_cast<double>(m_profile_active_z_max_m))
        ? m_profile_active_z_max_m
        : z_max_m;

#if defined(WARPX_DIM_RZ)
    auto& electrons = warpx.GetPartContainer().GetParticleContainerFromName(m_seed_species_name);
    static constexpr amrex::Real electron_rest_energy_eV = 510998.95000;
    static constexpr amrex::Real c_m_per_s = 299792458.0;
    for (WarpXParIter pti(electrons, 0); pti.isValid(); ++pti) {
        auto& attribs = pti.GetAttribs();
        auto const* const r_data = attribs[PIdx::r].dataPtr();
        auto const* const z_data = attribs[PIdx::z].dataPtr();
        auto const* const w_data = attribs[PIdx::w].dataPtr();
        auto const* const ux_data = attribs[PIdx::ux].dataPtr();
        auto const* const uy_data = attribs[PIdx::uy].dataPtr();
        auto const* const uz_data = attribs[PIdx::uz].dataPtr();
        auto const* const theta_data = attribs[PIdx::theta].dataPtr();
        long const np = pti.numParticles();
        for (long ip = 0; ip < np; ++ip) {
            amrex::Real const r = r_data[ip];
            amrex::Real const z = z_data[ip];
            if (r < r_min_m || r >= r_max_m || z < z_min_m || z >= z_max_m) {
                continue;
            }
            amrex::Real const u2 = ux_data[ip] * ux_data[ip]
                + uy_data[ip] * uy_data[ip]
                + uz_data[ip] * uz_data[ip];
            amrex::Real const gamma =
                std::sqrt(amrex::Real(1.0) + u2 / (c_m_per_s * c_m_per_s));
            amrex::Real const kinetic_eV =
                (gamma - amrex::Real(1.0)) * electron_rest_energy_eV;
            if (kinetic_eV < m_video_diag_energy_threshold_eV) {
                continue;
            }
            amrex::Real const particle_weight = w_data[ip];
            amrex::Real const theta = theta_data[ip];
            amrex::Real const u_norm = std::sqrt(u2);
            amrex::Real const dir_z =
                u_norm > amrex::Real(0.0) ? uz_data[ip] / u_norm : amrex::Real(1.0);
            amrex::Real const radial_dir =
                u_norm > amrex::Real(0.0)
                ? (ux_data[ip] * std::cos(theta) + uy_data[ip] * std::sin(theta)) / u_norm
                : amrex::Real(0.0);
            ++particle_moments.macro_count;
            particle_moments.weight += particle_weight;
            particle_moments.r_sum += particle_weight * r;
            particle_moments.r2_sum += particle_weight * r * r;
            particle_moments.z_sum += particle_weight * z;
            particle_moments.z2_sum += particle_weight * z * z;
            particle_moments.kinetic_sum_eV += particle_weight * kinetic_eV;
            particle_moments.uz_over_u_sum += particle_weight * dir_z;
            particle_moments.radial_over_u_sum += particle_weight * radial_dir;
            particle_moments.abs_ur_over_abs_uz_sum +=
                particle_weight * std::abs(radial_dir)
                / amrex::max(std::abs(dir_z), amrex::Real(1.0e-12));
            if (dir_z > amrex::Real(0.0)) {
                particle_moments.positive_uz_weight += particle_weight;
            } else if (dir_z < amrex::Real(0.0)) {
                particle_moments.negative_uz_weight += particle_weight;
            }
            particle_moments.min_r = amrex::min(particle_moments.min_r, r);
            particle_moments.max_r = amrex::max(particle_moments.max_r, r);
            particle_moments.min_z = amrex::min(particle_moments.min_z, z);
            particle_moments.max_z = amrex::max(particle_moments.max_z, z);
            int const ir = std::min(
                nr - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::floor((r - r_min_m) / (r_max_m - r_min_m)
                                   * static_cast<amrex::Real>(nr)))));
            int const iz = std::min(
                nz - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::floor((z - z_min_m) / (z_max_m - z_min_m)
                                   * static_cast<amrex::Real>(nz)))));
            electron_weight[static_cast<std::size_t>(iz) * nr + ir] += w_data[ip];
        }
    }
#else
    amrex::Abort("RREA video diagnostic currently supports WarpX RZ builds only");
#endif

    auto const dx = binding.geom.CellSizeArray();
    auto const plo = binding.geom.ProbLoArray();
    auto const& positive_ion_mf = m_advance->Fluid(0).PositiveIonDensity();
    for (amrex::MFIter mfi(positive_ion_mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const npos_arr = positive_ion_mf.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            amrex::ignore_unused(k);
            amrex::Real const r =
                plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const z =
                plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
            amrex::Real const z = amrex::Real(0.0);
#endif
            amrex::Real const cell_r_lo = r - amrex::Real(0.5) * dx[0];
            amrex::Real const cell_r_hi = r + amrex::Real(0.5) * dx[0];
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const cell_z_lo = z - amrex::Real(0.5) * dx[1];
            amrex::Real const cell_z_hi = z + amrex::Real(0.5) * dx[1];
#else
            amrex::Real const cell_z_lo = z_min_m;
            amrex::Real const cell_z_hi = z_max_m;
#endif
            if (cell_r_hi <= r_min_m || cell_r_lo >= r_max_m
                || cell_z_hi <= z_min_m || cell_z_lo >= z_max_m) {
                return;
            }
            int const ir_lo = std::min(
                nr - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::floor((amrex::max(cell_r_lo, r_min_m) - r_min_m)
                                   / video_dr))));
            int const ir_hi = std::min(
                nr - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::ceil((amrex::min(cell_r_hi, r_max_m) - r_min_m)
                                  / video_dr) - 1)));
            int const iz_lo = std::min(
                nz - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::floor((amrex::max(cell_z_lo, z_min_m) - z_min_m)
                                   / video_dz))));
            int const iz_hi = std::min(
                nz - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::ceil((amrex::min(cell_z_hi, z_max_m) - z_min_m)
                                  / video_dz) - 1)));
            amrex::Real const npos = npos_arr(i, j, k);
            for (int iz = iz_lo; iz <= iz_hi; ++iz) {
                amrex::Real const bin_z_lo =
                    z_min_m + static_cast<amrex::Real>(iz) * video_dz;
                amrex::Real const bin_z_hi = bin_z_lo + video_dz;
                amrex::Real const overlap_z_lo = amrex::max(cell_z_lo, bin_z_lo);
                amrex::Real const overlap_z_hi = amrex::min(cell_z_hi, bin_z_hi);
                for (int ir = ir_lo; ir <= ir_hi; ++ir) {
                    amrex::Real const bin_r_lo =
                        r_min_m + static_cast<amrex::Real>(ir) * video_dr;
                    amrex::Real const bin_r_hi = bin_r_lo + video_dr;
                    amrex::Real const overlap_volume = rz_overlap_volume(
                        amrex::max(cell_r_lo, bin_r_lo),
                        amrex::min(cell_r_hi, bin_r_hi),
                        overlap_z_lo,
                        overlap_z_hi);
                    if (overlap_volume <= amrex::Real(0.0)) {
                        continue;
                    }
                    std::size_t const out_index = static_cast<std::size_t>(iz) * nr + ir;
                    positive_ion_density_volume_sum[out_index] += npos * overlap_volume;
                    positive_ion_volume[out_index] += overlap_volume;
                }
            }
        });
    }

    auto const& er_mf = *binding.efield_x;
    auto const& ez_mf = *binding.efield_z;
    for (amrex::MFIter mfi(ez_mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const ez_arr = ez_mf.const_array(mfi);
        auto const er_arr = er_mf.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            amrex::Real const r =
                plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const z =
                plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
            amrex::Real const z = amrex::Real(0.0);
#endif
            amrex::Real const cell_r_lo = r - amrex::Real(0.5) * dx[0];
            amrex::Real const cell_r_hi = r + amrex::Real(0.5) * dx[0];
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const cell_z_lo = z - amrex::Real(0.5) * dx[1];
            amrex::Real const cell_z_hi = z + amrex::Real(0.5) * dx[1];
#else
            amrex::Real const cell_z_lo = z_min_m;
            amrex::Real const cell_z_hi = z_max_m;
#endif
            if (cell_r_hi <= r_min_m || cell_r_lo >= r_max_m
                || cell_z_hi <= z_min_m || cell_z_lo >= z_max_m) {
                return;
            }
            int const ir_lo = std::min(
                nr - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::floor((amrex::max(cell_r_lo, r_min_m) - r_min_m)
                                   / video_dr))));
            int const ir_hi = std::min(
                nr - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::ceil((amrex::min(cell_r_hi, r_max_m) - r_min_m)
                                  / video_dr) - 1)));
            int const iz_lo = std::min(
                nz - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::floor((amrex::max(cell_z_lo, z_min_m) - z_min_m)
                                   / video_dz))));
            int const iz_hi = std::min(
                nz - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::ceil((amrex::min(cell_z_hi, z_max_m) - z_min_m)
                                  / video_dz) - 1)));
            amrex::IntVect const iv(AMREX_D_DECL(i, j, k));
            amrex::Real const er = er_mf.boxArray()[mfi.index()].contains(iv)
                ? er_arr(i, j, k)
                : amrex::Real(0.0);
            amrex::Real const ez = ez_arr(i, j, k);
            amrex::Real const abs_e_kvpm =
                std::sqrt(er * er + ez * ez) / amrex::Real(1000.0);
            if (r >= r_min_m && r <= r_max_m && z >= active_z_min && z <= active_z_max) {
                amrex::Real const volume = cell_volume_rz(binding.geom, i, j);
                amrex::Real const abs_er = std::abs(er);
                amrex::Real const abs_ez = std::abs(ez);
                amrex::Real const abs_e = std::sqrt(er * er + ez * ez);
                amrex::Real const er_over_ez =
                    abs_er / amrex::max(abs_ez, amrex::Real(1.0e-30));
                field_moments.volume += volume;
                field_moments.abs_er_volume_sum += volume * abs_er;
                field_moments.abs_ez_volume_sum += volume * abs_ez;
                field_moments.abs_e_volume_sum += volume * abs_e;
                field_moments.er_over_ez_volume_sum += volume * er_over_ez;
                field_moments.max_abs_er = amrex::max(field_moments.max_abs_er, abs_er);
                field_moments.max_abs_ez = amrex::max(field_moments.max_abs_ez, abs_ez);
                field_moments.max_abs_e = amrex::max(field_moments.max_abs_e, abs_e);
                field_moments.max_er_over_ez =
                    amrex::max(field_moments.max_er_over_ez, er_over_ez);
            }
            for (int iz = iz_lo; iz <= iz_hi; ++iz) {
                for (int ir = ir_lo; ir <= ir_hi; ++ir) {
                    std::size_t const out_index = static_cast<std::size_t>(iz) * nr + ir;
                    field_volume_sum[out_index] += abs_e_kvpm;
                    field_volume[out_index] += amrex::Real(1.0);
                }
            }
        });
    }

    global_vector_sum(electron_weight);
    global_vector_sum(positive_ion_density_volume_sum);
    global_vector_sum(positive_ion_volume);
    global_vector_sum(field_volume_sum);
    global_vector_sum(field_volume);
    particle_moments.macro_count = global_count_sum(particle_moments.macro_count);
    particle_moments.weight = global_real_sum(particle_moments.weight);
    particle_moments.r_sum = global_real_sum(particle_moments.r_sum);
    particle_moments.r2_sum = global_real_sum(particle_moments.r2_sum);
    particle_moments.z_sum = global_real_sum(particle_moments.z_sum);
    particle_moments.z2_sum = global_real_sum(particle_moments.z2_sum);
    particle_moments.kinetic_sum_eV = global_real_sum(particle_moments.kinetic_sum_eV);
    particle_moments.uz_over_u_sum = global_real_sum(particle_moments.uz_over_u_sum);
    particle_moments.radial_over_u_sum =
        global_real_sum(particle_moments.radial_over_u_sum);
    particle_moments.abs_ur_over_abs_uz_sum =
        global_real_sum(particle_moments.abs_ur_over_abs_uz_sum);
    particle_moments.positive_uz_weight =
        global_real_sum(particle_moments.positive_uz_weight);
    particle_moments.negative_uz_weight =
        global_real_sum(particle_moments.negative_uz_weight);
    particle_moments.min_r = global_real_min(particle_moments.min_r);
    particle_moments.max_r = global_real_max(particle_moments.max_r);
    particle_moments.min_z = global_real_min(particle_moments.min_z);
    particle_moments.max_z = global_real_max(particle_moments.max_z);
    if (particle_moments.weight <= amrex::Real(0.0)) {
        particle_moments.min_r = amrex::Real(0.0);
        particle_moments.max_r = amrex::Real(0.0);
        particle_moments.min_z = amrex::Real(0.0);
        particle_moments.max_z = amrex::Real(0.0);
    }
    field_moments.volume = global_real_sum(field_moments.volume);
    field_moments.abs_er_volume_sum =
        global_real_sum(field_moments.abs_er_volume_sum);
    field_moments.abs_ez_volume_sum =
        global_real_sum(field_moments.abs_ez_volume_sum);
    field_moments.abs_e_volume_sum = global_real_sum(field_moments.abs_e_volume_sum);
    field_moments.er_over_ez_volume_sum =
        global_real_sum(field_moments.er_over_ez_volume_sum);
    field_moments.max_abs_er = global_real_max(field_moments.max_abs_er);
    field_moments.max_abs_ez = global_real_max(field_moments.max_abs_ez);
    field_moments.max_abs_e = global_real_max(field_moments.max_abs_e);
    field_moments.max_er_over_ez = global_real_max(field_moments.max_er_over_ez);

    std::vector<amrex::Real> electron_density(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> positive_ion_density(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> abs_e_kvpm(cell_count, amrex::Real(0.0));
    amrex::Real total_energetic_weight = amrex::Real(0.0);
    amrex::Real max_density = amrex::Real(0.0);
    amrex::Real max_positive_ion_density = amrex::Real(0.0);
    amrex::Real min_abs_e = std::numeric_limits<amrex::Real>::infinity();
    amrex::Real max_abs_e = amrex::Real(0.0);
    for (int iz = 0; iz < nz; ++iz) {
        for (int ir = 0; ir < nr; ++ir) {
            std::size_t const index = static_cast<std::size_t>(iz) * nr + ir;
            amrex::Real const bin_volume =
                video_bin_volume_rz(ir, nr, nz, r_min_m, r_max_m, z_min_m, z_max_m);
            if (bin_volume > amrex::Real(0.0)) {
                electron_density[index] = electron_weight[index] / bin_volume;
            }
            if (positive_ion_volume[index] > amrex::Real(0.0)) {
                positive_ion_density[index] =
                    positive_ion_density_volume_sum[index] / positive_ion_volume[index];
            }
            if (field_volume[index] > amrex::Real(0.0)) {
                abs_e_kvpm[index] = field_volume_sum[index] / field_volume[index];
            }
            total_energetic_weight += electron_weight[index];
            max_density = amrex::max(max_density, electron_density[index]);
            max_positive_ion_density =
                amrex::max(max_positive_ion_density, positive_ion_density[index]);
            if (abs_e_kvpm[index] > amrex::Real(0.0)) {
                min_abs_e = amrex::min(min_abs_e, abs_e_kvpm[index]);
                max_abs_e = amrex::max(max_abs_e, abs_e_kvpm[index]);
            }
        }
    }
    if (!std::isfinite(static_cast<double>(min_abs_e))) {
        min_abs_e = amrex::Real(0.0);
    }

    while (m_next_video_frame < m_video_frames.size()
           && m_video_frames[m_next_video_frame].step == step) {
        auto const request = m_video_frames[m_next_video_frame];
        if (!m_video_stream_initialized) {
            create_dir_all(m_video_diag_output_dir);
            if (amrex::ParallelDescriptor::IOProcessor()) {
                {
                    std::ofstream frames(
                        join_path(m_video_diag_output_dir, "video_frames.bin"),
                        std::ios::binary | std::ios::trunc);
                    if (!frames) {
                        amrex::FileOpenFailed(
                            join_path(m_video_diag_output_dir, "video_frames.bin"));
                    }
                }
                {
                    std::ofstream metadata(
                        join_path(m_video_diag_output_dir, "video_frame_metadata.csv"),
                        std::ios::trunc);
                    if (!metadata) {
                        amrex::FileOpenFailed(
                            join_path(m_video_diag_output_dir, "video_frame_metadata.csv"));
                    }
                    metadata
                        << "write_index,capture_index,step,time_s,target_time_s,nr,nz,"
                        << "r_min_m,r_max_m,z_min_m,z_max_m,altitude_msl_at_z0_m,"
                        << "energy_threshold_eV,total_energetic_weight,"
                        << "max_energetic_density_m3,max_positive_ion_density_m3,"
                        << "min_abs_E_kVpm,max_abs_E_kVpm\n";
                }
                {
                    std::ofstream particles(
                        join_path(m_video_diag_output_dir, "particle_moments.csv"),
                        std::ios::trunc);
                    if (!particles) {
                        amrex::FileOpenFailed(
                            join_path(m_video_diag_output_dir, "particle_moments.csv"));
                    }
                    particles
                        << "write_index,capture_index,step,time_s,target_time_s,"
                        << "energetic_macro_count,energetic_weight,"
                        << "mean_r_m,rms_r_m,min_r_m,max_r_m,"
                        << "mean_z_m,rms_z_m,min_z_m,max_z_m,"
                        << "mean_kinetic_energy_eV,mean_uz_over_u,"
                        << "mean_radial_u_over_u,mean_abs_radial_over_abs_z,"
                        << "fraction_uz_positive,fraction_uz_negative\n";
                }
                {
                    std::ofstream fields(
                        join_path(m_video_diag_output_dir, "field_direction_moments.csv"),
                        std::ios::trunc);
                    if (!fields) {
                        amrex::FileOpenFailed(
                            join_path(m_video_diag_output_dir, "field_direction_moments.csv"));
                    }
                    fields
                        << "write_index,capture_index,step,time_s,target_time_s,"
                        << "active_z_min_m,active_z_max_m,volume_m3,"
                        << "mean_abs_Er_kVpm,mean_abs_Ez_kVpm,mean_abs_E_kVpm,"
                        << "mean_abs_Er_over_abs_Ez,max_abs_Er_kVpm,"
                        << "max_abs_Ez_kVpm,max_abs_E_kVpm,max_abs_Er_over_abs_Ez,"
                        << "max_abs_E_over_E0_peak\n";
                }
                {
                    std::ofstream summary(
                        join_path(m_video_diag_output_dir, "video_capture_metadata.json"),
                        std::ios::trunc);
                    if (!summary) {
                        amrex::FileOpenFailed(
                            join_path(m_video_diag_output_dir, "video_capture_metadata.json"));
                    }
                    summary << std::setprecision(17)
                            << "{\n"
                            << "  \"format\": \"rrea_video_frames_binary_v2\",\n"
                            << "  \"array_order\": \"z_major_r_minor\",\n"
                            << "  \"arrays_per_frame\": [\"n_energetic_e_ge_threshold_m3\", \"n_positive_ion_m3\", \"abs_E_kVpm\"],\n"
                            << "  \"real_size_bytes\": " << sizeof(amrex::Real) << ",\n"
                            << "  \"nr\": " << nr << ",\n"
                            << "  \"nz\": " << nz << ",\n"
                            << "  \"r_min_m\": " << r_min_m << ",\n"
                            << "  \"r_max_m\": " << r_max_m << ",\n"
                            << "  \"z_min_m\": " << z_min_m << ",\n"
                            << "  \"z_max_m\": " << z_max_m << ",\n"
                            << "  \"altitude_msl_at_z0_m\": " << m_profile_altitude_msl_at_z0_m << ",\n"
                            << "  \"energy_threshold_eV\": " << m_video_diag_energy_threshold_eV << ",\n"
                            << "  \"density_profile_path\": \""
                            << json_escape(m_density_profile_path) << "\",\n"
                            << "  \"transport_density_profile_enabled\": "
                            << (m_transport_density_profile_enabled ? 1 : 0) << ",\n"
                            << "  \"transport_density_ratio\": "
                            << m_transport_density_ratio << ",\n"
                            << "  \"ion_drift_enable\": "
                            << (m_advance_config.fluid.ion_drift_enable ? 1 : 0) << ",\n"
                            << "  \"ion_mobility_model_input\": \""
                            << json_escape(m_ion_mobility_model) << "\",\n"
                            << "  \"cxx_low_energy_mobility_model_effective\": \""
                            << json_escape(m_advance_config.fluid.ion_mobility_model)
                            << "\",\n"
                            << "  \"positive_ion_mobility_m2_per_vs\": "
                            << m_advance_config.fluid.positive_ion_mobility_m2_per_vs << ",\n"
                            << "  \"negative_ion_mobility_m2_per_vs\": "
                            << m_advance_config.fluid.negative_ion_mobility_m2_per_vs << ",\n"
                            << "  \"positive_ion_reduced_mobility_stp_m2_per_vs\": "
                            << m_positive_ion_reduced_mobility_stp_m2_per_vs << ",\n"
                            << "  \"negative_ion_reduced_mobility_stp_m2_per_vs\": "
                            << m_negative_ion_reduced_mobility_stp_m2_per_vs << ",\n"
                            << "  \"ion_mobility_density_ratio_floor\": "
                            << m_ion_mobility_density_ratio_floor << ",\n"
                            << "  \"ion_drift_cfl\": "
                            << m_advance_config.fluid.ion_drift_cfl << ",\n"
                            << "  \"frame_schedule_file\": \""
                            << json_escape(m_video_diag_frame_schedule_path) << "\",\n"
                             << "  \"cloud_current_closure\": "
                             << (m_cloud_current_closure ? 1 : 0) << ",\n"
                             << "  \"cloud_current_closure_mode\": \""
                             << json_escape(m_cloud_current_closure_mode) << "\",\n"
                             << "  \"cloud_current_smooth_passes\": "
                             << m_cloud_current_smooth_passes << ",\n"
                             << "  \"cloud_current_min_carrier_volume_fraction\": "
                             << m_cloud_current_min_carrier_volume_fraction << ",\n"
                            << "  \"case_id\": \"" << json_escape(m_case_id) << "\"\n"
                            << "}\n";
                }
            }
            m_video_stream_initialized = true;
        }

        if (amrex::ParallelDescriptor::IOProcessor()) {
            {
                std::ofstream frames(
                    join_path(m_video_diag_output_dir, "video_frames.bin"),
                    std::ios::binary | std::ios::app);
                if (!frames) {
                    amrex::FileOpenFailed(join_path(m_video_diag_output_dir, "video_frames.bin"));
                }
                frames.write(
                    reinterpret_cast<char const*>(electron_density.data()),
                    static_cast<std::streamsize>(
                        electron_density.size() * sizeof(amrex::Real)));
                frames.write(
                    reinterpret_cast<char const*>(positive_ion_density.data()),
                    static_cast<std::streamsize>(
                        positive_ion_density.size() * sizeof(amrex::Real)));
                frames.write(
                    reinterpret_cast<char const*>(abs_e_kvpm.data()),
                    static_cast<std::streamsize>(
                        abs_e_kvpm.size() * sizeof(amrex::Real)));
            }
            {
                std::ofstream metadata(
                    join_path(m_video_diag_output_dir, "video_frame_metadata.csv"),
                    std::ios::app);
                if (!metadata) {
                    amrex::FileOpenFailed(
                        join_path(m_video_diag_output_dir, "video_frame_metadata.csv"));
                }
                metadata << std::setprecision(17)
                         << m_video_frame_write_count << ","
                         << request.capture_index << ","
                         << step << ","
                         << time_s << ","
                         << request.target_time_s << ","
                         << nr << ","
                         << nz << ","
                         << r_min_m << ","
                         << r_max_m << ","
                         << z_min_m << ","
                         << z_max_m << ","
                         << m_profile_altitude_msl_at_z0_m << ","
                         << m_video_diag_energy_threshold_eV << ","
                         << total_energetic_weight << ","
                         << max_density << ","
                         << max_positive_ion_density << ","
                         << min_abs_e << ","
                         << max_abs_e << "\n";
            }
            {
                amrex::Real const inv_weight =
                    particle_moments.weight > amrex::Real(0.0)
                    ? amrex::Real(1.0) / particle_moments.weight
                    : amrex::Real(0.0);
                amrex::Real const mean_r = particle_moments.r_sum * inv_weight;
                amrex::Real const mean_z = particle_moments.z_sum * inv_weight;
                amrex::Real const rms_r =
                    particle_moments.weight > amrex::Real(0.0)
                    ? std::sqrt(amrex::max(
                        particle_moments.r2_sum * inv_weight,
                        amrex::Real(0.0)))
                    : amrex::Real(0.0);
                amrex::Real const rms_z =
                    particle_moments.weight > amrex::Real(0.0)
                    ? std::sqrt(amrex::max(
                        particle_moments.z2_sum * inv_weight,
                        amrex::Real(0.0)))
                    : amrex::Real(0.0);
                std::ofstream particles(
                    join_path(m_video_diag_output_dir, "particle_moments.csv"),
                    std::ios::app);
                if (!particles) {
                    amrex::FileOpenFailed(
                        join_path(m_video_diag_output_dir, "particle_moments.csv"));
                }
                particles << std::setprecision(17)
                          << m_video_frame_write_count << ","
                          << request.capture_index << ","
                          << step << ","
                          << time_s << ","
                          << request.target_time_s << ","
                          << particle_moments.macro_count << ","
                          << particle_moments.weight << ","
                          << mean_r << ","
                          << rms_r << ","
                          << particle_moments.min_r << ","
                          << particle_moments.max_r << ","
                          << mean_z << ","
                          << rms_z << ","
                          << particle_moments.min_z << ","
                          << particle_moments.max_z << ","
                          << particle_moments.kinetic_sum_eV * inv_weight << ","
                          << particle_moments.uz_over_u_sum * inv_weight << ","
                          << particle_moments.radial_over_u_sum * inv_weight << ","
                          << particle_moments.abs_ur_over_abs_uz_sum * inv_weight << ","
                          << particle_moments.positive_uz_weight * inv_weight << ","
                          << particle_moments.negative_uz_weight * inv_weight << "\n";
            }
            {
                amrex::Real const inv_volume =
                    field_moments.volume > amrex::Real(0.0)
                    ? amrex::Real(1.0) / field_moments.volume
                    : amrex::Real(0.0);
                amrex::Real const e0_peak =
                    std::abs(m_advance_config.field_initializer.ez_acceleration_v_per_m);
                std::ofstream fields(
                    join_path(m_video_diag_output_dir, "field_direction_moments.csv"),
                    std::ios::app);
                if (!fields) {
                    amrex::FileOpenFailed(
                        join_path(m_video_diag_output_dir, "field_direction_moments.csv"));
                }
                fields << std::setprecision(17)
                       << m_video_frame_write_count << ","
                       << request.capture_index << ","
                       << step << ","
                       << time_s << ","
                       << request.target_time_s << ","
                       << active_z_min << ","
                       << active_z_max << ","
                       << field_moments.volume << ","
                       << field_moments.abs_er_volume_sum * inv_volume / amrex::Real(1000.0) << ","
                       << field_moments.abs_ez_volume_sum * inv_volume / amrex::Real(1000.0) << ","
                       << field_moments.abs_e_volume_sum * inv_volume / amrex::Real(1000.0) << ","
                       << field_moments.er_over_ez_volume_sum * inv_volume << ","
                       << field_moments.max_abs_er / amrex::Real(1000.0) << ","
                       << field_moments.max_abs_ez / amrex::Real(1000.0) << ","
                       << field_moments.max_abs_e / amrex::Real(1000.0) << ","
                       << field_moments.max_er_over_ez << ","
                       << (e0_peak > amrex::Real(0.0)
                           ? field_moments.max_abs_e / e0_peak
                           : amrex::Real(0.0))
                       << "\n";
            }
        }
        ++m_video_frame_write_count;
        ++m_next_video_frame;
    }
}

void RreaWarpXCoupling::MaybeWriteFluidContinuationExport(
    int step,
    amrex::Real time_s)
{
    if (!m_fluid_continuation_export_enable || m_fluid_continuation_export_written) {
        return;
    }
    if (!m_initialized || !m_advance || m_level_bindings.empty()) {
        return;
    }
    amrex::Real const half_dt =
        m_last_dt_s > amrex::Real(0.0) ? amrex::Real(0.5) * m_last_dt_s : amrex::Real(0.0);
    if (time_s + half_dt < m_fluid_continuation_export_time_s) {
        return;
    }
    if (m_advance->FinestLevel() != 0 || m_level_bindings.size() != 1) {
        amrex::Abort(
            "rrea.fluid_continuation_export currently supports amr.max_level=0 only");
    }

    auto const& binding = m_level_bindings[0];
    auto const& fluid = m_advance->Fluid(0);
    auto const& ne_mf = fluid.LowElectronDensity();
    auto const& npos_mf = fluid.PositiveIonDensity();
    auto const& nneg_mf = fluid.NegativeIonDensity();
    auto const& rho_fluid_mf = fluid.FluidChargeDensity();
    auto const& sigma_mf = fluid.Conductivity();
    auto const& tau_mf = fluid.MaxwellTime();
    auto const& er_mf = *binding.efield_x;
    auto const& ez_mf = *binding.efield_z;
    auto const& phi_mf = *binding.phi;

    if (!same_layout(ne_mf, npos_mf) || !same_layout(ne_mf, nneg_mf)
        || !same_layout(ne_mf, rho_fluid_mf) || !same_layout(ne_mf, sigma_mf)
        || !same_layout(ne_mf, tau_mf)) {
        amrex::Abort(
            "rrea.fluid_continuation_export requires cell-centered compatible "
            "low-energy fluid layouts");
    }

    auto const domain = binding.geom.Domain();
    int const i_lo = domain.smallEnd(0);
    int const i_hi = domain.bigEnd(0);
#if (AMREX_SPACEDIM >= 2)
    int const j_lo = domain.smallEnd(1);
    int const j_hi = domain.bigEnd(1);
#else
    int const j_lo = 0;
    int const j_hi = 0;
#endif
    int const nr = i_hi - i_lo + 1;
    int const nz = j_hi - j_lo + 1;
    if (nr <= 0 || nz <= 0) {
        amrex::Abort("rrea.fluid_continuation_export found an empty level-0 domain");
    }
    std::size_t const cell_count =
        static_cast<std::size_t>(nr) * static_cast<std::size_t>(nz);
    constexpr int array_count = 9;
    std::array<std::vector<amrex::Real>, array_count> arrays;
    for (auto& values : arrays) {
        values.assign(cell_count, amrex::Real(0.0));
    }

    copy_multifab_to_dense_domain(ne_mf, binding.geom, arrays[0], i_lo, j_lo, nr, nz);
    copy_multifab_to_dense_domain(npos_mf, binding.geom, arrays[1], i_lo, j_lo, nr, nz);
    copy_multifab_to_dense_domain(nneg_mf, binding.geom, arrays[2], i_lo, j_lo, nr, nz);
    copy_multifab_to_dense_domain(rho_fluid_mf, binding.geom, arrays[3], i_lo, j_lo, nr, nz);
    copy_multifab_to_dense_domain(sigma_mf, binding.geom, arrays[4], i_lo, j_lo, nr, nz);
    copy_multifab_to_dense_domain(tau_mf, binding.geom, arrays[5], i_lo, j_lo, nr, nz);
    copy_multifab_to_dense_domain(er_mf, binding.geom, arrays[6], i_lo, j_lo, nr, nz);
    copy_multifab_to_dense_domain(ez_mf, binding.geom, arrays[7], i_lo, j_lo, nr, nz);
    copy_multifab_to_dense_domain(phi_mf, binding.geom, arrays[8], i_lo, j_lo, nr, nz);
    for (auto& values : arrays) {
        global_vector_sum(values);
    }

    auto const dx = binding.geom.CellSizeArray();
    auto const prob_lo = binding.geom.ProbLoArray();
    auto const prob_hi = binding.geom.ProbHiArray();
    amrex::Real total_ne = amrex::Real(0.0);
    amrex::Real total_npos = amrex::Real(0.0);
    amrex::Real total_nneg = amrex::Real(0.0);
    amrex::Real total_rho = amrex::Real(0.0);
    amrex::Real max_sigma = amrex::Real(0.0);
    amrex::Real max_abs_e = amrex::Real(0.0);
    amrex::Real mean_abs_e = amrex::Real(0.0);
    amrex::Real total_volume = amrex::Real(0.0);
    for (int iz = 0; iz < nz; ++iz) {
        for (int ir = 0; ir < nr; ++ir) {
            std::size_t const index =
                static_cast<std::size_t>(iz) * static_cast<std::size_t>(nr)
                + static_cast<std::size_t>(ir);
            int const i = i_lo + ir;
            int const j = j_lo + iz;
            amrex::Real const volume = cell_volume_rz(binding.geom, i, j);
            amrex::Real const er = arrays[6][index];
            amrex::Real const ez = arrays[7][index];
            amrex::Real const abs_e = std::sqrt(er * er + ez * ez);
            total_ne += arrays[0][index] * volume;
            total_npos += arrays[1][index] * volume;
            total_nneg += arrays[2][index] * volume;
            total_rho += arrays[3][index] * volume;
            max_sigma = amrex::max(max_sigma, arrays[4][index]);
            max_abs_e = amrex::max(max_abs_e, abs_e);
            mean_abs_e += abs_e * volume;
            total_volume += volume;
        }
    }
    if (total_volume > amrex::Real(0.0)) {
        mean_abs_e /= total_volume;
    }

    create_dir_all(m_fluid_continuation_export_dir);
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::string const state_path =
            join_path(m_fluid_continuation_export_dir, "fluid_continuation_state.bin");
        {
            std::ofstream state(state_path, std::ios::binary | std::ios::trunc);
            if (!state) {
                amrex::FileOpenFailed(state_path);
            }
            for (auto const& values : arrays) {
                state.write(
                    reinterpret_cast<char const*>(values.data()),
                    static_cast<std::streamsize>(
                        values.size() * sizeof(amrex::Real)));
            }
        }
        std::string const metadata_path =
            join_path(m_fluid_continuation_export_dir, "fluid_continuation_state.json");
        {
            std::ofstream metadata(metadata_path, std::ios::trunc);
            if (!metadata) {
                amrex::FileOpenFailed(metadata_path);
            }
            metadata << std::setprecision(17)
                     << "{\n"
                     << "  \"format\": \"rrea_full_amrex_fluid_continuation_state_v1\",\n"
                     << "  \"handoff_source\": \"full_amrex_state\",\n"
                     << "  \"array_order\": \"z_major_r_minor\",\n"
                     << "  \"arrays\": [\"ne_low_m3\", \"n_positive_ion_m3\", "
                     << "\"n_negative_ion_m3\", \"rho_fluid_C_m3\", \"sigma_S_m\", "
                     << "\"tau_m_s\", \"Er_V_m\", \"Ez_V_m\", \"phi_V\"],\n"
                     << "  \"real_size_bytes\": " << sizeof(amrex::Real) << ",\n"
                     << "  \"nr\": " << nr << ",\n"
                     << "  \"nz\": " << nz << ",\n"
                     << "  \"r_min_m\": " << prob_lo[0] << ",\n"
                     << "  \"r_max_m\": " << prob_hi[0] << ",\n"
#if (AMREX_SPACEDIM >= 2)
                     << "  \"z_min_m\": " << prob_lo[1] << ",\n"
                     << "  \"z_max_m\": " << prob_hi[1] << ",\n"
#else
                     << "  \"z_min_m\": 0,\n"
                     << "  \"z_max_m\": 1,\n"
#endif
                     << "  \"dr_m\": " << dx[0] << ",\n"
#if (AMREX_SPACEDIM >= 2)
                     << "  \"dz_m\": " << dx[1] << ",\n"
#else
                     << "  \"dz_m\": 1,\n"
#endif
                     << "  \"step\": " << step << ",\n"
                     << "  \"time_s\": " << time_s << ",\n"
                     << "  \"requested_export_time_s\": "
                     << m_fluid_continuation_export_time_s << ",\n"
                     << "  \"altitude_msl_at_z0_m\": "
                     << m_profile_altitude_msl_at_z0_m << ",\n"
                     << "  \"case_id\": \"" << json_escape(m_case_id) << "\",\n"
                     << "  \"initial_field_mode\": \"" << json_escape(m_initial_field_mode) << "\",\n"
                     << "  \"field_profile_path\": \"" << json_escape(m_field_profile_path) << "\",\n"
                     << "  \"density_profile_path\": \"" << json_escape(m_density_profile_path) << "\",\n"
                     << "  \"transport_density_profile_enabled\": "
                     << (m_transport_density_profile_enabled ? 1 : 0) << ",\n"
                     << "  \"transport_density_ratio\": " << m_transport_density_ratio << ",\n"
                     << "  \"profile_e0_peak_v_per_m\": "
                     << std::abs(m_advance_config.field_initializer.ez_acceleration_v_per_m) << ",\n"
                     << "  \"interaction_table_manifest_path\": \""
                     << json_escape(m_interaction_table_manifest_path) << "\",\n"
                     << "  \"interaction_table_manifest_sha256\": \""
                     << json_escape(m_interaction_tables.ManifestSha256()) << "\",\n"
                     << "  \"seed_schedule_path\": \"" << json_escape(m_seed_schedule_path) << "\",\n"
                     << "  \"seed_schedule_sha256\": \"" << json_escape(m_seed_schedule.Sha256()) << "\",\n"
                     << "  \"fluid_attachment_model\": \""
                     << json_escape(m_advance_config.fluid.attachment_model) << "\",\n"
                     << "  \"attachment_frequency_s\": "
                     << m_advance_config.fluid.attachment_frequency_s << ",\n"
                     << "  \"attachment_nu2_stp_s\": "
                     << m_advance_config.fluid.attachment_nu2_stp_s << ",\n"
                     << "  \"attachment_nu3_stp_s\": "
                     << m_advance_config.fluid.attachment_nu3_stp_s << ",\n"
                     << "  \"electron_mobility_model\": \""
                     << json_escape(m_advance_config.fluid.electron_mobility_model) << "\",\n"
                     << "  \"electron_reduced_mobility_stp_m2_per_vs\": "
                     << m_advance_config.fluid.electron_reduced_mobility_stp_m2_per_vs << ",\n"
                     << "  \"ion_drift_enable\": "
                     << (m_advance_config.fluid.ion_drift_enable ? 1 : 0) << ",\n"
                     << "  \"ion_mobility_model_input\": \""
                     << json_escape(m_ion_mobility_model) << "\",\n"
                     << "  \"cxx_low_energy_mobility_model_effective\": \""
                     << json_escape(m_advance_config.fluid.ion_mobility_model)
                     << "\",\n"
                     << "  \"positive_ion_mobility_m2_per_vs\": "
                     << m_advance_config.fluid.positive_ion_mobility_m2_per_vs << ",\n"
                     << "  \"negative_ion_mobility_m2_per_vs\": "
                     << m_advance_config.fluid.negative_ion_mobility_m2_per_vs << ",\n"
                     << "  \"positive_ion_reduced_mobility_stp_m2_per_vs\": "
                     << m_positive_ion_reduced_mobility_stp_m2_per_vs << ",\n"
                     << "  \"negative_ion_reduced_mobility_stp_m2_per_vs\": "
                     << m_negative_ion_reduced_mobility_stp_m2_per_vs << ",\n"
                     << "  \"ion_mobility_density_ratio_floor\": "
                     << m_ion_mobility_density_ratio_floor << ",\n"
                     << "  \"ion_drift_cfl\": "
                     << m_advance_config.fluid.ion_drift_cfl << ",\n"
                     << "  \"total_low_electrons\": " << total_ne << ",\n"
                     << "  \"total_positive_ions\": " << total_npos << ",\n"
                     << "  \"total_negative_ions\": " << total_nneg << ",\n"
                     << "  \"total_fluid_charge_C\": " << total_rho << ",\n"
                     << "  \"max_sigma_S_m\": " << max_sigma << ",\n"
                     << "  \"mean_abs_E_V_m\": " << mean_abs_e << ",\n"
                     << "  \"max_abs_E_V_m\": " << max_abs_e << "\n"
                     << "}\n";
        }
        amrex::Print() << "RREA wrote full AMReX fluid continuation handoff to "
                       << m_fluid_continuation_export_dir
                       << " at step=" << step
                       << ", time_s=" << time_s
                       << "\n";
    }
    m_fluid_continuation_export_written = true;
}

void RreaWarpXCoupling::AppendReducedDiagnostics(
    std::string const& dir,
    int step,
    amrex::Real time_s) const
{
    if (!m_initialized || !m_advance || !m_events) {
        return;
    }
    auto const& fluid = m_advance->Fluid(0);
    auto const& geom0 = m_level_bindings[0].geom;
    amrex::Real const total_ne_low = sum_field(fluid.LowElectronDensity());
    amrex::Real const total_n_pos = sum_field(fluid.PositiveIonDensity());
    amrex::Real const total_n_neg = sum_field(fluid.NegativeIonDensity());
    amrex::Real const total_rho_fluid = sum_field(fluid.FluidChargeDensity());
    amrex::Real const n_low_e_real =
        volume_integral_rz(fluid.LowElectronDensity(), geom0);
    amrex::Real const n_pos_real =
        volume_integral_rz(fluid.PositiveIonDensity(), geom0);
    amrex::Real const n_neg_real =
        volume_integral_rz(fluid.NegativeIonDensity(), geom0);
    amrex::Real const rho_fluid_c =
        volume_integral_rz(fluid.FluidChargeDensity(), geom0);
    amrex::Real const n_kinetic_e_real = species_weight(m_seed_species_name);
    amrex::Real const n_kinetic_e_ge_1mev_real =
        electron_species_weight_above_energy(m_seed_species_name, amrex::Real(1.0e6));
    amrex::Real const n_photon_real = species_weight(m_photon_species_name);
    amrex::Real const n_positron_real = species_weight(m_positron_species_name);
    amrex::Real const n_inst_e_real = n_kinetic_e_real + n_low_e_real;
    std::uint64_t const global_kinetic_secondary_electron_count =
        global_count_sum(m_kinetic_secondary_electron_count);
    std::uint64_t const global_photon_created_count =
        global_count_sum(m_photon_created_count);
    std::uint64_t const global_photon_interaction_count =
        global_count_sum(m_photon_interaction_count);
    std::uint64_t const global_electron_brems_photon_count =
        global_count_sum(m_electron_brems_photon_count);
    std::uint64_t const global_total_brems_photon_count =
        global_count_sum(m_total_brems_photon_count);
    std::uint64_t const global_positron_created_count =
        global_count_sum(m_positron_created_count);
    std::uint64_t const global_compton_interaction_count =
        global_count_sum(m_compton_interaction_count);
    std::uint64_t const global_photoelectric_interaction_count =
        global_count_sum(m_photoelectric_interaction_count);
    std::uint64_t const global_pair_production_count =
        global_count_sum(m_pair_production_count);
    std::uint64_t const global_pair_nuclear_count =
        global_count_sum(m_pair_nuclear_count);
    std::uint64_t const global_pair_triplet_count =
        global_count_sum(m_pair_triplet_count);
    std::uint64_t const global_positron_thermalized_count =
        global_count_sum(m_positron_thermalized_count);
    std::uint64_t const global_positron_bhabha_event_count =
        global_count_sum(m_positron_bhabha_event_count);
    std::uint64_t const global_positron_brems_event_count =
        global_count_sum(m_positron_brems_event_count);
    std::uint64_t const global_positron_annihilation_count =
        global_count_sum(m_positron_annihilation_count);
    std::uint64_t const global_positron_annihilation_at_rest_count =
        global_count_sum(m_positron_annihilation_at_rest_count);
    std::uint64_t const global_positron_annihilation_in_flight_count =
        global_count_sum(m_positron_annihilation_in_flight_count);
    std::uint64_t const global_thinned_particle_count =
        global_count_sum(m_thinned_particle_count);
    std::uint64_t const global_split_particle_count =
        global_count_sum(m_split_particle_count);
    amrex::Real const global_kinetic_secondary_weight =
        global_real_sum(m_kinetic_secondary_weight);
    amrex::Real const global_photon_created_weight =
        global_real_sum(m_photon_created_weight);
    amrex::Real const global_photon_interaction_weight =
        global_real_sum(m_photon_interaction_weight);
    amrex::Real const global_electron_brems_photon_weight =
        global_real_sum(m_electron_brems_photon_weight);
    amrex::Real const global_electron_brems_photon_energy_eV =
        global_real_sum(m_electron_brems_photon_energy_eV);
    amrex::Real const global_total_brems_photon_weight =
        global_real_sum(m_total_brems_photon_weight);
    amrex::Real const global_total_brems_photon_energy_eV =
        global_real_sum(m_total_brems_photon_energy_eV);
    amrex::Real const global_transport_ionization_weight =
        global_real_sum(m_transport_ionization_weight);
    amrex::Real const global_transport_low_secondary_weight =
        global_real_sum(m_transport_low_secondary_weight);
    amrex::Real const global_transport_kinetic_secondary_weight =
        global_real_sum(m_transport_kinetic_secondary_weight);
    amrex::Real const global_transport_energy_loss_eV =
        global_real_sum(m_transport_energy_loss_eV);
    amrex::Real const global_transport_photon_energy_eV =
        global_real_sum(m_transport_photon_energy_eV);
    amrex::Real const global_positron_created_weight =
        global_real_sum(m_positron_created_weight);
    amrex::Real const global_compton_interaction_weight =
        global_real_sum(m_compton_interaction_weight);
    amrex::Real const global_photoelectric_interaction_weight =
        global_real_sum(m_photoelectric_interaction_weight);
    amrex::Real const global_pair_production_weight =
        global_real_sum(m_pair_production_weight);
    amrex::Real const global_pair_nuclear_weight =
        global_real_sum(m_pair_nuclear_weight);
    amrex::Real const global_pair_triplet_weight =
        global_real_sum(m_pair_triplet_weight);
    amrex::Real const global_pair_recoil_electron_energy_eV =
        global_real_sum(m_pair_recoil_electron_energy_eV);
    amrex::Real const global_pair_local_deposit_energy_eV =
        global_real_sum(m_pair_local_deposit_energy_eV);
    amrex::Real const global_photon_seeded_electron_weight =
        global_real_sum(m_photon_seeded_electron_weight);
    amrex::Real const global_photon_seeded_positron_weight =
        global_real_sum(m_photon_seeded_positron_weight);
    amrex::Real const global_photon_seeded_kinetic_electron_weight =
        global_real_sum(m_photon_seeded_kinetic_electron_weight);
    amrex::Real const global_photon_seeded_low_electron_weight =
        global_real_sum(m_photon_seeded_low_electron_weight);
    amrex::Real const global_photon_seeded_kinetic_positron_weight =
        global_real_sum(m_photon_seeded_kinetic_positron_weight);
    amrex::Real const global_photon_seeded_below_cutoff_positron_weight =
        global_real_sum(m_photon_seeded_below_cutoff_positron_weight);
    amrex::Real const global_compton_kinetic_electron_weight =
        global_real_sum(m_compton_kinetic_electron_weight);
    amrex::Real const global_compton_low_electron_weight =
        global_real_sum(m_compton_low_electron_weight);
    amrex::Real const global_photoelectric_kinetic_electron_weight =
        global_real_sum(m_photoelectric_kinetic_electron_weight);
    amrex::Real const global_photoelectric_low_electron_weight =
        global_real_sum(m_photoelectric_low_electron_weight);
    amrex::Real const global_pair_kinetic_electron_weight =
        global_real_sum(m_pair_kinetic_electron_weight);
    amrex::Real const global_pair_low_electron_weight =
        global_real_sum(m_pair_low_electron_weight);
    amrex::Real const global_pair_kinetic_positron_weight =
        global_real_sum(m_pair_kinetic_positron_weight);
    amrex::Real const global_pair_below_cutoff_positron_weight =
        global_real_sum(m_pair_below_cutoff_positron_weight);
    amrex::Real const global_pair_triplet_recoil_kinetic_electron_weight =
        global_real_sum(m_pair_triplet_recoil_kinetic_electron_weight);
    amrex::Real const global_pair_triplet_recoil_low_electron_weight =
        global_real_sum(m_pair_triplet_recoil_low_electron_weight);
    amrex::Real const global_photon_absorbed_energy_eV =
        global_real_sum(m_photon_absorbed_energy_eV);
    amrex::Real const global_positron_transport_energy_loss_eV =
        global_real_sum(m_positron_transport_energy_loss_eV);
    amrex::Real const global_positron_bhabha_event_weight =
        global_real_sum(m_positron_bhabha_event_weight);
    amrex::Real const global_positron_bhabha_secondary_energy_eV =
        global_real_sum(m_positron_bhabha_secondary_energy_eV);
    amrex::Real const global_positron_bhabha_kinetic_secondary_weight =
        global_real_sum(m_positron_bhabha_kinetic_secondary_weight);
    amrex::Real const global_positron_brems_event_weight =
        global_real_sum(m_positron_brems_event_weight);
    amrex::Real const global_positron_brems_photon_energy_eV =
        global_real_sum(m_positron_brems_photon_energy_eV);
    amrex::Real const global_positron_annihilation_weight =
        global_real_sum(m_positron_annihilation_weight);
    amrex::Real const global_positron_annihilation_photon_energy_eV =
        global_real_sum(m_positron_annihilation_photon_energy_eV);
    amrex::Real const global_positron_annihilation_local_deposit_eV =
        global_real_sum(m_positron_annihilation_local_deposit_eV);
    amrex::Real const global_thinning_weight_delta =
        global_real_sum(m_thinning_weight_delta);
    amrex::Real const global_thinning_energy_delta_eV =
        global_real_sum(m_thinning_energy_delta_eV);
    amrex::Real const global_max_transport_hard_moller_tau =
        global_real_max(m_max_transport_hard_moller_tau);
    amrex::Real const global_max_transport_brems_tau =
        global_real_max(m_max_transport_brems_tau);
    amrex::Real const global_max_transport_photon_tau =
        global_real_max(m_max_transport_photon_tau);
    amrex::Real const global_max_transport_positron_tau =
        global_real_max(m_max_transport_positron_tau);
    amrex::Real const global_max_transport_optical_depth = amrex::max(
        amrex::max(global_max_transport_hard_moller_tau, global_max_transport_brems_tau),
        amrex::max(global_max_transport_photon_tau, global_max_transport_positron_tau));
    amrex::Real const global_max_transport_electron_energy_eV =
        global_real_max(m_max_transport_electron_energy_eV);
    amrex::Real const global_max_transport_photon_energy_seen_eV =
        global_real_max(m_max_transport_photon_energy_seen_eV);
    amrex::Real const global_max_transport_positron_energy_eV =
        global_real_max(m_max_transport_positron_energy_eV);
    amrex::Real const global_max_transport_table_energy_guard_fraction =
        global_real_max(m_max_transport_table_energy_guard_fraction);
    std::uint64_t const global_max_transport_subcycles =
        static_cast<std::uint64_t>(
            global_real_max(static_cast<amrex::Real>(m_max_transport_subcycles)));
    std::uint64_t const global_transport_optical_depth_violation_count =
        global_count_sum(m_transport_optical_depth_violation_count);
    std::uint64_t const global_strict_transport_abort_count =
        global_count_sum(m_strict_transport_abort_count);
    std::uint64_t const global_hard_moller_event_count =
        global_count_sum(m_hard_moller_event_count);
    amrex::Real const n_cumulative_e_created =
        m_injected_physical_weight
        + global_transport_low_secondary_weight
        + global_transport_kinetic_secondary_weight;
    amrex::Real const global_hard_moller_event_weight =
        global_real_sum(m_hard_moller_event_weight);
    amrex::Real const global_direct_hard_moller_electron_weight =
        global_real_sum(m_direct_hard_moller_electron_weight);
    amrex::Real const global_hard_moller_expected_event_weight =
        global_real_sum(m_hard_moller_expected_event_weight);
    amrex::Real const global_hard_moller_secondary_energy_weighted_sum_eV =
        global_real_sum(m_hard_moller_secondary_energy_weighted_sum_eV);
    amrex::Real const global_hard_moller_secondary_energy_weight_sum =
        global_real_sum(m_hard_moller_secondary_energy_weight_sum);
    amrex::Real const global_hard_moller_secondary_energy_max_eV =
        global_real_max(m_hard_moller_secondary_energy_max_eV);
    amrex::Real const global_parent_drag_loss_eV =
        global_real_sum(m_parent_drag_loss_eV);
    amrex::Real const global_ion_pair_source_loss_eV =
        global_real_sum(m_ion_pair_source_loss_eV);
    amrex::Real const global_restricted_collision_loss_eV =
        global_real_sum(m_restricted_collision_loss_eV);
    amrex::Real const global_explicit_hard_moller_energy_loss_eV =
        global_real_sum(m_explicit_hard_moller_energy_loss_eV);
    amrex::Real const global_hard_moller_secondary_energy_mean_eV =
        global_hard_moller_secondary_energy_weight_sum > amrex::Real(0.0)
        ? global_hard_moller_secondary_energy_weighted_sum_eV
            / global_hard_moller_secondary_energy_weight_sum
        : amrex::Real(0.0);
    amrex::Real const max_ne_low = max_field(fluid.LowElectronDensity());
    amrex::Real const max_sigma = max_field(fluid.Conductivity());
    amrex::Real const min_tau_m = min_field(fluid.MaxwellTime());
    amrex::Real const e0_abs =
        std::abs(m_advance_config.field_initializer.ez_acceleration_v_per_m);
    auto const field_metrics = acceleration_field_metrics_rz(
        *m_level_bindings[0].efield_z,
        geom0,
        e0_abs,
        amrex::Real(0.0),
        m_advance_config.field_initializer.acceleration_z_max_m);
    static constexpr std::array<amrex::Real, 5> channel_radii_m = {
        amrex::Real(42.0),
        amrex::Real(50.0),
        amrex::Real(100.0),
        amrex::Real(200.0),
        amrex::Real(1200.0)};
    static constexpr std::array<char const*, 5> channel_labels = {
        "r42m",
        "r50m",
        "r100m",
        "r200m",
        "r1200m"};
    std::array<AccelerationFieldMetrics, channel_radii_m.size()> channel_field_metrics;
    std::array<WeightedFieldMetric, channel_radii_m.size()> sigma_weighted_field_metrics;
    std::array<WeightedFieldMetric, channel_radii_m.size()> ne_weighted_field_metrics;
    std::array<TauVolumeMetrics, channel_radii_m.size()> tau_metrics;
    std::array<OhmicDischargeMetrics, channel_radii_m.size()> ohmic_metrics;
    std::array<amrex::Real, channel_radii_m.size()> actual_abs_e_decay_v_m_s;
    actual_abs_e_decay_v_m_s.fill(std::numeric_limits<amrex::Real>::quiet_NaN());
    std::vector<std::pair<std::string, amrex::Real>> extra_metrics;
    extra_metrics.reserve(320);
    for (std::size_t index = 0; index < channel_radii_m.size(); ++index) {
        amrex::Real const radius = channel_radii_m[index];
        char const* label = channel_labels[index];
        channel_field_metrics[index] = acceleration_field_metrics_rz(
            *m_level_bindings[0].efield_z,
            geom0,
            e0_abs,
            amrex::Real(0.0),
            m_advance_config.field_initializer.acceleration_z_max_m,
            radius);
        sigma_weighted_field_metrics[index] = weighted_field_fraction_rz(
            *m_level_bindings[0].efield_z,
            fluid.Conductivity(),
            geom0,
            e0_abs,
            amrex::Real(0.0),
            m_advance_config.field_initializer.acceleration_z_max_m,
            radius);
        ne_weighted_field_metrics[index] = weighted_field_fraction_rz(
            *m_level_bindings[0].efield_z,
            fluid.LowElectronDensity(),
            geom0,
            e0_abs,
            amrex::Real(0.0),
            m_advance_config.field_initializer.acceleration_z_max_m,
            radius);
        tau_metrics[index] = tau_volume_metrics_rz(
            fluid.MaxwellTime(),
            fluid.LowElectronDensity(),
            geom0,
            amrex::Real(0.0),
            m_advance_config.field_initializer.acceleration_z_max_m,
            radius);
        ohmic_metrics[index] = ohmic_discharge_metrics_rz(
            *m_level_bindings[0].efield_z,
            fluid.Conductivity(),
            geom0,
            amrex::Real(0.0),
            m_advance_config.field_initializer.acceleration_z_max_m,
            radius);
        if (m_prev_channel_diagnostics_initialized
            && time_s > m_prev_channel_diagnostics_time_s) {
            actual_abs_e_decay_v_m_s[index] =
                (channel_field_metrics[index].mean_abs_e_v_per_m
                 - m_prev_channel_mean_abs_e_v_per_m[index])
                / (time_s - m_prev_channel_diagnostics_time_s);
        }
        extra_metrics.emplace_back(
            std::string("field_fraction_mean_0_400m_") + label,
            channel_field_metrics[index].mean_fraction);
        extra_metrics.emplace_back(
            std::string("field_fraction_min_0_400m_") + label,
            channel_field_metrics[index].min_fraction);
        extra_metrics.emplace_back(
            std::string("field_fraction_p10_0_400m_") + label,
            channel_field_metrics[index].p10_fraction);
        extra_metrics.emplace_back(
            std::string("field_fraction_max_0_400m_") + label,
            channel_field_metrics[index].max_fraction);
        extra_metrics.emplace_back(
            std::string("field_fraction_sigma_weighted_0_400m_") + label,
            sigma_weighted_field_metrics[index].fraction);
        extra_metrics.emplace_back(
            std::string("field_fraction_ne_low_weighted_0_400m_") + label,
            ne_weighted_field_metrics[index].fraction);
        extra_metrics.emplace_back(
            std::string("field_fraction_top0p1pct_sigma_0_400m_") + label,
            top_weight_field_fraction_rz(
                *m_level_bindings[0].efield_z,
                fluid.Conductivity(),
                geom0,
                e0_abs,
                amrex::Real(0.0),
                m_advance_config.field_initializer.acceleration_z_max_m,
                radius,
                amrex::Real(0.001)));
        extra_metrics.emplace_back(
            std::string("field_fraction_top1pct_sigma_0_400m_") + label,
            top_weight_field_fraction_rz(
                *m_level_bindings[0].efield_z,
                fluid.Conductivity(),
                geom0,
                e0_abs,
                amrex::Real(0.0),
                m_advance_config.field_initializer.acceleration_z_max_m,
                radius,
                amrex::Real(0.01)));
        extra_metrics.emplace_back(
            std::string("field_fraction_top5pct_sigma_0_400m_") + label,
            top_weight_field_fraction_rz(
                *m_level_bindings[0].efield_z,
                fluid.Conductivity(),
                geom0,
                e0_abs,
                amrex::Real(0.0),
                m_advance_config.field_initializer.acceleration_z_max_m,
                radius,
                amrex::Real(0.05)));
        extra_metrics.emplace_back(
            std::string("field_fraction_top0p1pct_ne_low_0_400m_") + label,
            top_weight_field_fraction_rz(
                *m_level_bindings[0].efield_z,
                fluid.LowElectronDensity(),
                geom0,
                e0_abs,
                amrex::Real(0.0),
                m_advance_config.field_initializer.acceleration_z_max_m,
                radius,
                amrex::Real(0.001)));
        extra_metrics.emplace_back(
            std::string("field_fraction_top1pct_ne_low_0_400m_") + label,
            top_weight_field_fraction_rz(
                *m_level_bindings[0].efield_z,
                fluid.LowElectronDensity(),
                geom0,
                e0_abs,
                amrex::Real(0.0),
                m_advance_config.field_initializer.acceleration_z_max_m,
                radius,
                amrex::Real(0.01)));
        extra_metrics.emplace_back(
            std::string("field_fraction_top5pct_ne_low_0_400m_") + label,
            top_weight_field_fraction_rz(
                *m_level_bindings[0].efield_z,
                fluid.LowElectronDensity(),
                geom0,
                e0_abs,
                amrex::Real(0.0),
                m_advance_config.field_initializer.acceleration_z_max_m,
                radius,
                amrex::Real(0.05)));
        extra_metrics.emplace_back(
            std::string("tau_m_volume_lt_0p1us_0_400m_") + label,
            tau_metrics[index].volume_m3[0]);
        extra_metrics.emplace_back(
            std::string("tau_m_volume_lt_0p5us_0_400m_") + label,
            tau_metrics[index].volume_m3[1]);
        extra_metrics.emplace_back(
            std::string("tau_m_volume_lt_1us_0_400m_") + label,
            tau_metrics[index].volume_m3[2]);
        extra_metrics.emplace_back(
            std::string("tau_m_volume_lt_2us_0_400m_") + label,
            tau_metrics[index].volume_m3[3]);
        extra_metrics.emplace_back(
            std::string("tau_m_low_electrons_lt_0p1us_0_400m_") + label,
            tau_metrics[index].low_electron_count[0]);
        extra_metrics.emplace_back(
            std::string("tau_m_low_electrons_lt_0p5us_0_400m_") + label,
            tau_metrics[index].low_electron_count[1]);
        extra_metrics.emplace_back(
            std::string("tau_m_low_electrons_lt_1us_0_400m_") + label,
            tau_metrics[index].low_electron_count[2]);
        extra_metrics.emplace_back(
            std::string("tau_m_low_electrons_lt_2us_0_400m_") + label,
            tau_metrics[index].low_electron_count[3]);
        extra_metrics.emplace_back(
            std::string("ohmic_mean_sigma_abs_e_A_m2_0_400m_") + label,
            ohmic_metrics[index].mean_sigma_abs_e_A_per_m2);
        extra_metrics.emplace_back(
            std::string("ohmic_mean_sigma_ez_A_m2_0_400m_") + label,
            ohmic_metrics[index].mean_sigma_ez_A_per_m2);
        extra_metrics.emplace_back(
            std::string("ohmic_current_proxy_A_0_400m_") + label,
            ohmic_metrics[index].current_proxy_A);
        extra_metrics.emplace_back(
            std::string("predicted_abs_e_decay_v_m_s_0_400m_") + label,
            ohmic_metrics[index].predicted_abs_e_decay_v_m_s);
        extra_metrics.emplace_back(
            std::string("actual_abs_e_decay_v_m_s_0_400m_") + label,
            actual_abs_e_decay_v_m_s[index]);
    }

    auto const profile_band_enabled =
        [](amrex::Real z_min, amrex::Real z_max) {
            return std::isfinite(static_cast<double>(z_min))
                && std::isfinite(static_cast<double>(z_max))
                && z_max > z_min;
        };
    auto append_profile_band_metrics =
        [&](std::string const& prefix, amrex::Real z_min, amrex::Real z_max) {
            if (!profile_band_enabled(z_min, z_max)) {
                return;
            }
            extra_metrics.emplace_back(prefix + "_z_min_m", z_min);
            extra_metrics.emplace_back(prefix + "_z_max_m", z_max);
            for (std::size_t index = 0; index < channel_radii_m.size(); ++index) {
                amrex::Real const radius = channel_radii_m[index];
                char const* label = channel_labels[index];
                auto const peak_metrics = acceleration_field_metrics_rz(
                    *m_level_bindings[0].efield_z,
                    geom0,
                    e0_abs,
                    z_min,
                    z_max,
                    radius);
                auto const initial_metrics = acceleration_field_metrics_initial_profile_rz(
                    *m_level_bindings[0].efield_z,
                    geom0,
                    m_advance_config.field_initializer,
                    z_min,
                    z_max,
                    radius);
                auto const sigma_weighted_peak = weighted_field_fraction_rz(
                    *m_level_bindings[0].efield_z,
                    fluid.Conductivity(),
                    geom0,
                    e0_abs,
                    z_min,
                    z_max,
                    radius);
                auto const ne_weighted_peak = weighted_field_fraction_rz(
                    *m_level_bindings[0].efield_z,
                    fluid.LowElectronDensity(),
                    geom0,
                    e0_abs,
                    z_min,
                    z_max,
                    radius);
                auto const sigma_weighted_initial = weighted_field_fraction_initial_profile_rz(
                    *m_level_bindings[0].efield_z,
                    fluid.Conductivity(),
                    geom0,
                    m_advance_config.field_initializer,
                    z_min,
                    z_max,
                    radius);
                auto const ne_weighted_initial = weighted_field_fraction_initial_profile_rz(
                    *m_level_bindings[0].efield_z,
                    fluid.LowElectronDensity(),
                    geom0,
                    m_advance_config.field_initializer,
                    z_min,
                    z_max,
                    radius);
                std::string const peak_base = prefix + "_abs_e_over_e0_peak_";
                std::string const initial_base = prefix + "_abs_e_over_initial_";
                extra_metrics.emplace_back(peak_base + "mean_" + label, peak_metrics.mean_fraction);
                extra_metrics.emplace_back(peak_base + "min_" + label, peak_metrics.min_fraction);
                extra_metrics.emplace_back(peak_base + "p10_" + label, peak_metrics.p10_fraction);
                extra_metrics.emplace_back(peak_base + "max_" + label, peak_metrics.max_fraction);
                extra_metrics.emplace_back(
                    peak_base + "sigma_weighted_" + label,
                    sigma_weighted_peak.fraction);
                extra_metrics.emplace_back(
                    peak_base + "ne_low_weighted_" + label,
                    ne_weighted_peak.fraction);
                extra_metrics.emplace_back(
                    initial_base + "mean_" + label,
                    initial_metrics.mean_fraction);
                extra_metrics.emplace_back(
                    initial_base + "min_" + label,
                    initial_metrics.min_fraction);
                extra_metrics.emplace_back(
                    initial_base + "p10_" + label,
                    initial_metrics.p10_fraction);
                extra_metrics.emplace_back(
                    initial_base + "max_" + label,
                    initial_metrics.max_fraction);
                extra_metrics.emplace_back(
                    initial_base + "sigma_weighted_" + label,
                    sigma_weighted_initial.fraction);
                extra_metrics.emplace_back(
                    initial_base + "ne_low_weighted_" + label,
                    ne_weighted_initial.fraction);
                extra_metrics.emplace_back(
                    prefix + "_volume_m3_" + label,
                    initial_metrics.volume_m3);
            }
        };
    append_profile_band_metrics(
        "profile_active",
        m_profile_active_z_min_m,
        m_profile_active_z_max_m);
    append_profile_band_metrics(
        "profile_injection",
        m_profile_injection_z_min_m,
        m_profile_injection_z_max_m);

    amrex::Real const total_s_low_electron = sum_field(m_events->LowElectronSourceRate(0));
    amrex::Real const total_s_positive_ion = sum_field(m_events->PositiveIonSourceRate(0));
    amrex::Real const total_s_direct_negative_ion =
        sum_field(m_events->DirectNegativeIonSourceRate(0));
    amrex::Real const ionization_event_count = sum_field(m_events->IonizationEventCount(0));
    amrex::Real const total_energy_loss_ev_m3 =
        sum_field(m_events->EnergyLossDensityEvPerM3(0));
    amrex::Real const rho_pic_old_sum = sum_field(*m_rho_pic_old[0]);
    amrex::Real const div_j_pic_sum = sum_field(*m_div_j_pic[0]);
    amrex::Real const source_low_integral =
        volume_integral_rz(m_events->LowElectronSourceRate(0), geom0) * m_last_dt_s;
    amrex::Real const source_positive_integral =
        volume_integral_rz(m_events->PositiveIonSourceRate(0), geom0) * m_last_dt_s;
    amrex::Real const source_direct_negative_integral =
        volume_integral_rz(m_events->DirectNegativeIonSourceRate(0), geom0) * m_last_dt_s;
    amrex::Real const ionization_event_integral =
        volume_integral_rz(m_events->IonizationEventCount(0), geom0);
    amrex::Real const expected_low_source =
        global_real_sum(m_step_low_electron_source_weight);
    amrex::Real const expected_positive_source =
        global_real_sum(m_step_positive_ion_source_weight);
    amrex::Real const expected_direct_negative_source =
        global_real_sum(m_step_direct_negative_ion_source_weight);
    amrex::Real const expected_ionization_event =
        global_real_sum(m_step_ionization_event_weight);
    amrex::Real const rho_fluid_expected_c =
        static_cast<amrex::Real>(qe) * (n_pos_real - n_neg_real - n_low_e_real);
    // offrank_event_deposit_fix: cumulative counts of event deposits that
    // missed every local valid box (routed via grow cells / clamped).
    extra_metrics.emplace_back(
        "offrank_event_ghost_deposit_count",
        static_cast<amrex::Real>(
            global_count_sum(m_events->OffrankGhostDepositCount())));
    extra_metrics.emplace_back(
        "offrank_event_clamp_count",
        static_cast<amrex::Real>(
            global_count_sum(m_events->OffrankClampCount())));
    // staggering_aware_handoff observability: PIC charge integral as the
    // solver sees it (node->cell interpolated adapter) vs the legacy
    // index-copy interpretation of the nodal field.  Their relative gap
    // measures how much registration bias the interpolating handoff removed.
    if (m_using_field_adapters && !m_rho_adapter.empty() && m_rho_adapter[0]) {
        extra_metrics.emplace_back(
            "rho_pic_integral_cell_interp_C",
            volume_integral_rz(*m_rho_adapter[0], geom0));
        extra_metrics.emplace_back(
            "rho_pic_integral_nodal_as_cell_C",
            volume_integral_rz(*m_native_rho[0], geom0));
    }
    // electron_positron_macro_cap: cumulative roulette ledger (weight killed
    // vs survivor boost should cancel in expectation).
    extra_metrics.emplace_back(
        "electron_roulette_killed_count",
        static_cast<amrex::Real>(global_count_sum(m_electron_roulette_killed_count)));
    extra_metrics.emplace_back(
        "electron_roulette_killed_weight",
        global_real_sum(m_electron_roulette_killed_weight));
    extra_metrics.emplace_back(
        "electron_roulette_boost_weight",
        global_real_sum(m_electron_roulette_boost_weight));
    extra_metrics.emplace_back(
        "positron_roulette_killed_count",
        static_cast<amrex::Real>(global_count_sum(m_positron_roulette_killed_count)));
    extra_metrics.emplace_back(
        "positron_roulette_killed_weight",
        global_real_sum(m_positron_roulette_killed_weight));
    extra_metrics.emplace_back(
        "positron_roulette_boost_weight",
        global_real_sum(m_positron_roulette_boost_weight));
    extra_metrics.emplace_back("global_field_fraction_mean_0_400m", field_metrics.mean_fraction);
    extra_metrics.emplace_back("global_field_fraction_min_0_400m", field_metrics.min_fraction);
    extra_metrics.emplace_back("global_field_fraction_p10_0_400m", field_metrics.p10_fraction);
    extra_metrics.emplace_back("global_field_fraction_max_0_400m", field_metrics.max_fraction);
    extra_metrics.emplace_back(
        "initial_field_mode_altitude_profile",
        m_advance_config.field_initializer.use_altitude_profile ? 1 : 0);
    extra_metrics.emplace_back(
        "transport_density_profile_enabled",
        m_transport_density_profile_enabled ? 1 : 0);
    extra_metrics.emplace_back("profile_altitude_msl_at_z0_m", m_profile_altitude_msl_at_z0_m);
    extra_metrics.emplace_back(
        "profile_e0_peak_v_per_m",
        std::abs(m_advance_config.field_initializer.ez_acceleration_v_per_m));
    extra_metrics.emplace_back("cloud_current_closure_enabled", m_cloud_current_closure ? 1 : 0);
    extra_metrics.emplace_back("cloud_current_closure_count", m_cloud_current_closure_count);
    extra_metrics.emplace_back("cloud_current_radius_m", m_cloud_current_radius_m);
    extra_metrics.emplace_back("cloud_abs_e_v_per_m", m_cloud_abs_e_v_per_m);
    extra_metrics.emplace_back("cloud_initial_abs_e_v_per_m", m_cloud_initial_abs_e_v_per_m);
    extra_metrics.emplace_back(
        "cloud_initial_active_abs_e_v_per_m",
        m_cloud_initial_active_abs_e_v_per_m);
    extra_metrics.emplace_back(
        "cloud_current_closure_mode_smooth_weighted",
        m_cloud_current_closure_mode == "smooth_weighted" ? 1 : 0);
    extra_metrics.emplace_back(
        "cloud_current_smooth_passes",
        static_cast<amrex::Real>(m_cloud_current_smooth_passes));
    extra_metrics.emplace_back(
        "cloud_current_min_carrier_volume_fraction",
        m_cloud_current_min_carrier_volume_fraction);
    extra_metrics.emplace_back(
        "cloud_current_last_mode_code",
        static_cast<amrex::Real>(m_cloud_current_last_mode_code));
    extra_metrics.emplace_back(
        "cloud_current_last_carrier_code",
        static_cast<amrex::Real>(m_cloud_current_last_carrier_code));
    extra_metrics.emplace_back(
        "cloud_current_last_carrier_sigma",
        m_cloud_current_last_carrier_code == 1 ? 1 : 0);
    extra_metrics.emplace_back(
        "cloud_current_last_carrier_n_pos",
        m_cloud_current_last_carrier_code == 2 ? 1 : 0);
    extra_metrics.emplace_back(
        "cloud_current_last_carrier_gaussian",
        m_cloud_current_last_carrier_code == 3 ? 1 : 0);
    extra_metrics.emplace_back(
        "cloud_current_last_fallback_used",
        m_cloud_current_last_fallback_used ? 1 : 0);
    extra_metrics.emplace_back(
        "cloud_current_last_weight_volume_m3",
        m_cloud_current_last_weight_volume_m3);
    extra_metrics.emplace_back(
        "cloud_current_last_effective_weighted_volume_m3",
        m_cloud_current_last_effective_weighted_volume_m3);
    extra_metrics.emplace_back(
        "cloud_current_last_weight_min",
        m_cloud_current_last_weight_min);
    extra_metrics.emplace_back(
        "cloud_current_last_weight_max",
        m_cloud_current_last_weight_max);
    extra_metrics.emplace_back(
        "cloud_current_last_weight_mean",
        m_cloud_current_last_weight_mean);
    extra_metrics.emplace_back(
        "cloud_current_last_active_volume_m3",
        m_cloud_current_last_active_volume_m3);
    extra_metrics.emplace_back(
        "cloud_current_last_mean_sigma_S_m",
        m_cloud_current_last_mean_sigma_S_m);
    extra_metrics.emplace_back(
        "cloud_current_last_target_mean_fraction",
        m_cloud_current_last_target_mean_fraction);
    extra_metrics.emplace_back(
        "cloud_current_last_target_apply_fraction",
        m_cloud_current_last_target_apply_fraction);
    extra_metrics.emplace_back(
        "cloud_current_last_achieved_weighted_mean_fraction",
        m_cloud_current_last_achieved_weighted_mean_fraction);
    extra_metrics.emplace_back(
        "cloud_current_last_achieved_unweighted_active_fraction",
        m_cloud_current_last_achieved_unweighted_active_fraction);
    extra_metrics.emplace_back(
        "cloud_current_last_distribution_alpha",
        m_cloud_current_last_distribution_alpha);
    extra_metrics.emplace_back("cloud_abs_e_fraction", e0_abs > amrex::Real(0.0)
        ? m_cloud_abs_e_v_per_m / e0_abs
        : std::numeric_limits<amrex::Real>::quiet_NaN());
    extra_metrics.emplace_back(
        "cloud_abs_e_fraction_initial_local",
        m_cloud_initial_abs_e_v_per_m > amrex::Real(0.0)
            ? m_cloud_abs_e_v_per_m / m_cloud_initial_abs_e_v_per_m
            : std::numeric_limits<amrex::Real>::quiet_NaN());
    extra_metrics.emplace_back(
        "cloud_charging_current_density_A_m2",
        m_cloud_charging_current_density_A_m2);
    auto const& ion_drift = fluid.LastIonDriftDiagnostics();
    extra_metrics.emplace_back(
        "fluid_attachment_model_density_scaled",
        m_advance_config.fluid.attachment_model == "density_scaled" ? 1 : 0);
    extra_metrics.emplace_back(
        "attachment_nu2_stp_s", m_advance_config.fluid.attachment_nu2_stp_s);
    extra_metrics.emplace_back(
        "attachment_nu3_stp_s", m_advance_config.fluid.attachment_nu3_stp_s);
    extra_metrics.emplace_back(
        "electron_mobility_model_reduced_stp_density_scaled",
        m_advance_config.fluid.electron_mobility_model == "reduced_stp_density_scaled"
            ? 1 : 0);
    extra_metrics.emplace_back(
        "ion_drift_enable",
        m_advance_config.fluid.ion_drift_enable ? 1 : 0);
    extra_metrics.emplace_back(
        "ion_mobility_model_reduced_stp_density_scaled",
        m_advance_config.fluid.ion_mobility_model == "reduced_stp_density_scaled" ? 1 : 0);
    extra_metrics.emplace_back(
        "positive_ion_reduced_mobility_stp_m2_per_vs",
        m_advance_config.fluid.positive_ion_reduced_mobility_stp_m2_per_vs);
    extra_metrics.emplace_back(
        "negative_ion_reduced_mobility_stp_m2_per_vs",
        m_advance_config.fluid.negative_ion_reduced_mobility_stp_m2_per_vs);
    extra_metrics.emplace_back(
        "ion_mobility_density_ratio_floor",
        m_advance_config.fluid.ion_mobility_density_ratio_floor);
    extra_metrics.emplace_back("ion_drift_cfl", m_advance_config.fluid.ion_drift_cfl);
    extra_metrics.emplace_back(
        "density_ratio_at_positive_ion_center",
        ion_drift.density_ratio_at_positive_ion_center);
    extra_metrics.emplace_back(
        "mu_pos_at_positive_ion_center_m2_per_vs",
        ion_drift.mu_pos_at_positive_ion_center_m2_per_vs);
    extra_metrics.emplace_back(
        "positive_ion_center_r_m",
        ion_drift.positive_ion_center_r_m);
    extra_metrics.emplace_back(
        "positive_ion_center_z_m",
        ion_drift.positive_ion_center_z_m);
    extra_metrics.emplace_back(
        "positive_ion_initial_center_z_m",
        ion_drift.positive_ion_initial_center_z_m);
    extra_metrics.emplace_back(
        "positive_ion_drift_distance_m",
        ion_drift.positive_ion_drift_z_m);
    extra_metrics.emplace_back(
        "negative_ion_center_r_m",
        ion_drift.negative_ion_center_r_m);
    extra_metrics.emplace_back(
        "negative_ion_center_z_m",
        ion_drift.negative_ion_center_z_m);
    extra_metrics.emplace_back(
        "max_ion_drift_speed_m_s",
        ion_drift.max_drift_speed_m_per_s);
    extra_metrics.emplace_back(
        "ion_drift_substeps",
        static_cast<amrex::Real>(ion_drift.substeps));
    extra_metrics.emplace_back(
        "ion_drift_cfl_dt_s",
        ion_drift.cfl_dt_s);
    extra_metrics.emplace_back("debug_uniform_ne_low_m3", m_debug_uniform_ne_low_m3);
    extra_metrics.emplace_back("debug_disable_transport_active", m_debug_disable_transport ? 1 : 0);
    extra_metrics.emplace_back("debug_disable_diagnostics_active", m_debug_disable_diagnostics ? 1 : 0);
    extra_metrics.emplace_back("debug_skip_poisson_solve_active", m_debug_skip_poisson_solve ? 1 : 0);
    extra_metrics.emplace_back("debug_disable_field_copyback_active", m_debug_disable_field_copyback ? 1 : 0);
    extra_metrics.emplace_back("debug_disable_checkpoint_active", m_debug_disable_checkpoint ? 1 : 0);
    extra_metrics.emplace_back("force_field_adapters_active", m_force_field_adapters ? 1 : 0);
    extra_metrics.emplace_back("cloud_current_closure_active", m_cloud_current_closure ? 1 : 0);
    extra_metrics.emplace_back(
        "debug_uniform_ne_low_m3_active",
        m_debug_uniform_ne_low_m3 > amrex::Real(0.0) ? 1 : 0);
    {
        auto const& sensitivity = rrea::DebugTransportSensitivityOptions();
        extra_metrics.emplace_back(
            "debug_transport_sensitivity_active",
            sensitivity.enable ? 1 : 0);
        extra_metrics.emplace_back(
            "debug_scale_electron_collision_loss",
            sensitivity.electron_collision_loss);
        extra_metrics.emplace_back(
            "debug_scale_hard_moller_mfp",
            sensitivity.hard_moller_mfp);
        extra_metrics.emplace_back(
            "debug_scale_hard_moller_energy_loss",
            sensitivity.hard_moller_energy_loss);
        extra_metrics.emplace_back(
            "debug_scale_electron_scattering_theta",
            sensitivity.electron_scattering_theta);
        extra_metrics.emplace_back(
            "debug_scale_electron_wentzel_mfp",
            sensitivity.electron_wentzel_mfp);
        extra_metrics.emplace_back(
            "debug_scale_hard_moller_secondary_excess_energy",
            sensitivity.hard_moller_secondary_excess_energy);
    }
    auto const& particle_debug = m_air_config.particle_interaction;
    extra_metrics.emplace_back(
        "debug_disable_photon_feedback_active",
        particle_debug.debug_disable_photon_feedback ? 1 : 0);
    extra_metrics.emplace_back(
        "debug_photon_feedback_rate_scale",
        particle_debug.debug_photon_feedback_rate_scale);
    extra_metrics.emplace_back(
        "debug_bremsstrahlung_rate_scale",
        particle_debug.debug_bremsstrahlung_rate_scale);
    extra_metrics.emplace_back(
        "debug_compton_channel_scale",
        particle_debug.debug_compton_channel_scale);
    extra_metrics.emplace_back(
        "debug_photoelectric_channel_scale",
        particle_debug.debug_photoelectric_channel_scale);
    extra_metrics.emplace_back(
        "debug_pair_channel_scale",
        particle_debug.debug_pair_channel_scale);
    extra_metrics.emplace_back(
        "debug_positron_bremsstrahlung_rate_scale",
        particle_debug.debug_positron_bremsstrahlung_rate_scale);
    extra_metrics.emplace_back("max_transport_optical_depth", global_max_transport_optical_depth);
    extra_metrics.emplace_back("max_transport_hard_moller_tau", global_max_transport_hard_moller_tau);
    extra_metrics.emplace_back(
        "hard_moller_secondary_threshold_eV",
        m_hard_moller_secondary_threshold_eV);
    extra_metrics.emplace_back(
        "hard_moller_mfp_scale",
        m_interaction_tables.HardMollerMfpScale());
    extra_metrics.emplace_back(
        "electron_collision_loss_scale",
        m_interaction_tables.ElectronCollisionLossScale());
    extra_metrics.emplace_back(
        "electron_scattering_theta_scale",
        m_interaction_tables.ElectronScatteringThetaScale());
    extra_metrics.emplace_back(
        "hard_moller_event_count",
        static_cast<amrex::Real>(global_hard_moller_event_count));
    extra_metrics.emplace_back("hard_moller_event_weight", global_hard_moller_event_weight);
    extra_metrics.emplace_back(
        "direct_hard_moller_electron_weight",
        global_direct_hard_moller_electron_weight);
    extra_metrics.emplace_back(
        "hard_moller_expected_event_weight",
        global_hard_moller_expected_event_weight);
    extra_metrics.emplace_back(
        "hard_moller_sampled_secondary_energy_mean_eV",
        global_hard_moller_secondary_energy_mean_eV);
    extra_metrics.emplace_back(
        "hard_moller_sampled_secondary_energy_max_eV",
        global_hard_moller_secondary_energy_max_eV);
    extra_metrics.emplace_back(
        "parent_drag_loss_eV",
        global_parent_drag_loss_eV);
    extra_metrics.emplace_back(
        "ion_pair_source_loss_eV",
        global_ion_pair_source_loss_eV);
    extra_metrics.emplace_back(
        "restricted_collision_loss_eV",
        global_restricted_collision_loss_eV);
    extra_metrics.emplace_back(
        "explicit_hard_moller_energy_loss_eV",
        global_explicit_hard_moller_energy_loss_eV);
    extra_metrics.emplace_back("max_transport_brems_tau", global_max_transport_brems_tau);
    extra_metrics.emplace_back("max_transport_photon_tau", global_max_transport_photon_tau);
    extra_metrics.emplace_back("max_transport_positron_tau", global_max_transport_positron_tau);
    extra_metrics.emplace_back(
        "max_transport_subcycles",
        static_cast<amrex::Real>(global_max_transport_subcycles));
    extra_metrics.emplace_back(
        "transport_optical_depth_violation_count",
        static_cast<amrex::Real>(global_transport_optical_depth_violation_count));
    extra_metrics.emplace_back("max_electron_energy_eV", global_max_transport_electron_energy_eV);
    extra_metrics.emplace_back("max_photon_energy_eV", global_max_transport_photon_energy_seen_eV);
    extra_metrics.emplace_back(
        "electron_brems_photon_count",
        static_cast<amrex::Real>(global_electron_brems_photon_count));
    extra_metrics.emplace_back("electron_brems_photon_weight", global_electron_brems_photon_weight);
    extra_metrics.emplace_back("electron_brems_photon_energy_eV", global_electron_brems_photon_energy_eV);
    extra_metrics.emplace_back(
        "total_brems_photon_count",
        static_cast<amrex::Real>(global_total_brems_photon_count));
    extra_metrics.emplace_back("total_brems_photon_weight", global_total_brems_photon_weight);
    extra_metrics.emplace_back("total_brems_photon_energy_eV", global_total_brems_photon_energy_eV);
    extra_metrics.emplace_back("photon_seeded_kinetic_electron_weight", global_photon_seeded_kinetic_electron_weight);
    extra_metrics.emplace_back("photon_seeded_low_electron_weight", global_photon_seeded_low_electron_weight);
    extra_metrics.emplace_back("photon_seeded_kinetic_positron_weight", global_photon_seeded_kinetic_positron_weight);
    extra_metrics.emplace_back("photon_seeded_below_cutoff_positron_weight", global_photon_seeded_below_cutoff_positron_weight);
    extra_metrics.emplace_back("compton_kinetic_electron_weight", global_compton_kinetic_electron_weight);
    extra_metrics.emplace_back("compton_low_electron_weight", global_compton_low_electron_weight);
    extra_metrics.emplace_back("photoelectric_kinetic_electron_weight", global_photoelectric_kinetic_electron_weight);
    extra_metrics.emplace_back("photoelectric_low_electron_weight", global_photoelectric_low_electron_weight);
    extra_metrics.emplace_back("pair_kinetic_electron_weight", global_pair_kinetic_electron_weight);
    extra_metrics.emplace_back("pair_low_electron_weight", global_pair_low_electron_weight);
    extra_metrics.emplace_back("pair_kinetic_positron_weight", global_pair_kinetic_positron_weight);
    extra_metrics.emplace_back("pair_below_cutoff_positron_weight", global_pair_below_cutoff_positron_weight);
    extra_metrics.emplace_back(
        "pair_triplet_recoil_kinetic_electron_weight",
        global_pair_triplet_recoil_kinetic_electron_weight);
    extra_metrics.emplace_back(
        "pair_triplet_recoil_low_electron_weight",
        global_pair_triplet_recoil_low_electron_weight);
    extra_metrics.emplace_back("max_positron_energy_eV", global_max_transport_positron_energy_eV);
    extra_metrics.emplace_back(
        "positron_bhabha_event_count",
        static_cast<amrex::Real>(global_positron_bhabha_event_count));
    extra_metrics.emplace_back("positron_bhabha_event_weight", global_positron_bhabha_event_weight);
    extra_metrics.emplace_back("positron_bhabha_secondary_energy_eV", global_positron_bhabha_secondary_energy_eV);
    extra_metrics.emplace_back("positron_bhabha_kinetic_secondary_weight", global_positron_bhabha_kinetic_secondary_weight);
    extra_metrics.emplace_back(
        "positron_brems_event_count",
        static_cast<amrex::Real>(global_positron_brems_event_count));
    extra_metrics.emplace_back("positron_brems_event_weight", global_positron_brems_event_weight);
    extra_metrics.emplace_back("positron_brems_photon_energy_eV", global_positron_brems_photon_energy_eV);
    extra_metrics.emplace_back(
        "positron_annihilation_count",
        static_cast<amrex::Real>(global_positron_annihilation_count));
    extra_metrics.emplace_back(
        "positron_annihilation_at_rest_count",
        static_cast<amrex::Real>(global_positron_annihilation_at_rest_count));
    extra_metrics.emplace_back(
        "positron_annihilation_in_flight_count",
        static_cast<amrex::Real>(global_positron_annihilation_in_flight_count));
    extra_metrics.emplace_back("positron_annihilation_weight", global_positron_annihilation_weight);
    extra_metrics.emplace_back("positron_annihilation_photon_energy_eV", global_positron_annihilation_photon_energy_eV);
    extra_metrics.emplace_back("positron_annihilation_local_deposit_eV", global_positron_annihilation_local_deposit_eV);
    extra_metrics.emplace_back(
        "max_table_energy_guard_fraction",
        global_max_transport_table_energy_guard_fraction);
    extra_metrics.emplace_back(
        "strict_transport_abort",
        global_strict_transport_abort_count > 0 ? 1 : 0);
    extra_metrics.emplace_back("debug_uniform_ne_radius_m", m_debug_uniform_ne_radius_m);
    extra_metrics.emplace_back("source_low_electron_expected_weight", expected_low_source);
    extra_metrics.emplace_back("source_low_electron_deposited_weight", source_low_integral);
    extra_metrics.emplace_back(
        "source_low_electron_relative_error",
        relative_error(source_low_integral, expected_low_source));
    extra_metrics.emplace_back("source_positive_ion_expected_weight", expected_positive_source);
    extra_metrics.emplace_back("source_positive_ion_deposited_weight", source_positive_integral);
    extra_metrics.emplace_back(
        "source_positive_ion_relative_error",
        relative_error(source_positive_integral, expected_positive_source));
    extra_metrics.emplace_back(
        "source_direct_negative_ion_expected_weight",
        expected_direct_negative_source);
    extra_metrics.emplace_back(
        "source_direct_negative_ion_deposited_weight",
        source_direct_negative_integral);
    extra_metrics.emplace_back(
        "source_direct_negative_ion_relative_error",
        relative_error(source_direct_negative_integral, expected_direct_negative_source));
    extra_metrics.emplace_back("ionization_event_expected_weight", expected_ionization_event);
    extra_metrics.emplace_back("ionization_event_deposited_weight", ionization_event_integral);
    extra_metrics.emplace_back(
        "ionization_event_relative_error",
        relative_error(ionization_event_integral, expected_ionization_event));
    extra_metrics.emplace_back("rho_fluid_expected_C", rho_fluid_expected_c);
    extra_metrics.emplace_back(
        "rho_fluid_charge_balance_relative_error",
        relative_error(rho_fluid_c, rho_fluid_expected_c));
    int const rho_pic_old_initialized = AllRhoPicOldInitialized() ? 1 : 0;
    std::string table_class = m_interaction_tables.TableClass();
    if (table_class.empty()) {
        table_class =
            (m_interaction_table_manifest_path.find("/production/") != std::string::npos
             || m_interaction_table_manifest_path.find("\\production\\") != std::string::npos)
            ? "production"
            : "smoke_or_unknown";
    }
    int const debug_fixed_source_active = m_air_config.debug_fixed_ionization_source ? 1 : 0;
    std::string const test_mode = m_air_config.particle_interaction.test_mode;
    int const transport_test_mode_active =
        (!test_mode.empty() && test_mode != "none" && test_mode != "production") ? 1 : 0;

    for (std::size_t index = 0; index < channel_radii_m.size(); ++index) {
        m_prev_channel_mean_abs_e_v_per_m[index] =
            channel_field_metrics[index].mean_abs_e_v_per_m;
    }
    m_prev_channel_diagnostics_time_s = time_s;
    m_prev_channel_diagnostics_initialized = true;

    if (!amrex::ParallelDescriptor::IOProcessor()) {
        return;
    }
    std::string const path = join_path(dir, "rrea_reduced.csv");
    bool const write_header = !amrex::FileExists(path);
    std::ofstream output(path, std::ios::app);
    if (!output) {
        amrex::FileOpenFailed(path);
    }
    if (write_header) {
        output
            << "step,time_s,injected_macro_count,native_seed_particle_count,"
            << "injected_physical_weight,"
            << "next_seed_event,injection_hook_count,hook_call_count,"
            << "poisson_replaced_count,kinetic_secondary_electron_count,"
            << "kinetic_secondary_weight,photon_created_count,photon_created_weight,"
            << "photon_interaction_count,photon_interaction_weight,"
            << "positron_created_count,positron_created_weight,"
            << "compton_interaction_count,compton_interaction_weight,"
            << "photoelectric_interaction_count,photoelectric_interaction_weight,"
            << "pair_production_count,pair_production_weight,"
            << "pair_nuclear_count,pair_nuclear_weight,"
            << "pair_triplet_count,pair_triplet_weight,"
            << "pair_recoil_electron_energy_eV,pair_local_deposit_energy_eV,"
            << "photon_seeded_electron_weight,photon_seeded_positron_weight,"
            << "photon_absorbed_energy_eV,positron_transport_energy_loss_eV,"
            << "positron_thermalized_count,thinned_particle_count,split_particle_count,"
            << "thinning_weight_delta,thinning_energy_delta_eV,"
            << "transport_ionization_weight,transport_low_secondary_weight,"
            << "transport_kinetic_secondary_weight,transport_energy_loss_eV,"
            << "transport_photon_energy_eV,rng_seed,table_manifest_sha256,manifest_sha256,"
            << "transport_table_class,photon_feedback_enabled,positron_transport_enabled,"
            << "debug_fixed_source_active,transport_test_mode_active,"
            << "total_ne_low,total_n_pos,total_n_neg,"
            << "N_low_e_real,N_pos_real,N_neg_real,N_kinetic_e_real,"
            << "N_kinetic_e_ge_1MeV_real,N_photon_real,N_positron_real,"
            << "N_inst_e_real,N_cumulative_e_created,rho_fluid_C,max_ne_low,"
            << "field_fraction_mean_0_400m,"
            << "field_fraction_min_0_400m,field_fraction_p10_0_400m,"
            << "field_fraction_max_0_400m,"
            << "fraction_acceleration_volume_below_half_field,"
            << "acceleration_volume_m3,"
            << "total_rho_fluid,max_sigma,min_tau_m,total_S_low_electron,"
            << "total_S_positive_ion,total_S_direct_negative_ion,"
            << "ionization_event_count,total_energy_loss_ev_m3,"
            << "rho_pic_old_sum,div_j_pic_sum,rho_pic_old_initialized";
        for (auto const& metric : extra_metrics) {
            output << "," << metric.first;
        }
        output << "\n";
    }
    output << std::setprecision(17)
           << step << ","
           << time_s << ","
           << m_injected_macro_count << ","
           << m_native_seed_particle_count << ","
           << m_injected_physical_weight << ","
           << m_next_seed_event << ","
           << m_injection_hook_count << ","
           << m_before_field_solve_count << ","
           << m_poisson_replaced_count << ","
           << global_kinetic_secondary_electron_count << ","
           << global_kinetic_secondary_weight << ","
           << global_photon_created_count << ","
           << global_photon_created_weight << ","
           << global_photon_interaction_count << ","
           << global_photon_interaction_weight << ","
           << global_positron_created_count << ","
           << global_positron_created_weight << ","
           << global_compton_interaction_count << ","
           << global_compton_interaction_weight << ","
           << global_photoelectric_interaction_count << ","
           << global_photoelectric_interaction_weight << ","
           << global_pair_production_count << ","
           << global_pair_production_weight << ","
           << global_pair_nuclear_count << ","
           << global_pair_nuclear_weight << ","
           << global_pair_triplet_count << ","
           << global_pair_triplet_weight << ","
           << global_pair_recoil_electron_energy_eV << ","
           << global_pair_local_deposit_energy_eV << ","
           << global_photon_seeded_electron_weight << ","
           << global_photon_seeded_positron_weight << ","
           << global_photon_absorbed_energy_eV << ","
           << global_positron_transport_energy_loss_eV << ","
           << global_positron_thermalized_count << ","
           << global_thinned_particle_count << ","
           << global_split_particle_count << ","
           << global_thinning_weight_delta << ","
           << global_thinning_energy_delta_eV << ","
           << global_transport_ionization_weight << ","
           << global_transport_low_secondary_weight << ","
           << global_transport_kinetic_secondary_weight << ","
           << global_transport_energy_loss_eV << ","
           << global_transport_photon_energy_eV << ","
           << m_rng_seed << ","
           << m_interaction_tables.ManifestSha256() << ","
           << m_interaction_tables.ManifestSha256() << ","
           << table_class << ","
           << (m_interaction_tables.PhotonFeedbackEnabled() ? 1 : 0) << ","
           << (m_positron_transport_input_enabled ? 1 : 0) << ","
           << debug_fixed_source_active << ","
           << transport_test_mode_active << ","
           << total_ne_low << ","
           << total_n_pos << ","
           << total_n_neg << ","
           << n_low_e_real << ","
           << n_pos_real << ","
           << n_neg_real << ","
           << n_kinetic_e_real << ","
           << n_kinetic_e_ge_1mev_real << ","
           << n_photon_real << ","
           << n_positron_real << ","
           << n_inst_e_real << ","
           << n_cumulative_e_created << ","
           << rho_fluid_c << ","
           << max_ne_low << ","
           << field_metrics.mean_fraction << ","
           << field_metrics.min_fraction << ","
           << field_metrics.p10_fraction << ","
           << field_metrics.max_fraction << ","
           << field_metrics.fraction_below_half << ","
           << field_metrics.volume_m3 << ","
           << total_rho_fluid << ","
           << max_sigma << ","
           << min_tau_m << ","
           << total_s_low_electron << ","
           << total_s_positive_ion << ","
           << total_s_direct_negative_ion << ","
           << ionization_event_count << ","
           << total_energy_loss_ev_m3 << ","
           << rho_pic_old_sum << ","
           << div_j_pic_sum << ","
           << rho_pic_old_initialized;
    for (auto const& metric : extra_metrics) {
        output << "," << metric.second;
    }
    output << "\n";
}

void RreaWarpXCoupling::WriteDiagnostics(
    std::string const& dir,
    int step,
    amrex::Real time_s)
{
    if (!m_initialized) {
        return;
    }
    ++m_diagnostics_write_count;
    // mesh_diag_interval_split (2026-07-05): the mesh trees are the inode-heavy
    // part (one file per box per field); rrea.mesh_diag_interval decouples them
    // from the reduced-CSV cadence.  -1 (default): every diag write, unchanged.
    // 0: never.  N > 0: only when step % N == 0.
    bool const write_mesh_tree =
        m_mesh_diag_interval < 0
        || (m_mesh_diag_interval > 0 && step % m_mesh_diag_interval == 0);
    if (write_mesh_tree) {
        std::string const diag_root = join_path(dir, "rrea_diag");
        create_dir_all(diag_root);
        std::string const step_root = join_path(diag_root, step_dir_name(step));
        WriteMeshFields(step_root);
        WriteMetadata(step_root);
    }
    AppendReducedDiagnostics(dir, step, time_s);
}

void RreaWarpXCoupling::WriteCheckpoint(std::string const& dir)
{
    ReadParameters();
    if (m_debug_disable_checkpoint) {
        return;
    }
    if (!m_initialized) {
        return;
    }
    std::string const checkpoint_root = join_path(dir, "rrea_checkpoint");
    WriteMeshFields(checkpoint_root);
    ++m_checkpoint_write_count;
    WriteMetadata(checkpoint_root);
}

void RreaWarpXCoupling::ReadCheckpoint(std::string const& dir)
{
    ReadParameters();
    if (m_debug_disable_checkpoint) {
        return;
    }
    m_pending_checkpoint_dir = dir;
    if (m_initialized) {
        LoadPendingCheckpointIfAny();
    }
}

}  // namespace rrea::warpx
