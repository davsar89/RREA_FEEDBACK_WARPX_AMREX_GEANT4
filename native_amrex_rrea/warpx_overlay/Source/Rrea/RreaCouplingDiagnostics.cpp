// Video-frame, C&D plane-flux and reduced-diagnostics output of
// RreaWarpXCoupling.

#include "RreaWarpXCoupling.H"
#include "rrea/RreaReducedObservables.H"
#include "rrea/RreaCsvTextUtil.H"

#include "RreaCheckpointJson.H"
#include "RreaVideoFrameCodec.H"

#include "rrea/RreaFieldGatherStencil.H"

#include "Fields.H"
#include "EmbeddedBoundary/Enabled.H"
#include "Particles/MultiParticleContainer.H"
#include "Fluids/MultiFluidContainer.H"
#include "Particles/WarpXParticleContainer.H"
#include "Utils/WarpXConst.H"
#include "WarpX.H"

#include <ablastr/fields/MultiFabRegister.H>

#include <AMReX_Array4.H>
#include <AMReX_Loop.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <AMReX_Utility.H>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

#include "RreaCouplingDetail.H"

namespace rrea::warpx {

using detail::checkpoint_reduced_diagnostic_schema_version;
using detail::collective_create_dir_all;
using detail::join_path;
using detail::photon_species_energy;

namespace {

std::string step_dir_name(int step)
{
    std::ostringstream stream;
    stream << "step" << std::setw(6) << std::setfill('0') << step;
    return stream.str();
}

using rrea::csv_text::split_csv_line;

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

// Per-append scalar counters use the global_vector_* reductions below.
amrex::Real global_real_min(amrex::Real value)
{
    amrex::ParallelDescriptor::ReduceRealMin(value);
    return value;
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

// Array-allreduce companions to global_vector_sum
// so per-append diagnostic counters cost one collective per op type instead of
// one collective per scalar.  Elementwise arithmetic is unchanged.
void global_vector_long_sum(std::vector<amrex::Long>& values)
{
    if (!values.empty()) {
        if (values.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
            amrex::Abort("RREA vector reduction exceeds AMReX int count limit");
        }
        amrex::ParallelDescriptor::ReduceLongSum(
            values.data(),
            static_cast<int>(values.size()));
    }
}

void global_vector_max(std::vector<amrex::Real>& values)
{
    if (!values.empty()) {
        if (values.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
            amrex::Abort("RREA vector reduction exceeds AMReX int count limit");
        }
        amrex::ParallelDescriptor::ReduceRealMax(
            values.data(),
            static_cast<int>(values.size()));
    }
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
    static constexpr amrex::Real pi = amrex::Real(rrea::pi);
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
    static constexpr amrex::Real pi = amrex::Real(rrea::pi);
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

struct SpeciesWeightStatistics {
    amrex::Long macro_count = 0;
    amrex::Real total_weight = amrex::Real(0.0);
    amrex::Real sum_weight_squared = amrex::Real(0.0);
    amrex::Real max_weight = std::numeric_limits<amrex::Real>::quiet_NaN();

    [[nodiscard]] amrex::Real EffectiveSampleSize() const noexcept
    {
        return sum_weight_squared > amrex::Real(0.0)
            ? total_weight * total_weight / sum_weight_squared
            : amrex::Real(0.0);
    }
};

std::array<SpeciesWeightStatistics, 3> species_weight_statistics(
    std::array<std::string, 3> const& names)
{
    std::array<SpeciesWeightStatistics, 3> stats;
    std::vector<amrex::Long> counts(names.size(), 0);
    std::vector<amrex::Real> sums(2 * names.size(), amrex::Real(0.0));
    std::vector<amrex::Real> maxima(
        names.size(), -std::numeric_limits<amrex::Real>::infinity());
    for (std::size_t species_index = 0; species_index < names.size(); ++species_index) {
        if (names[species_index].empty()) {
            continue;
        }
        auto& species = WarpX::GetInstance().GetPartContainer()
            .GetParticleContainerFromName(names[species_index]);
        for (WarpXParIter pti(species, 0); pti.isValid(); ++pti) {
            auto& tile = pti.GetParticleTile();
            auto const* const weight = pti.GetAttribs()[PIdx::w].dataPtr();
            long const np = pti.numParticles();
            for (long ip = 0; ip < np; ++ip) {
                if (!tile.id(static_cast<int>(ip)).is_valid()) {
                    continue;
                }
                amrex::Real const w = weight[ip];
                ++counts[species_index];
                sums[2 * species_index] += w;
                sums[2 * species_index + 1] += w * w;
                maxima[species_index] = amrex::max(maxima[species_index], w);
            }
        }
    }
    global_vector_long_sum(counts);
    global_vector_sum(sums);
    global_vector_max(maxima);
    for (std::size_t i = 0; i < names.size(); ++i) {
        stats[i].macro_count = counts[i];
        stats[i].total_weight = sums[2 * i];
        stats[i].sum_weight_squared = sums[2 * i + 1];
        stats[i].max_weight = counts[i] > 0
            ? maxima[i]
            : std::numeric_limits<amrex::Real>::quiet_NaN();
    }
    return stats;
}

amrex::Real electron_species_weight_above_energy(
    std::string const& name,
    amrex::Real threshold_eV)
{
    if (name.empty()) {
        return amrex::Real(0.0);
    }
    static constexpr amrex::Real electron_rest_energy_eV = kRreaElectronRestEnergyEv;
    static constexpr amrex::Real c_m_per_s = kRreaSpeedOfLightMPerS;
    auto& species = WarpX::GetInstance().GetPartContainer().GetParticleContainerFromName(name);
    amrex::Real local = amrex::Real(0.0);
#if defined(WARPX_DIM_RZ)
    for (WarpXParIter pti(species, 0); pti.isValid(); ++pti) {
        auto& tile = pti.GetParticleTile();
        auto& attribs = pti.GetAttribs();
        auto const* const weight = attribs[PIdx::w].dataPtr();
        auto const* const ux = attribs[PIdx::ux].dataPtr();
        auto const* const uy = attribs[PIdx::uy].dataPtr();
        auto const* const uz = attribs[PIdx::uz].dataPtr();
        long const np = pti.numParticles();
        for (long ip = 0; ip < np; ++ip) {
            // Soft-deleted macroparticles keep their attribute slots until the
            // next compaction, so an unguarded sum counts particles the engine
            // has already removed and inflates this Coleman-Dwyer channel.
            if (!tile.id(static_cast<int>(ip)).is_valid()) {
                continue;
            }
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

// Signed vertical current moment of one
// kinetic species, M_z = q * sum_i w_i v_z,i [A*m] with v_z = u_z / gamma
// (u is the stored proper velocity).  threshold_eV > 0 restricts the sum to
// kinetic energies at or above the cutoff.  Recorded for the offline radio
// waveform reconstruction (architecture guide, "Radio-emission waveforms");
// diagnostics only -- never fed back into the physics.
amrex::Real species_current_moment_z_A_m(
    std::string const& name,
    amrex::Real charge_C,
    amrex::Real rest_energy_eV,
    amrex::Real threshold_eV)
{
    if (name.empty()) {
        return amrex::Real(0.0);
    }
    static constexpr amrex::Real c_m_per_s = kRreaSpeedOfLightMPerS;
    auto& species = WarpX::GetInstance().GetPartContainer().GetParticleContainerFromName(name);
    amrex::Real local = amrex::Real(0.0);
#if defined(WARPX_DIM_RZ)
    for (WarpXParIter pti(species, 0); pti.isValid(); ++pti) {
        auto& tile = pti.GetParticleTile();
        auto& attribs = pti.GetAttribs();
        auto const* const weight = attribs[PIdx::w].dataPtr();
        auto const* const ux = attribs[PIdx::ux].dataPtr();
        auto const* const uy = attribs[PIdx::uy].dataPtr();
        auto const* const uz = attribs[PIdx::uz].dataPtr();
        long const np = pti.numParticles();
        for (long ip = 0; ip < np; ++ip) {
            // See electron_species_weight_above_energy: soft-deleted slots
            // survive until compaction and would bias the radio current moment.
            if (!tile.id(static_cast<int>(ip)).is_valid()) {
                continue;
            }
            amrex::Real const u2 = ux[ip] * ux[ip] + uy[ip] * uy[ip] + uz[ip] * uz[ip];
            amrex::Real const gamma =
                std::sqrt(amrex::Real(1.0) + u2 / (c_m_per_s * c_m_per_s));
            if (threshold_eV > amrex::Real(0.0)) {
                amrex::Real const kinetic_eV =
                    (gamma - amrex::Real(1.0)) * rest_energy_eV;
                if (kinetic_eV < threshold_eV) {
                    continue;
                }
            }
            local += weight[ip] * uz[ip] / gamma;
        }
    }
#else
    amrex::ignore_unused(rest_energy_eV, threshold_eV);
#endif
    amrex::ParallelDescriptor::ReduceRealSum(local);
    return charge_C * local;
}

constexpr int kRreaCurrentProfileBins = 128;

void species_current_profile_z(
    std::string const& name,
    amrex::Real charge_C,
    amrex::Real z_lo_m,
    amrex::Real inv_dz_bin,
    std::vector<amrex::Real>& bins)
{
    if (name.empty()) {
        return;
    }
    static constexpr amrex::Real c_m_per_s = kRreaSpeedOfLightMPerS;
    auto& species =
        WarpX::GetInstance().GetPartContainer().GetParticleContainerFromName(name);
#if defined(WARPX_DIM_RZ)
    for (WarpXParIter pti(species, 0); pti.isValid(); ++pti) {
        auto& tile = pti.GetParticleTile();
        auto& attribs = pti.GetAttribs();
        auto const* const weight = attribs[PIdx::w].dataPtr();
        auto const* const ux = attribs[PIdx::ux].dataPtr();
        auto const* const uy = attribs[PIdx::uy].dataPtr();
        auto const* const uz = attribs[PIdx::uz].dataPtr();
        auto const* const z_data = attribs[PIdx::z].dataPtr();
        long const np = pti.numParticles();
        for (long ip = 0; ip < np; ++ip) {
            // Soft-deleted slots survive until compaction; see
            // species_current_moment_z_A_m.
            if (!tile.id(static_cast<int>(ip)).is_valid()) {
                continue;
            }
            amrex::Real const u2 =
                ux[ip] * ux[ip] + uy[ip] * uy[ip] + uz[ip] * uz[ip];
            amrex::Real const gamma =
                std::sqrt(amrex::Real(1.0) + u2 / (c_m_per_s * c_m_per_s));
            int bin = static_cast<int>((z_data[ip] - z_lo_m) * inv_dz_bin);
            bin = amrex::min(amrex::max(bin, 0), kRreaCurrentProfileBins - 1);
            bins[static_cast<std::size_t>(bin)] +=
                charge_C * weight[ip] * uz[ip] / gamma;
        }
    }
#else
    amrex::ignore_unused(charge_C, z_lo_m, inv_dz_bin, bins);
#endif
}

std::vector<amrex::Real> fluid_current_profile_z(
    amrex::MultiFab const& ez,
    amrex::MultiFab const& sigma,
    amrex::Geometry const& geom)
{
    std::vector<amrex::Real> bins(kRreaCurrentProfileBins, amrex::Real(0.0));
#if (AMREX_SPACEDIM >= 2)
    auto const dx = geom.CellSizeArray();
    auto const plo = cell_index_origin(geom);
    amrex::Real const z_lo = geom.ProbLo(1);
    amrex::Real const inv_dz_bin =
        static_cast<amrex::Real>(kRreaCurrentProfileBins)
        / (geom.ProbHi(1) - geom.ProbLo(1));
    for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const ez_arr = ez.const_array(mfi);
        auto const sigma_arr = sigma.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            amrex::Real const z = plo[1]
                + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
            amrex::Real const sigma_value =
                amrex::max(sigma_arr(i, j, k), amrex::Real(0.0));
            int bin = static_cast<int>((z - z_lo) * inv_dz_bin);
            bin = amrex::min(amrex::max(bin, 0), kRreaCurrentProfileBins - 1);
            bins[static_cast<std::size_t>(bin)] +=
                sigma_value * ez_arr(i, j, k) * cell_volume_rz(geom, i, j);
        });
    }
#else
    amrex::ignore_unused(ez, sigma, geom);
#endif
    return bins;
}

}  // namespace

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

void RreaWarpXCoupling::MaybeWriteCdPlaneFlux(
    int step,
    amrex::Real time_s,
    bool force)
{
    if (!m_cd_plane_flux.Due(step, time_s, force)) {
        return;
    }
#if (AMREX_SPACEDIM < 2)
    amrex::Abort("RREA C&D plane diagnostics require an RZ build");
#else
    if (m_level_bindings.size() != 1U
        || m_level_bindings.front().efield_z == nullptr) {
        amrex::Abort(
            "RREA C&D plane diagnostics require one initialized cell-centered field level");
    }
    auto const& binding = m_level_bindings.front();
    auto const& geom = binding.geom;
    auto const& ez = *binding.efield_z;
    auto const& planes = m_cd_plane_flux.PlaneZ();
    std::size_t const plane_count = planes.size();
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    auto const domain = geom.Domain();
    int const radial_lo = domain.smallEnd(0);
    int const radial_hi = domain.bigEnd(0);
    int const axial_lo = domain.smallEnd(1);
    int const axial_hi = domain.bigEnd(1);

    // One primitive per rule, pinned by the field-gather stencil smoke --
    // do not re-derive the cell-center mapping or the edge clamp inline.
    std::vector<rrea::RreaAxialPlaneInterpolation> interpolation(plane_count);
    for (std::size_t p = 0; p < plane_count; ++p) {
        interpolation[p] = rrea::RreaAxialPlaneInterpolationFor(
            rrea::RreaCellCenteredGatherIndexCoordinate(
                planes[p], plo[1], dx[1], axial_lo),
            axial_lo, axial_hi);
    }

    std::vector<amrex::Real> core_total_sum(plane_count, amrex::Real(0.0));
    std::vector<amrex::Real> core_ambient_sum(plane_count, amrex::Real(0.0));
    std::vector<amrex::Real> core_area(plane_count, amrex::Real(0.0));
    for (amrex::MFIter mfi(ez); mfi.isValid(); ++mfi) {
        amrex::Box const& box = mfi.validbox();
        auto const arr = ez.const_array(mfi);
        int const i_begin = std::max(radial_lo, box.smallEnd(0));
        int const i_end = std::min(radial_hi, box.bigEnd(0));
#if (AMREX_SPACEDIM == 3)
        int const k_begin = box.smallEnd(2);
        int const k_end = box.bigEnd(2);
#else
        // Array4 retains a k index in an RZ/2-D build, but IntVect/Box does
        // not have a third spatial component.  The sole logical plane is k=0.
        int constexpr k_begin = 0;
        int constexpr k_end = 0;
#endif
        for (std::size_t p = 0; p < plane_count; ++p) {
            auto const sample_row = [&](int j, amrex::Real coefficient) {
                if (!(coefficient > amrex::Real(0.0))
                    || j < box.smallEnd(1) || j > box.bigEnd(1)) {
                    return;
                }
                for (int i = i_begin; i <= i_end; ++i) {
                    // pi cancels from every area-weighted mean.
                    amrex::Real const annulus_area = rrea::RreaCoreAnnulusArea(
                        i - radial_lo, plo[0], dx[0],
                        m_cd_plane_core_radius_m);
                    if (!(annulus_area > amrex::Real(0.0))) {
                        continue;
                    }
                    amrex::Real const r_center =
                        plo[0]
                        + (static_cast<amrex::Real>(i - radial_lo)
                              + amrex::Real(0.5))
                            * dx[0];
                    amrex::Real const ambient_ez =
                        RreaFieldInitializer::EvaluateBackgroundEz(
                            r_center, planes[p], m_advance_config.field_initializer);
                    for (int k = k_begin; k <= k_end; ++k) {
                        amrex::Real const weight = coefficient * annulus_area;
                        core_total_sum[p] += weight * arr(i, j, k);
                        core_ambient_sum[p] += weight * ambient_ez;
                        core_area[p] += weight;
                    }
                }
            };
            auto const& location = interpolation[p];
            if (location.lower == location.upper) {
                sample_row(location.lower, amrex::Real(1.0));
            } else {
                sample_row(location.lower, amrex::Real(1.0) - location.upper_weight);
                sample_row(location.upper, location.upper_weight);
            }
        }
    }

    auto global_flux = m_cd_plane_flux.Accumulator().Flatten();
    if (global_flux.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())
        || plane_count > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        amrex::Abort("RREA C&D plane diagnostic reduction size overflows int");
    }
    amrex::ParallelDescriptor::ReduceRealSum(
        global_flux.data(), static_cast<int>(global_flux.size()));
    amrex::ParallelDescriptor::ReduceRealSum(
        core_total_sum.data(), static_cast<int>(plane_count));
    amrex::ParallelDescriptor::ReduceRealSum(
        core_ambient_sum.data(), static_cast<int>(plane_count));
    amrex::ParallelDescriptor::ReduceRealSum(
        core_area.data(), static_cast<int>(plane_count));

    static std::string const header =
        "format_version,write_index,step,time_s,plane_index,altitude_m,"
        "all_tracked_up_weight,all_tracked_down_weight,"
        "local_runaway_up_weight,local_runaway_down_weight,"
        "e_ge_1mev_up_weight,e_ge_1mev_down_weight,"
        "local_runaway_up_r_weighted_m,local_runaway_down_r_weighted_m,"
        "local_runaway_up_r2_weighted_m2,local_runaway_down_r2_weighted_m2,"
        "core_total_ez_v_per_m,core_ambient_ez_v_per_m,"
        "core_field_perturbation_fraction";
    std::string const path = join_path(m_output_dir, "rrea_cd_plane_flux.csv");
    if (!m_cd_plane_stream_initialized) {
        collective_create_dir_all(m_output_dir);
        if (amrex::ParallelDescriptor::IOProcessor()) {
            bool const exists = amrex::FileExists(path);
            if (m_cd_plane_flux.WriteCount() == 0U) {
                if (exists && std::filesystem::file_size(path) != 0U) {
                    amrex::Abort(
                        "fresh RREA C&D plane stream refuses to overwrite a non-empty CSV");
                }
                std::ofstream fresh(path, std::ios::trunc);
                if (!fresh) {
                    amrex::FileOpenFailed(path);
                }
                fresh << header << '\n';
                fresh.flush();
                if (!fresh) {
                    amrex::Abort("RREA failed initializing C&D plane CSV: " + path);
                }
            } else {
                if (!exists) {
                    amrex::Abort(
                        "restart checkpoint records C&D plane rows but the append CSV is missing");
                }
                std::ifstream existing(path);
                if (!existing) {
                    amrex::FileOpenFailed(path);
                }
                std::string first_line;
                std::getline(existing, first_line);
                if (!first_line.empty() && first_line.back() == '\r') {
                    first_line.pop_back();
                }
                if (first_line != header) {
                    amrex::Abort("RREA C&D plane CSV header is not format v1");
                }
                std::uint64_t row_count = 0;
                std::string row;
                while (std::getline(existing, row)) {
                    if (!row.empty() && row.back() == '\r') {
                        row.pop_back();
                    }
                    if (!row.empty()) {
                        ++row_count;
                    }
                }
                std::uint64_t const expected_rows =
                    m_cd_plane_flux.WriteCount()
                    * static_cast<std::uint64_t>(plane_count);
                if (row_count != expected_rows) {
                    amrex::Abort(
                        "RREA C&D plane CSV row count does not match checkpointed write count");
                }
            }
        }
        m_cd_plane_stream_initialized = true;
    }

    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ofstream output(path, std::ios::app);
        if (!output) {
            amrex::FileOpenFailed(path);
        }
        for (std::size_t p = 0; p < plane_count; ++p) {
            if (!(core_area[p] > amrex::Real(0.0))) {
                amrex::Abort("RREA C&D plane core field average has zero area");
            }
            amrex::Real const total_ez = core_total_sum[p] / core_area[p];
            amrex::Real const ambient_ez = core_ambient_sum[p] / core_area[p];
            amrex::Real const perturbation = std::abs(total_ez - ambient_ez)
                / std::max(std::abs(ambient_ez), amrex::Real(1.0e-30));
            std::size_t const base = p * RreaPlaneFluxValuesPerPlane;
            output << std::setprecision(17)
                   << 1 << ','
                   << m_cd_plane_flux.WriteCount() << ','
                   << step << ',' << time_s << ',' << p << ','
                   << ProfileAltitudeMslAtZ(planes[p]);
            for (std::size_t value = 0; value < RreaPlaneFluxValuesPerPlane; ++value) {
                output << ',' << global_flux[base + value];
            }
            output << ',' << total_ez
                   << ',' << ambient_ez
                   << ',' << perturbation << '\n';
        }
        output.flush();
        if (!output) {
            amrex::Abort("RREA failed appending C&D plane CSV: " + path);
        }
    }
    m_cd_plane_flux.MarkWritten(step, time_s);
#endif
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
    // Photon and positron
    // population grids are captured per frame alongside the electron map so
    // a species video (e-/e+/gamma) can be rendered later.  The same video
    // energy threshold applies to the photon energy and the positron kinetic
    // energy; disabled species leave all-zero arrays so the frame layout is
    // uniform.
    std::vector<amrex::Real> photon_weight_grid(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> positron_weight_grid(cell_count, amrex::Real(0.0));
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
    static constexpr amrex::Real electron_rest_energy_eV = kRreaElectronRestEnergyEv;
    static constexpr amrex::Real c_m_per_s = kRreaSpeedOfLightMPerS;
    for (WarpXParIter pti(electrons, 0); pti.isValid(); ++pti) {
        auto& tile = pti.GetParticleTile();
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
            // Soft-deleted macroparticles keep their attribute slots until the
            // next compaction, so an unguarded sum counts particles the engine
            // has already removed and inflates the frame population.
            if (!tile.id(static_cast<int>(ip)).is_valid()) {
                continue;
            }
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

    // Photon and positron population grids. Bin
    // by macro weight exactly like the electron map; photon "energy" is the
    // proper-velocity magnitude (stored in eV), positron kinetic energy uses
    // the same relativistic reconstruction as the electron loop.
    auto bin_species_weight = [&](
        std::string const& species_name,
        bool massless,
        std::vector<amrex::Real>& out_grid) {
        auto& container =
            warpx.GetPartContainer().GetParticleContainerFromName(species_name);
        for (WarpXParIter pti(container, 0); pti.isValid(); ++pti) {
            auto& tile = pti.GetParticleTile();
            auto& attribs = pti.GetAttribs();
            auto const* const r_data = attribs[PIdx::r].dataPtr();
            auto const* const z_data = attribs[PIdx::z].dataPtr();
            auto const* const w_data = attribs[PIdx::w].dataPtr();
            auto const* const ux_data = attribs[PIdx::ux].dataPtr();
            auto const* const uy_data = attribs[PIdx::uy].dataPtr();
            auto const* const uz_data = attribs[PIdx::uz].dataPtr();
            long const np = pti.numParticles();
            for (long ip = 0; ip < np; ++ip) {
                // Same soft-delete guard as the electron frame loop above.
                if (!tile.id(static_cast<int>(ip)).is_valid()) {
                    continue;
                }
                amrex::Real const r = r_data[ip];
                amrex::Real const z = z_data[ip];
                if (r < r_min_m || r >= r_max_m || z < z_min_m || z >= z_max_m) {
                    continue;
                }
                amrex::Real const u2 = ux_data[ip] * ux_data[ip]
                    + uy_data[ip] * uy_data[ip]
                    + uz_data[ip] * uz_data[ip];
                amrex::Real energy_eV;
                if (massless) {
                    energy_eV = std::sqrt(u2);
                } else {
                    amrex::Real const gamma = std::sqrt(
                        amrex::Real(1.0) + u2 / (c_m_per_s * c_m_per_s));
                    energy_eV =
                        (gamma - amrex::Real(1.0)) * electron_rest_energy_eV;
                }
                if (energy_eV < m_video_diag_energy_threshold_eV) {
                    continue;
                }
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
                out_grid[static_cast<std::size_t>(iz) * nr + ir] += w_data[ip];
            }
        }
    };
    bin_species_weight(m_photon_species_name, /*massless=*/true,
                       photon_weight_grid);
    bin_species_weight(m_positron_species_name, /*massless=*/false,
                       positron_weight_grid);
#else
    amrex::Abort("RREA video diagnostic currently supports WarpX RZ builds only");
#endif

    auto const dx = binding.geom.CellSizeArray();
    auto const plo = cell_index_origin(binding.geom);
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
            // Weight by RZ overlap volume, as the positive-ion grid above does
            // and as the field_moments block a few lines up already does.  Cell
            // volume scales as 2*pi*r*dr*dz, so accumulating one count per cell
            // over-weights small-radius cells relative to the volume they
            // actually represent and biases the displayed |E| toward the axis.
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
                    field_volume_sum[out_index] += abs_e_kvpm * overlap_volume;
                    field_volume[out_index] += overlap_volume;
                }
            }
        });
    }

    global_vector_sum(electron_weight);
    global_vector_sum(photon_weight_grid);
    global_vector_sum(positron_weight_grid);
    global_vector_sum(positive_ion_density_volume_sum);
    global_vector_sum(positive_ion_volume);
    global_vector_sum(field_volume_sum);
    global_vector_sum(field_volume);
    // Batch the frame moment scalars into one
    // array allreduce per op type instead of ~28 scalar allreduces per frame.
    particle_moments.macro_count = global_count_sum(particle_moments.macro_count);
    {
        std::vector<amrex::Real> moment_sums = {
            particle_moments.weight,
            particle_moments.r_sum,
            particle_moments.r2_sum,
            particle_moments.z_sum,
            particle_moments.z2_sum,
            particle_moments.kinetic_sum_eV,
            particle_moments.uz_over_u_sum,
            particle_moments.radial_over_u_sum,
            particle_moments.abs_ur_over_abs_uz_sum,
            particle_moments.positive_uz_weight,
            particle_moments.negative_uz_weight,
            field_moments.volume,
            field_moments.abs_er_volume_sum,
            field_moments.abs_ez_volume_sum,
            field_moments.abs_e_volume_sum,
            field_moments.er_over_ez_volume_sum};
        global_vector_sum(moment_sums);
        std::size_t moment_index = 0;
        particle_moments.weight = moment_sums[moment_index++];
        particle_moments.r_sum = moment_sums[moment_index++];
        particle_moments.r2_sum = moment_sums[moment_index++];
        particle_moments.z_sum = moment_sums[moment_index++];
        particle_moments.z2_sum = moment_sums[moment_index++];
        particle_moments.kinetic_sum_eV = moment_sums[moment_index++];
        particle_moments.uz_over_u_sum = moment_sums[moment_index++];
        particle_moments.radial_over_u_sum = moment_sums[moment_index++];
        particle_moments.abs_ur_over_abs_uz_sum = moment_sums[moment_index++];
        particle_moments.positive_uz_weight = moment_sums[moment_index++];
        particle_moments.negative_uz_weight = moment_sums[moment_index++];
        field_moments.volume = moment_sums[moment_index++];
        field_moments.abs_er_volume_sum = moment_sums[moment_index++];
        field_moments.abs_ez_volume_sum = moment_sums[moment_index++];
        field_moments.abs_e_volume_sum = moment_sums[moment_index++];
        field_moments.er_over_ez_volume_sum = moment_sums[moment_index++];
        std::vector<amrex::Real> moment_maxes = {
            particle_moments.max_r,
            particle_moments.max_z,
            field_moments.max_abs_er,
            field_moments.max_abs_ez,
            field_moments.max_abs_e,
            field_moments.max_er_over_ez};
        global_vector_max(moment_maxes);
        particle_moments.max_r = moment_maxes[0];
        particle_moments.max_z = moment_maxes[1];
        field_moments.max_abs_er = moment_maxes[2];
        field_moments.max_abs_ez = moment_maxes[3];
        field_moments.max_abs_e = moment_maxes[4];
        field_moments.max_er_over_ez = moment_maxes[5];
    }
    particle_moments.min_r = global_real_min(particle_moments.min_r);
    particle_moments.min_z = global_real_min(particle_moments.min_z);
    if (particle_moments.weight <= amrex::Real(0.0)) {
        particle_moments.min_r = amrex::Real(0.0);
        particle_moments.max_r = amrex::Real(0.0);
        particle_moments.min_z = amrex::Real(0.0);
        particle_moments.max_z = amrex::Real(0.0);
    }

    std::vector<amrex::Real> electron_density(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> photon_density(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> positron_density(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> positive_ion_density(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> abs_e_kvpm(cell_count, amrex::Real(0.0));
    amrex::Real total_energetic_weight = amrex::Real(0.0);
    amrex::Real total_photon_weight = amrex::Real(0.0);
    amrex::Real total_positron_weight = amrex::Real(0.0);
    amrex::Real max_density = amrex::Real(0.0);
    amrex::Real max_photon_density = amrex::Real(0.0);
    amrex::Real max_positron_density = amrex::Real(0.0);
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
                photon_density[index] = photon_weight_grid[index] / bin_volume;
                positron_density[index] =
                    positron_weight_grid[index] / bin_volume;
            }
            if (positive_ion_volume[index] > amrex::Real(0.0)) {
                positive_ion_density[index] =
                    positive_ion_density_volume_sum[index] / positive_ion_volume[index];
            }
            if (field_volume[index] > amrex::Real(0.0)) {
                abs_e_kvpm[index] = field_volume_sum[index] / field_volume[index];
            }
            total_energetic_weight += electron_weight[index];
            total_photon_weight += photon_weight_grid[index];
            total_positron_weight += positron_weight_grid[index];
            max_density = amrex::max(max_density, electron_density[index]);
            max_photon_density =
                amrex::max(max_photon_density, photon_density[index]);
            max_positron_density =
                amrex::max(max_positron_density, positron_density[index]);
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
        if (!m_video_stream_initialized && m_video_frame_write_count > 0) {
            // Restarted run: the checkpoint restored an already-advanced frame
            // counter, so the stream files hold earlier frames.  Re-running
            // the truncating initialization would destroy them; verify the
            // binary stream is present and resume in append mode instead.
            if (amrex::ParallelDescriptor::IOProcessor()) {
                std::ifstream existing(
                    join_path(m_video_diag_output_dir, "video_frames.bin"),
                    std::ios::binary);
                if (!existing) {
                    amrex::Abort(
                        "RREA video restart: video_frames.bin is missing from "
                        + m_video_diag_output_dir
                        + " although the checkpoint records "
                        + std::to_string(m_video_frame_write_count)
                        + " already-written frames");
                }
            }
            m_video_stream_initialized = true;
        }
        if (!m_video_stream_initialized) {
            collective_create_dir_all(m_video_diag_output_dir);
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
                        << "min_abs_E_kVpm,max_abs_E_kVpm,"
                        << "total_photon_ge_threshold_weight,"
                        << "max_photon_ge_threshold_density_m3,"
                        << "total_positron_ge_threshold_weight,"
                        << "max_positron_ge_threshold_density_m3,"
                        // video-v4 frames are variable length, so these two
                        // columns ARE the frame index: the reader seeks here
                        // and the restart trim truncates to
                        // offset+length of the last checkpointed frame.
                        << "byte_offset,byte_length\n";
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
                            << "  \"format\": \"rrea_video_frames_binary_v4\",\n"
                            << "  \"array_order\": \"z_major_r_minor\",\n"
                            // Photon/positron
                            // population grids appended (append-only order so
                            // name-based readers of the v2 arrays are
                            // unaffected; the renderer derives its frame
                            // stride from this list).
                            << "  \"arrays_per_frame\": [\"n_energetic_e_ge_threshold_m3\", \"n_positive_ion_m3\", \"abs_E_kVpm\", \"n_photon_ge_threshold_m3\", \"n_positron_ge_threshold_m3\"],\n"
                            // The frame payload is float32 regardless of the
                            // build's amrex::Real: v4 narrows on write.
                            << "  \"real_size_bytes\": "
                            << rrea::video::frame_codec_itemsize << ",\n"
                            << "  \"nr\": " << nr << ",\n"
                            << "  \"nz\": " << nz << ",\n"
                            << "  \"r_min_m\": " << r_min_m << ",\n"
                            << "  \"r_max_m\": " << r_max_m << ",\n"
                            << "  \"z_min_m\": " << z_min_m << ",\n"
                            << "  \"z_max_m\": " << z_max_m << ",\n"
                            << "  \"altitude_msl_at_z0_m\": " << m_profile_altitude_msl_at_z0_m << ",\n"
                            << "  \"field_taper_r_start_m\": "
                            << m_advance_config.field_initializer.taper_r_start_m << ",\n"
                            << "  \"field_taper_r_end_m\": "
                            << m_advance_config.field_initializer.taper_r_end_m << ",\n"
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
                            << m_advance_config.fluid.positive_ion_reduced_mobility_stp_m2_per_vs << ",\n"
                            << "  \"negative_ion_reduced_mobility_stp_m2_per_vs\": "
                            << m_advance_config.fluid.negative_ion_reduced_mobility_stp_m2_per_vs << ",\n"
                            << "  \"ion_mobility_density_ratio_floor\": "
                            << m_advance_config.fluid.ion_mobility_density_ratio_floor << ",\n"
                            << "  \"ion_drift_cfl\": "
                            << m_advance_config.fluid.ion_drift_cfl << ",\n"
                            << "  \"frame_schedule_file\": \""
                            << json_escape(m_video_diag_frame_schedule_path) << "\",\n"
                             << "  \"cloud_current_closure\": "
                             << (m_cloud_current_closure ? 1 : 0) << ",\n"
                            << "  \"case_id\": \"" << json_escape(m_case_id) << "\"\n"
                            << "}\n";
                }
            }
            m_video_stream_initialized = true;
        }

        std::uint64_t frame_byte_offset = 0;
        std::uint64_t frame_byte_length = 0;
        if (amrex::ParallelDescriptor::IOProcessor()) {
            {
                // video-v4: one shuffled, deflated float32 blob per frame
                // (rrea::video::EncodeFrame states the encoding).  The offset
                // is taken from the stream BEFORE the write and the length
                // after, so the two metadata columns index this exact blob
                // even if a previous restart trimmed the file.
                std::vector<unsigned char> blob;
                rrea::video::EncodeFrame(
                    {electron_density.data(), positive_ion_density.data(),
                     abs_e_kvpm.data(), photon_density.data(),
                     positron_density.data()},
                    electron_density.size(), blob);

                std::ofstream frames(
                    join_path(m_video_diag_output_dir, "video_frames.bin"),
                    std::ios::binary | std::ios::app);
                if (!frames) {
                    amrex::FileOpenFailed(join_path(m_video_diag_output_dir, "video_frames.bin"));
                }
                frame_byte_offset =
                    static_cast<std::uint64_t>(frames.tellp());
                frames.write(
                    reinterpret_cast<char const*>(blob.data()),
                    static_cast<std::streamsize>(blob.size()));
                if (!frames) {
                    amrex::Abort(
                        "rrea video-v4: short write appending a frame to "
                        "video_frames.bin -- every later byte_offset would be "
                        "wrong, so refusing to continue");
                }
                frame_byte_length = static_cast<std::uint64_t>(blob.size());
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
                         << max_abs_e << ","
                         << total_photon_weight << ","
                         << max_photon_density << ","
                         << total_positron_weight << ","
                         << max_positron_density << ","
                         << frame_byte_offset << ","
                         << frame_byte_length << "\n";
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
    auto const particle_weight_stats = species_weight_statistics(
        {m_seed_species_name, m_photon_species_name, m_positron_species_name});
    amrex::Real const n_kinetic_e_real = particle_weight_stats[0].total_weight;
    amrex::Real const n_kinetic_e_ge_1mev_real =
        electron_species_weight_above_energy(m_seed_species_name, amrex::Real(1.0e6));
    // Near-cutoff band census.  Every "low" bucket in this file is defined
    // relative to the selected transport cutoff, so weight sitting just above
    // it is invisible inside the undifferentiated kinetic bucket. The 100-keV
    // probe is near the runaway-energy scale for the profiled fields, so its
    // complement is the weight
    // that is transported but NOT runaway-capable, which is what a rise in
    // the cutoff removes first.  A probe at or below the cutoff would return
    // the species total and measure nothing; keeping the energy in the column
    // name rather than a deck knob means changing it creates a distinct column.
    amrex::Real const n_kinetic_e_ge_100kev_real =
        electron_species_weight_above_energy(m_seed_species_name, amrex::Real(1.0e5));
    amrex::Real const n_positron_ge_100kev_real =
        electron_species_weight_above_energy(m_positron_species_name, amrex::Real(1.0e5));
    amrex::Real const n_photon_real = particle_weight_stats[1].total_weight;
    amrex::Real const n_positron_real = particle_weight_stats[2].total_weight;
    amrex::Real const n_inst_e_real = n_kinetic_e_real + n_low_e_real;
    // Gather all per-append scalar counters into
    // two array allreduces (long-sum, real-sum) instead of sequential scalar
    // allreduces.  Elementwise arithmetic is unchanged; the unpack order below
    // matches the initializer order exactly.
    std::vector<amrex::Long> batched_counts = {
        static_cast<amrex::Long>(m_kinetic_secondary_electron_count),
        static_cast<amrex::Long>(m_photon_created_count),
        static_cast<amrex::Long>(m_ledger.photon_interaction_count),
        static_cast<amrex::Long>(m_ledger.electron_brems_photon_count),
        static_cast<amrex::Long>(m_positron_created_count),
        static_cast<amrex::Long>(m_ledger.compton_interaction_count),
        static_cast<amrex::Long>(m_ledger.photoelectric_interaction_count),
        static_cast<amrex::Long>(m_ledger.pair_production_count),
        static_cast<amrex::Long>(m_ledger.pair_nuclear_count),
        static_cast<amrex::Long>(m_ledger.pair_triplet_count),
        static_cast<amrex::Long>(m_ledger.positron_thermalized_count),
        static_cast<amrex::Long>(m_ledger.positron_bhabha_event_count),
        static_cast<amrex::Long>(m_ledger.positron_brems_event_count),
        static_cast<amrex::Long>(m_positron_annihilation_count),
        static_cast<amrex::Long>(m_positron_annihilation_at_rest_count),
        static_cast<amrex::Long>(m_positron_annihilation_in_flight_count),
        static_cast<amrex::Long>(m_ledger.hard_moller_event_count)};
    global_vector_long_sum(batched_counts);
    std::size_t batched_count_index = 0;
    auto next_batched_count = [&]() {
        return static_cast<std::uint64_t>(batched_counts[batched_count_index++]);
    };
    std::vector<amrex::Real> batched_sums = {
        m_kinetic_secondary_weight,
        m_photon_created_weight,
        m_ledger.photon_interaction_weight,
        m_ledger.total_brems_photon_energy_eV,
        m_ledger.photon_continuous_soft_brems_energy_eV,
        m_ledger.transport_ionization_weight,
        m_ion_pair_source_weight,
        m_ion_pair_source_z_weighted_m,
        m_ledger.transport_low_secondary_weight,
        m_ledger.transport_kinetic_secondary_weight,
        m_ledger.transport_energy_loss_eV,
        m_positron_created_weight,
        m_ledger.compton_interaction_weight,
        m_ledger.photoelectric_interaction_weight,
        m_ledger.pair_production_weight,
        m_ledger.pair_nuclear_weight,
        m_ledger.pair_triplet_weight,
        m_ledger.pair_recoil_electron_energy_eV,
        m_ledger.pair_local_deposit_energy_eV,
        m_ledger.photon_seeded_electron_weight,
        m_ledger.photon_seeded_positron_weight,
        m_ledger.photon_seeded_kinetic_electron_weight,
        m_ledger.photon_seeded_low_electron_weight,
        m_ledger.photon_seeded_kinetic_positron_weight,
        m_ledger.photon_seeded_below_cutoff_positron_weight,
        m_ledger.photon_absorbed_energy_eV,
        m_ledger.positron_transport_energy_loss_eV,
        m_positron_annihilation_photon_energy_eV};
    global_vector_sum(batched_sums);
    std::size_t batched_sum_index = 0;
    auto next_batched_sum = [&]() {
        return batched_sums[batched_sum_index++];
    };
    std::uint64_t const global_kinetic_secondary_electron_count = next_batched_count();
    std::uint64_t const global_photon_created_count = next_batched_count();
    std::uint64_t const global_photon_interaction_count = next_batched_count();
    std::uint64_t const global_electron_brems_photon_count = next_batched_count();
    std::uint64_t const global_positron_created_count = next_batched_count();
    std::uint64_t const global_compton_interaction_count = next_batched_count();
    std::uint64_t const global_photoelectric_interaction_count = next_batched_count();
    std::uint64_t const global_pair_production_count = next_batched_count();
    std::uint64_t const global_pair_nuclear_count = next_batched_count();
    std::uint64_t const global_pair_triplet_count = next_batched_count();
    std::uint64_t const global_positron_thermalized_count = next_batched_count();
    std::uint64_t const global_positron_bhabha_event_count = next_batched_count();
    std::uint64_t const global_positron_brems_event_count = next_batched_count();
    std::uint64_t const global_positron_annihilation_count = next_batched_count();
    std::uint64_t const global_positron_annihilation_at_rest_count = next_batched_count();
    std::uint64_t const global_positron_annihilation_in_flight_count = next_batched_count();
    std::uint64_t const global_hard_moller_event_count = next_batched_count();
    amrex::Real const global_kinetic_secondary_weight = next_batched_sum();
    amrex::Real const global_photon_created_weight = next_batched_sum();
    amrex::Real const global_photon_interaction_weight = next_batched_sum();
    amrex::Real const global_total_brems_photon_energy_eV = next_batched_sum();
    amrex::Real const global_photon_continuous_soft_brems_energy_eV = next_batched_sum();
    amrex::Real const global_transport_ionization_weight = next_batched_sum();
    amrex::Real const global_ion_pair_source_weight = next_batched_sum();
    amrex::Real const global_ion_pair_source_z_weighted_m = next_batched_sum();
    amrex::Real const global_transport_low_secondary_weight = next_batched_sum();
    amrex::Real const global_transport_kinetic_secondary_weight = next_batched_sum();
    amrex::Real const global_transport_energy_loss_eV = next_batched_sum();
    amrex::Real const global_positron_created_weight = next_batched_sum();
    amrex::Real const global_compton_interaction_weight = next_batched_sum();
    amrex::Real const global_photoelectric_interaction_weight = next_batched_sum();
    amrex::Real const global_pair_production_weight = next_batched_sum();
    amrex::Real const global_pair_nuclear_weight = next_batched_sum();
    amrex::Real const global_pair_triplet_weight = next_batched_sum();
    amrex::Real const global_pair_recoil_electron_energy_eV = next_batched_sum();
    amrex::Real const global_pair_local_deposit_energy_eV = next_batched_sum();
    amrex::Real const global_photon_seeded_electron_weight = next_batched_sum();
    amrex::Real const global_photon_seeded_positron_weight = next_batched_sum();
    amrex::Real const global_photon_seeded_kinetic_electron_weight = next_batched_sum();
    amrex::Real const global_photon_seeded_low_electron_weight = next_batched_sum();
    amrex::Real const global_photon_seeded_kinetic_positron_weight = next_batched_sum();
    amrex::Real const global_photon_seeded_below_cutoff_positron_weight = next_batched_sum();
    amrex::Real const global_photon_absorbed_energy_eV = next_batched_sum();
    amrex::Real const global_positron_transport_energy_loss_eV = next_batched_sum();
    amrex::Real const global_positron_annihilation_photon_energy_eV = next_batched_sum();
    if (batched_count_index != batched_counts.size()
        || batched_sum_index != batched_sums.size()) {
        amrex::Abort("RREA reduced-diagnostic registry index mismatch");
    }
    amrex::Real const n_cumulative_e_created =
        m_injected_physical_weight
        + global_transport_low_secondary_weight
        + global_transport_kinetic_secondary_weight;
    amrex::Real const max_ne_low = max_field(fluid.LowElectronDensity());
    amrex::Real const max_sigma = max_field(fluid.Conductivity());
    amrex::Real const min_tau_m = min_field(fluid.MaxwellTime());
    auto const& field_init = m_advance_config.field_initializer;
    amrex::Real const e0_abs = std::abs(field_init.ez_acceleration_v_per_m);
    // The field_fraction_*_accel_region columns cover only where the ambient
    // field is imposed: the profile-active band when an altitude profile is
    // loaded (else z <= acceleration_z_max_m), inside the taper core.  The
    // taper fade and the profile's vertical nulls are ~0-ambient geometry from
    // t=0, so including them floors min/p10 and reads as instant screening.
    bool const profile_band_valid =
        std::isfinite(static_cast<double>(m_profile_active_z_min_m))
        && std::isfinite(static_cast<double>(m_profile_active_z_max_m))
        && m_profile_active_z_max_m > m_profile_active_z_min_m;
    auto const field_metrics = acceleration_field_metrics_rz(
        *m_level_bindings[0].efield_z,
        geom0,
        e0_abs,
        profile_band_valid ? m_profile_active_z_min_m : amrex::Real(0.0),
        profile_band_valid ? m_profile_active_z_max_m
                           : amrex::Real(field_init.acceleration_z_max_m),
        field_init.TaperActive()
            ? amrex::Real(field_init.taper_r_start_m)
            : std::numeric_limits<amrex::Real>::infinity());
    // Realized E/N over the same acceleration region as the field-fraction
    // columns; always on so the production closure band stays visible.
    auto const en_metrics = en_td_region_metrics_rz(
        *m_level_bindings[0].efield_x,
        *m_level_bindings[0].efield_z,
        m_level_bindings[0].density_ratio,
        amrex::Real(m_advance_config.fluid.transport_density_ratio),
        fluid.LowElectronDensity(),
        m_events->LowElectronSourceRate(0),
        geom0,
        profile_band_valid ? m_profile_active_z_min_m : amrex::Real(0.0),
        profile_band_valid ? m_profile_active_z_max_m
                           : amrex::Real(field_init.acceleration_z_max_m),
        field_init.TaperActive()
            ? amrex::Real(field_init.taper_r_start_m)
            : std::numeric_limits<amrex::Real>::infinity());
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
    std::vector<std::pair<std::string, amrex::Real>> extra_metrics;
    extra_metrics.reserve(64);
    // Global vertical current moments [A*m]
    // for offline radio-waveform reconstruction.  The fluid conduction
    // moment is integral sigma*Ez dV over the whole domain (sigma already
    // sums the low-energy electron and both ion drift channels); the kinetic
    // moments are exact per-macro sums q*w*v_z over every energy, so the
    // >=1 MeV column directly validates the offline -e*N*<beta_z>*c
    // approximation.  Diagnostics only; nothing feeds back into the physics.
    std::vector<amrex::Real> current_profile_fluid;
    std::vector<amrex::Real> current_profile_kinetic_e;
    std::vector<amrex::Real> current_profile_positron;
    amrex::Real current_profile_z_lo = amrex::Real(0.0);
    amrex::Real current_profile_z_hi = amrex::Real(0.0);
    {
        static constexpr amrex::Real elementary_charge_C = amrex::Real(rrea::qe);
        static constexpr amrex::Real electron_rest_energy_eV = kRreaElectronRestEnergyEv;
        auto const global_ohmic = ohmic_discharge_metrics_rz(
            *m_level_bindings[0].efield_z,
            fluid.Conductivity(),
            geom0,
            geom0.ProbLo(1),
            geom0.ProbHi(1),
            std::numeric_limits<amrex::Real>::max());
        extra_metrics.emplace_back(
            "global_jz_fluid_A_m",
            global_ohmic.mean_sigma_ez_A_per_m2 * global_ohmic.volume_m3);
        extra_metrics.emplace_back(
            "fluid_current_rms_r_m", global_ohmic.fluid_current_rms_r_m);
        extra_metrics.emplace_back(
            "fluid_current_rms_z_m", global_ohmic.fluid_current_rms_z_m);
        extra_metrics.emplace_back(
            "global_jz_kinetic_e_A_m",
            species_current_moment_z_A_m(
                m_seed_species_name,
                -elementary_charge_C,
                electron_rest_energy_eV,
                amrex::Real(0.0)));
        extra_metrics.emplace_back(
            "global_jz_kinetic_e_ge_1MeV_A_m",
            species_current_moment_z_A_m(
                m_seed_species_name,
                -elementary_charge_C,
                electron_rest_energy_eV,
                amrex::Real(1.0e6)));
        extra_metrics.emplace_back(
            "global_jz_positron_A_m",
            species_current_moment_z_A_m(
                m_positron_species_name,
                elementary_charge_C,
                electron_rest_energy_eV,
                amrex::Real(0.0)));
        // Z-binned partial sums of the same moments, with one batched allreduce
        // for all three components.
        current_profile_z_lo = geom0.ProbLo(1);
        current_profile_z_hi = geom0.ProbHi(1);
        amrex::Real const inv_dz_bin =
            static_cast<amrex::Real>(kRreaCurrentProfileBins)
            / (current_profile_z_hi - current_profile_z_lo);
        current_profile_fluid = fluid_current_profile_z(
            *m_level_bindings[0].efield_z, fluid.Conductivity(), geom0);
        current_profile_kinetic_e.assign(kRreaCurrentProfileBins, amrex::Real(0.0));
        current_profile_positron.assign(kRreaCurrentProfileBins, amrex::Real(0.0));
        species_current_profile_z(
            m_seed_species_name, -elementary_charge_C,
            current_profile_z_lo, inv_dz_bin, current_profile_kinetic_e);
        species_current_profile_z(
            m_positron_species_name, elementary_charge_C,
            current_profile_z_lo, inv_dz_bin, current_profile_positron);
        std::vector<amrex::Real> all_bins;
        all_bins.reserve(3 * kRreaCurrentProfileBins);
        for (auto const* vec : {&current_profile_fluid,
                                &current_profile_kinetic_e,
                                &current_profile_positron}) {
            all_bins.insert(all_bins.end(), vec->begin(), vec->end());
        }
        amrex::ParallelDescriptor::ReduceRealSum(
            all_bins.data(), static_cast<int>(all_bins.size()));
        std::copy(all_bins.begin(),
                  all_bins.begin() + kRreaCurrentProfileBins,
                  current_profile_fluid.begin());
        std::copy(all_bins.begin() + kRreaCurrentProfileBins,
                  all_bins.begin() + 2 * kRreaCurrentProfileBins,
                  current_profile_kinetic_e.begin());
        std::copy(all_bins.begin() + 2 * kRreaCurrentProfileBins,
                  all_bins.end(),
                  current_profile_positron.begin());
    }
    // Seam ownership invariant: every seam/cell sample must have exactly one
    // valid-box owner across ranks, including nonperiodic z boundaries.
    if (m_gather_fab_cache_valid) {
        auto const prob_lo = geom0.ProbLoArray();
        auto const prob_hi = geom0.ProbHiArray();
        auto const dx = geom0.CellSizeArray();
        amrex::Real const audit_r_m = prob_lo[0] + amrex::Real(0.5) * dx[0];
        std::array<amrex::Real, 4> const audit_z_m = {
            prob_lo[1],
            prob_hi[1],
            prob_lo[1] + amrex::Real(0.5) * dx[1],
            prob_hi[1] - amrex::Real(0.5) * dx[1]};
        std::vector<amrex::Long> periodic_field_sample_owner_counts(4, 0);
        for (std::size_t index = 0; index < audit_z_m.size(); ++index) {
            RreaFieldSample sample;
            if (TryGatherFieldRZOnThisRank(
                    0,
                    audit_r_m,
                    audit_z_m[index],
                    /*allow_ghost_anchor=*/false,
                    sample)) {
                periodic_field_sample_owner_counts[index] = 1;
            }
        }
        global_vector_long_sum(periodic_field_sample_owner_counts);
        if (std::any_of(
                periodic_field_sample_owner_counts.begin(),
                periodic_field_sample_owner_counts.end(),
                [](amrex::Long count) { return count != 1; })) {
            amrex::Abort(
                "RREA periodic field-gather audit did not find exactly one valid-box "
                "owner for every seam/cell sample");
        }
    }

    amrex::Real const photon_alive_energy_eV = photon_species_energy(m_photon_species_name);
    std::vector<amrex::Real> photon_ledger_flows = {
        // External photon injection is absent; keep its zero flow explicit.
        amrex::Real(0.0),
        m_ledger.photon_escaped_energy_eV,
        m_ledger.photon_to_charged_energy_eV,
        m_ledger.photon_local_deposit_energy_eV};
    global_vector_sum(photon_ledger_flows);
    RreaPhotonLedgerFlows const photon_ledger{
        m_initial_photon_alive_energy_eV,
        photon_ledger_flows[0],
        global_total_brems_photon_energy_eV,
        global_positron_annihilation_photon_energy_eV,
        photon_alive_energy_eV,
        photon_ledger_flows[1],
        photon_ledger_flows[2],
        photon_ledger_flows[3]};
    amrex::Real const photon_ledger_left_eV = photon_ledger.SourceEv();
    amrex::Real const photon_ledger_right_eV = photon_ledger.SinkEv();
    amrex::Real const photon_ledger_residual_eV = photon_ledger.ResidualEv();
    amrex::Real const photon_ledger_relative_residual =
        photon_ledger.RelativeResidual();
    constexpr amrex::Real kPhotonLedgerRelativeResidualMax = amrex::Real(1.0e-8);
    if (!std::isfinite(static_cast<double>(photon_ledger_relative_residual))
        || photon_ledger_relative_residual > kPhotonLedgerRelativeResidualMax) {
        std::ostringstream message;
        message << std::setprecision(17)
                << "RREA photon transport ledger failed "
                << "the collective relative-residual gate at step=" << step
                << ", time_s=" << time_s
                << ": relative_residual=" << photon_ledger_relative_residual
                << ", limit=" << kPhotonLedgerRelativeResidualMax
                << ", residual_eV=" << photon_ledger_residual_eV
                << ", source_throughput_eV=" << photon_ledger_left_eV
                << ", sink_throughput_eV=" << photon_ledger_right_eV
                << ", initial_alive_eV=" << m_initial_photon_alive_energy_eV
                << ", external_injected_eV=" << photon_ledger_flows[0]
                << ", brems_created_eV=" << global_total_brems_photon_energy_eV
                << ", annihilation_created_eV="
                << global_positron_annihilation_photon_energy_eV
                << ", alive_eV=" << photon_alive_energy_eV
                << ", escaped_eV=" << photon_ledger_flows[1]
                << ", to_charged_eV=" << photon_ledger_flows[2]
                << ", local_deposit_eV=" << photon_ledger_flows[3];
        amrex::Abort(message.str());
    }
    extra_metrics.emplace_back(
        "photon_continuous_soft_brems_energy_eV",
        global_photon_continuous_soft_brems_energy_eV);
    // profile_active ne_low-weighted |E|/E0_peak per channel radius: the
    // optical-emissions pipeline reads the largest recorded radius as its
    // field-screening input.
    if (profile_band_valid) {
        for (std::size_t index = 0; index < channel_radii_m.size(); ++index) {
            extra_metrics.emplace_back(
                std::string("profile_active_abs_e_over_e0_peak_ne_low_weighted_")
                    + channel_labels[index],
                weighted_field_fraction_rz(
                    *m_level_bindings[0].efield_z,
                    fluid.LowElectronDensity(),
                    geom0,
                    e0_abs,
                    m_profile_active_z_min_m,
                    m_profile_active_z_max_m,
                    channel_radii_m[index]).fraction);
        }
    }
    // Realized reduced-field columns (see en_td_region_metrics_rz): three
    // weightings plus the de Urquijo certified-range occupation fractions.
    extra_metrics.emplace_back("en_td_accel_min", en_metrics.min_en_td);
    extra_metrics.emplace_back("en_td_accel_max", en_metrics.max_en_td);
    {
        static constexpr std::array<char const*, 3> channel_names = {
            "vol", "ne_low", "src"};
        static constexpr std::array<char const*, 3> quantile_names = {
            "p10", "p50", "p90"};
        for (std::size_t channel = 0; channel < channel_names.size();
             ++channel) {
            extra_metrics.emplace_back(
                std::string("en_td_accel_") + channel_names[channel]
                    + "_weighted_mean",
                en_metrics.weighted_mean_en_td[channel]);
            for (std::size_t q = 0; q < quantile_names.size(); ++q) {
                extra_metrics.emplace_back(
                    std::string("en_td_accel_") + channel_names[channel]
                        + "_" + quantile_names[q],
                    en_metrics.p10_p50_p90[channel][q]);
            }
        }
    }
    extra_metrics.emplace_back(
        "en_td_accel_vol_frac_below_3td", en_metrics.vol_frac_below_3td);
    extra_metrics.emplace_back(
        "en_td_accel_vol_frac_above_30td", en_metrics.vol_frac_above_30td);
    extra_metrics.emplace_back(
        "en_td_accel_ne_low_frac_below_3td", en_metrics.ne_frac_below_3td);
    if (m_advance_config.electron_closure != nullptr
        && m_advance_config.electron_closure->Loaded()) {
        // Whole-domain realized range and held-cell count from the en_table
        // evaluations the step actually consumed (see
        // RreaAmrexAdvanceDiagnostics); above-range/invalid states abort, so
        // their absence here is load-bearing, not optimistic.
        auto const& advance_diag = m_advance->LastDiagnostics();
        extra_metrics.emplace_back(
            "closure_realized_min_en_td",
            advance_diag.closure_evaluated
                ? static_cast<amrex::Real>(advance_diag.closure_min_en_td)
                : std::numeric_limits<amrex::Real>::quiet_NaN());
        extra_metrics.emplace_back(
            "closure_realized_max_en_td",
            advance_diag.closure_evaluated
                ? static_cast<amrex::Real>(advance_diag.closure_max_en_td)
                : std::numeric_limits<amrex::Real>::quiet_NaN());
        extra_metrics.emplace_back(
            "closure_held_below_cells",
            static_cast<amrex::Real>(
                advance_diag.closure_held_below_cells));
        extra_metrics.emplace_back(
            "closure_held_below_electron_fraction",
            static_cast<amrex::Real>(
                advance_diag.closure_max_held_below_electron_fraction));
        extra_metrics.emplace_back(
            "closure_held_below_source_fraction",
            static_cast<amrex::Real>(
                advance_diag.closure_max_held_below_source_fraction));
        extra_metrics.emplace_back(
            "closure_held_below_conductivity_fraction",
            static_cast<amrex::Real>(
                advance_diag.closure_max_held_below_conductivity_fraction));
    }

    amrex::Real const total_s_low_electron = sum_field(m_events->LowElectronSourceRate(0));
    amrex::Real const total_s_positive_ion = sum_field(m_events->PositiveIonSourceRate(0));
    amrex::Real const total_s_direct_negative_ion =
        sum_field(m_events->DirectNegativeIonSourceRate(0));
    amrex::Real const ionization_event_count = sum_field(m_events->IonizationEventCount(0));
    amrex::Real const total_energy_loss_ev_m3 =
        sum_field(m_events->EnergyLossDensityEvPerM3(0));
    amrex::Real const rho_pic_old_sum = sum_field(*m_rho_pic_old[0]);
    amrex::Real const div_j_pic_sum = sum_field(*m_div_j_pic[0]);
    if (m_population_ceiling_policy == "adaptive_resample_v1") {
        // adaptive_resample_v1 population-control ledger (global cumulative).
        // "killed" records every negative weight increment (including partial
        // reductions), while "boost" records every positive increment.  The
        // CIC null-space move balances their total to deposition round-off in
        // each realization; orphan is structurally zero.
        std::vector<amrex::Real> resample_reals = {
            m_resample_killed_weight,
            m_resample_boost_weight,
            m_resample_orphan_weight,
            m_resample_split_weight,
            m_resample_killed_energy_eV,
            m_resample_boost_energy_eV,
            static_cast<amrex::Real>(m_resample_killed_count),
            static_cast<amrex::Real>(m_resample_split_count)};
        global_vector_sum(resample_reals);
        extra_metrics.emplace_back("resample_killed_weight", resample_reals[0]);
        extra_metrics.emplace_back("resample_boost_weight", resample_reals[1]);
        extra_metrics.emplace_back("resample_orphan_weight", resample_reals[2]);
        extra_metrics.emplace_back("resample_split_weight", resample_reals[3]);
        extra_metrics.emplace_back(
            "resample_killed_energy_eV", resample_reals[4]);
        extra_metrics.emplace_back(
            "resample_boost_energy_eV", resample_reals[5]);
        extra_metrics.emplace_back("resample_killed_count", resample_reals[6]);
        extra_metrics.emplace_back("resample_split_count", resample_reals[7]);
        extra_metrics.emplace_back(
            "resample_thin_rounds",
            static_cast<amrex::Real>(m_resample_thin_rounds));
        extra_metrics.emplace_back(
            "resample_electron_exact_capacity",
            static_cast<amrex::Real>(m_resample_exact_capacity[0]));
        extra_metrics.emplace_back(
            "resample_electron_geometric_floor",
            static_cast<amrex::Real>(m_resample_geometric_floor[0]));
        extra_metrics.emplace_back(
            "resample_positron_exact_capacity",
            static_cast<amrex::Real>(m_resample_exact_capacity[1]));
        extra_metrics.emplace_back(
            "resample_positron_geometric_floor",
            static_cast<amrex::Real>(m_resample_geometric_floor[1]));
    }
    static constexpr std::array<char const*, 3> particle_labels = {
        "kinetic_e", "photon", "positron"};
    for (std::size_t i = 0; i < particle_weight_stats.size(); ++i) {
        extra_metrics.emplace_back(
            std::string(particle_labels[i]) + "_N_eff",
            particle_weight_stats[i].EffectiveSampleSize());
        extra_metrics.emplace_back(
            std::string(particle_labels[i]) + "_max_weight",
            particle_weight_stats[i].max_weight);
    }
    extra_metrics.emplace_back(
        "profile_e0_peak_v_per_m",
        std::abs(m_advance_config.field_initializer.ez_acceleration_v_per_m));
    extra_metrics.emplace_back(
        "positive_ion_center_z_m",
        fluid.LastCarrierDriftDiagnostics().positive_ion_center_z_m);
    extra_metrics.emplace_back(
        "ion_pair_source_weight_cumulative", global_ion_pair_source_weight);
    extra_metrics.emplace_back(
        "ion_pair_source_z_weighted_m_cumulative",
        global_ion_pair_source_z_weighted_m);
    extra_metrics.emplace_back(
        "hard_moller_event_count",
        static_cast<amrex::Real>(global_hard_moller_event_count));
    extra_metrics.emplace_back(
        "electron_brems_photon_count",
        static_cast<amrex::Real>(global_electron_brems_photon_count));
    extra_metrics.emplace_back(
        "N_kinetic_e_ge_100keV_real", n_kinetic_e_ge_100kev_real);
    extra_metrics.emplace_back(
        "N_positron_ge_100keV_real", n_positron_ge_100kev_real);
    extra_metrics.emplace_back(
        "photon_seeded_kinetic_electron_weight",
        global_photon_seeded_kinetic_electron_weight);
    extra_metrics.emplace_back(
        "photon_seeded_low_electron_weight",
        global_photon_seeded_low_electron_weight);
    extra_metrics.emplace_back(
        "photon_seeded_kinetic_positron_weight",
        global_photon_seeded_kinetic_positron_weight);
    extra_metrics.emplace_back(
        "photon_seeded_below_cutoff_positron_weight",
        global_photon_seeded_below_cutoff_positron_weight);
    extra_metrics.emplace_back(
        "positron_bhabha_event_count",
        static_cast<amrex::Real>(global_positron_bhabha_event_count));
    extra_metrics.emplace_back(
        "positron_brems_event_count",
        static_cast<amrex::Real>(global_positron_brems_event_count));
    extra_metrics.emplace_back(
        "positron_annihilation_count",
        static_cast<amrex::Real>(global_positron_annihilation_count));
    extra_metrics.emplace_back(
        "positron_annihilation_at_rest_count",
        static_cast<amrex::Real>(global_positron_annihilation_at_rest_count));
    extra_metrics.emplace_back(
        "positron_annihilation_in_flight_count",
        static_cast<amrex::Real>(global_positron_annihilation_in_flight_count));
    // Net-chord current diagnostic, using values from this step's
    // transport (the scratch is rearmed every step).  The continuity
    // residual is rank-local by construction -- each rank's grid holds only
    // its own replayed segments -- so the identity must hold on every rank;
    // report the worst cell anywhere, normalized by the total deposited
    // charge magnitude.  The channel sums are the signed charge (units e)
    // that entered or left the kinetic population, made visible rather than
    // silently absorbed.
    {
        amrex::Real netchord_residual_max = amrex::Real(0.0);
        auto const& g = m_netchord_grid;
        for (int j = 0; j < g.nz; ++j) {
            for (int i = 0; i < g.nr; ++i) {
                std::size_t const c = static_cast<std::size_t>(i)
                    + static_cast<std::size_t>(g.nr) * j;
                double const lhs = g.rho[c]
                    + static_cast<double>(m_netchord_dt_s)
                        * rrea::WeightedDivergence(g, i, j);
                netchord_residual_max = amrex::max(
                    netchord_residual_max,
                    static_cast<amrex::Real>(std::abs(lhs)));
            }
        }
        amrex::ParallelDescriptor::ReduceRealMax(netchord_residual_max);
        std::vector<amrex::Real> netchord_sums = {
            static_cast<amrex::Real>(m_netchord_segment_count),
            m_netchord_abs_charge_e,
            m_netchord_z_displacement_e_m,
            m_netchord_created_charge_e,
            m_netchord_escaped_charge_e,
            m_netchord_demoted_charge_e,
            m_netchord_annihilated_charge_e};
        global_vector_sum(netchord_sums);
        static constexpr amrex::Real qe_C = amrex::Real(rrea::qe);
        extra_metrics.emplace_back("netchord_segment_count", netchord_sums[0]);
        extra_metrics.emplace_back(
            "netchord_continuity_max_rel",
            netchord_sums[1] > amrex::Real(0.0)
                ? netchord_residual_max / netchord_sums[1]
                : amrex::Real(0.0));
        extra_metrics.emplace_back(
            "netchord_jz_moment_A_m",
            m_netchord_dt_s > amrex::Real(0.0)
                ? qe_C * netchord_sums[2] / m_netchord_dt_s
                : amrex::Real(0.0));
        extra_metrics.emplace_back(
            "netchord_created_charge_e", netchord_sums[3]);
        extra_metrics.emplace_back(
            "netchord_escaped_charge_e", netchord_sums[4]);
        extra_metrics.emplace_back(
            "netchord_demoted_charge_e", netchord_sums[5]);
        extra_metrics.emplace_back(
            "netchord_annihilated_charge_e", netchord_sums[6]);
    }
    // Maxwell TM columns (present exactly when the model is active): the
    // eps0-Gauss monitor (roulette + boundary-escape channels), the peak
    // Btheta available to near-to-far analysis, the scattered field energy,
    // and the physical total-field energy change relative to the ambient
    // (which includes the ambient/scattered cross term).
    {
        auto const& advance_diag = m_advance->LastDiagnostics();
        if (advance_diag.maxwell_active) {
            extra_metrics.emplace_back(
                "em_gauss_residual_rel",
                static_cast<amrex::Real>(
                    advance_diag.maxwell_gauss_residual_normalized));
            extra_metrics.emplace_back(
                "em_charge_continuity_max_rel",
                static_cast<amrex::Real>(
                    advance_diag.maxwell_charge_continuity_max_relative));
            extra_metrics.emplace_back(
                "em_charge_continuity_max_abs_e_per_cell",
                static_cast<amrex::Real>(
                    advance_diag.maxwell_charge_continuity_max_abs_e_per_cell));
            extra_metrics.emplace_back(
                "em_btheta_max_T",
                static_cast<amrex::Real>(advance_diag.maxwell_btheta_max_t));
            extra_metrics.emplace_back(
                "em_max_dt_sigma_face_over_eps0",
                static_cast<amrex::Real>(
                    advance_diag.maxwell_max_dt_sigma_face_over_eps0));
            extra_metrics.emplace_back(
                "fluid_explicit_diffusion_number",
                static_cast<amrex::Real>(
                    advance_diag.fluid_max_explicit_diffusion_number));
            extra_metrics.emplace_back(
                "material_substeps",
                static_cast<amrex::Real>(advance_diag.material_substeps));
            extra_metrics.emplace_back(
                "fluid_max_reaction_number",
                static_cast<amrex::Real>(
                    advance_diag.fluid_max_reaction_number));
            extra_metrics.emplace_back(
                "em_scattered_energy_J",
                static_cast<amrex::Real>(
                    advance_diag.maxwell_scattered_energy_j));
            extra_metrics.emplace_back(
                "em_energy_change_from_ambient_J",
                static_cast<amrex::Real>(
                    advance_diag.maxwell_energy_change_from_ambient_j));
            extra_metrics.emplace_back(
                "em_joule_work_J",
                static_cast<amrex::Real>(advance_diag.maxwell_joule_work_j));
            extra_metrics.emplace_back(
                "em_poynting_out_J",
                static_cast<amrex::Real>(advance_diag.maxwell_poynting_out_j));
            extra_metrics.emplace_back(
                "em_energy_balance_residual_J",
                static_cast<amrex::Real>(
                    advance_diag.maxwell_energy_balance_residual_j));
            extra_metrics.emplace_back(
                "maxwell_jz_moment_A_m",
                static_cast<amrex::Real>(advance_diag.maxwell_jz_moment_a_m));
        }
    }
    int const rho_pic_old_initialized = AllRhoPicOldInitialized() ? 1 : 0;
    std::string table_class = m_interaction_tables.TableClass();
    if (table_class.empty()) {
        table_class =
            (m_interaction_table_config_path.find("/production/") != std::string::npos
             || m_interaction_table_config_path.find("\\production\\") != std::string::npos)
            ? "production"
            : "smoke_or_unknown";
    }
    int constexpr transport_test_mode_active = 0;
    double fluid_unlimited_outgoing_cfl = 0.0;
    double fluid_min_outflow_scale = 1.0;
    double fluid_limited_outflow_fraction = 0.0;
    double fluid_limited_electron_number_fraction = 0.0;
    if (m_advance) {
        for (int lev = 0; lev <= m_advance->FinestLevel(); ++lev) {
            auto const& drift =
                m_advance->Fluid(lev).LastCarrierDriftDiagnostics();
            fluid_unlimited_outgoing_cfl = std::max(
                fluid_unlimited_outgoing_cfl,
                drift.unlimited_max_outgoing_cfl);
            fluid_min_outflow_scale = std::min(
                fluid_min_outflow_scale, drift.min_outflow_scale);
            fluid_limited_outflow_fraction = std::max(
                fluid_limited_outflow_fraction,
                drift.limited_outflow_fraction);
            fluid_limited_electron_number_fraction = std::max(
                fluid_limited_electron_number_fraction,
                drift.limited_electron_number_fraction);
        }
    }

    if (!amrex::ParallelDescriptor::IOProcessor()) {
        return;
    }
    std::string const path = join_path(dir, "rrea_reduced.csv");
    bool const write_header = !amrex::FileExists(path);
    std::string const fixed_header =
        "step,time_s,injected_macro_count,native_seed_particle_count,"
        "injected_physical_weight,"
        "next_seed_event,injection_hook_count,hook_call_count,"
        "field_advance_count,fluid_unlimited_outgoing_cfl,"
        "fluid_min_outflow_scale,fluid_limited_outflow_fraction,"
        "fluid_limited_electron_number_fraction,"
        "kinetic_secondary_electron_count,"
        "kinetic_secondary_weight,photon_created_count,photon_created_weight,"
        "photon_interaction_count,photon_interaction_weight,"
        "positron_created_count,positron_created_weight,"
        "compton_interaction_count,compton_interaction_weight,"
        "photoelectric_interaction_count,photoelectric_interaction_weight,"
        "pair_production_count,pair_production_weight,"
        "pair_nuclear_count,pair_nuclear_weight,"
        "pair_triplet_count,pair_triplet_weight,"
        "pair_recoil_electron_energy_eV,pair_local_deposit_energy_eV,"
        "photon_seeded_electron_weight,photon_seeded_positron_weight,"
        "photon_absorbed_energy_eV,positron_transport_energy_loss_eV,"
        "positron_thermalized_count,"
        "transport_ionization_weight,transport_low_secondary_weight,"
        "transport_kinetic_secondary_weight,transport_energy_loss_eV,"
        "reduced_schema_version,rng_seed,transport_table_class,"
        "photon_feedback_enabled,positron_transport_enabled,"
        "transport_test_mode_active,"
        "total_ne_low,total_n_pos,total_n_neg,"
        "N_low_e_real,N_pos_real,N_neg_real,N_kinetic_e_real,"
        "N_kinetic_e_ge_1MeV_real,N_photon_real,N_positron_real,"
        "N_inst_e_real,N_cumulative_e_created,rho_fluid_C,max_ne_low,"
        "field_fraction_mean_accel_region,"
        "field_fraction_min_accel_region,field_fraction_p10_accel_region,"
        "field_fraction_max_accel_region,"
        "fraction_acceleration_volume_below_half_field,"
        "acceleration_volume_m3,"
        "total_rho_fluid,max_sigma,min_tau_m,total_S_low_electron,"
        "total_S_positive_ion,total_S_direct_negative_ion,"
        "ionization_event_count,total_energy_loss_ev_m3,"
        "rho_pic_old_sum,div_j_pic_sum,rho_pic_old_initialized";
    auto const fixed_columns = split_csv_line(fixed_header);
    std::set<std::string> reduced_column_names(
        fixed_columns.begin(), fixed_columns.end());
    for (auto const& metric : extra_metrics) {
        if (metric.first.empty()
            || !reduced_column_names.insert(metric.first).second) {
            amrex::Abort(
                "RREA reduced-diagnostic header contains an empty or duplicate column: "
                + metric.first);
        }
    }
    std::string full_header = fixed_header;
    for (auto const& metric : extra_metrics) {
        full_header += "," + metric.first;
    }
    if (!write_header) {
        std::ifstream existing(path);
        std::string existing_header;
        bool const header_read = existing && static_cast<bool>(
            std::getline(existing, existing_header));
        // MinGW text streams can leave the CR from a prior text-mode CRLF
        // write in the line returned by getline.  Normalize exactly one line
        // terminator byte; all other differences remain fatal.
        if (header_read && !existing_header.empty()
            && existing_header.back() == '\r') {
            existing_header.pop_back();
        }
        if (!header_read || existing_header != full_header) {
            amrex::Abort(
                "RREA reduced-diagnostic header mismatch in existing file "
                + path
                + "; restart output must use the exact current header. "
                  "Select a new output directory or migrate the stale diagnostic file.");
        }
    }
    std::ofstream output(path, std::ios::app);
    if (!output) {
        amrex::FileOpenFailed(path);
    }
    if (write_header) {
        output << full_header << "\n";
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
           << m_field_advance_count << ","
           << fluid_unlimited_outgoing_cfl << ","
           << fluid_min_outflow_scale << ","
           << fluid_limited_outflow_fraction << ","
           << fluid_limited_electron_number_fraction << ","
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
           << global_transport_ionization_weight << ","
           << global_transport_low_secondary_weight << ","
           << global_transport_kinetic_secondary_weight << ","
           << global_transport_energy_loss_eV << ","
           << checkpoint_reduced_diagnostic_schema_version << ","
           << m_rng_seed << ","
           << table_class << ","
           << (m_interaction_tables.PhotonFeedbackEnabled() ? 1 : 0) << ","
           << (m_interaction_tables.PositronTransportEnabled() ? 1 : 0) << ","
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

    // dM/dz side-car next to the reduced CSV
    // (NOT reduced-CSV columns: 3x128 bins do not belong in the flat row and
    // its fail-closed header).  Same restart semantics: append + exact
    // header match, re-verified on every append so a file replaced mid-run
    // is caught too.
    if (!current_profile_fluid.empty() && !m_video_diag_output_dir.empty()) {
        std::string const profile_path =
            join_path(m_video_diag_output_dir, "current_profile.csv");
        std::string profile_header = "step,time_s,z_lo_m,z_hi_m,nbins";
        for (char const* prefix :
             {"jz_fluid_A_m_b", "jz_kinetic_e_A_m_b", "jz_positron_A_m_b"}) {
            for (int b = 0; b < kRreaCurrentProfileBins; ++b) {
                profile_header += ",";
                profile_header += prefix;
                profile_header += std::to_string(b);
            }
        }
        bool const exists = amrex::FileExists(profile_path);
        if (exists) {
            std::ifstream existing(profile_path);
            std::string existing_header;
            bool const header_read = existing && static_cast<bool>(
                std::getline(existing, existing_header));
            if (header_read && !existing_header.empty()
                && existing_header.back() == '\r') {
                existing_header.pop_back();
            }
            if (!header_read || existing_header != profile_header) {
                amrex::Abort(
                    "RREA current_profile.csv header mismatch in " + profile_path
                    + "; restart output must use the exact current schema. "
                      "Select a new output directory or migrate the stale file.");
            }
        }
        // IOProcessor-only region (guard above): the collective mkdir would
        // deadlock here.  Rank-local creation is safe and idempotent.
        if (!amrex::UtilCreateDirectory(m_video_diag_output_dir, 0755)) {
            amrex::CreateDirectoryFailed(m_video_diag_output_dir);
        }
        std::ofstream profile(profile_path, std::ios::app);
        if (!profile) {
            amrex::FileOpenFailed(profile_path);
        }
        if (!exists) {
            profile << profile_header << "\n";
        }
        profile << std::setprecision(17)
                << step << "," << time_s << ","
                << current_profile_z_lo << "," << current_profile_z_hi << ","
                << kRreaCurrentProfileBins;
        for (auto const* vec : {&current_profile_fluid,
                                &current_profile_kinetic_e,
                                &current_profile_positron}) {
            for (auto const value : *vec) {
                profile << "," << value;
            }
        }
        profile << "\n";
    }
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
    // Mesh trees are inode-heavy (one file per box per field), so
    // rrea.mesh_diag_interval decouples them
    // from the reduced-CSV cadence.  -1 (default): every diag write, unchanged.
    // 0: never.  N > 0: only when step % N == 0.
    bool const write_mesh_tree =
        m_mesh_diag_interval < 0
        || (m_mesh_diag_interval > 0 && step % m_mesh_diag_interval == 0);
    if (write_mesh_tree) {
        std::string const diag_root = join_path(dir, "rrea_diag");
        collective_create_dir_all(diag_root);
        std::string const step_root = join_path(diag_root, step_dir_name(step));
        WriteMeshFields(step_root);
        WriteMetadata(step_root);
    }
    AppendReducedDiagnostics(dir, step, time_s);
}

}  // namespace rrea::warpx
