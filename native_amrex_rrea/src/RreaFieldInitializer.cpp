#include "rrea/RreaFieldInitializer.H"

#include "rrea/RreaConstants.H"

#include <AMReX_Array4.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_IntVect.H>
#include <AMReX_Loop.H>
#include <AMReX_MFIter.H>

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace rrea {

namespace {

double ez_from_z(double z, FieldInitializerConfig const& config)
{
    if (!config.use_altitude_profile) {
        return (z <= config.acceleration_z_max_m)
            ? config.ez_acceleration_v_per_m
            : 0.0;
    }
    if (!config.ez_altitude_profile.Loaded()) {
        throw std::runtime_error("Altitude-profile field initialization requested without a loaded profile");
    }
    double const altitude_m = config.profile_altitude_msl_at_z0_m + z;
    if (altitude_m < static_cast<double>(config.ez_altitude_profile.MinAltitudeM())
        || altitude_m > static_cast<double>(config.ez_altitude_profile.MaxAltitudeM())) {
        return 0.0;
    }
    double const normalized =
        config.ez_altitude_profile.Interpolate(altitude_m)
        / config.ez_altitude_profile.MaxAbsValue();
    return -std::abs(config.ez_acceleration_v_per_m) * normalized;
}

double background_phi_from_z(double z, FieldInitializerConfig const& config)
{
    if (config.use_altitude_profile) {
        double const z_hi = std::max(z, 0.0);
        double const step_m = std::max(config.profile_phi_integration_step_m, 0.1);
        int const steps = std::max(1, static_cast<int>(std::ceil(z_hi / step_m)));
        double phi = 0.0;
        double previous_z = 0.0;
        double previous_ez = ez_from_z(previous_z, config);
        for (int step = 1; step <= steps; ++step) {
            double const current_z = z_hi * static_cast<double>(step)
                / static_cast<double>(steps);
            double const current_ez = ez_from_z(current_z, config);
            phi += -0.5 * (previous_ez + current_ez) * (current_z - previous_z);
            previous_z = current_z;
            previous_ez = current_ez;
        }
        return phi;
    }
    double const clamped_z = amrex::min(amrex::max(z, 0.0), config.acceleration_z_max_m);
    return -config.ez_acceleration_v_per_m * clamped_z;
}

#if (AMREX_SPACEDIM == 1)
int constexpr axial_dir = 0;
#else
int constexpr axial_dir = 1;
#endif

// Radial taper weight: 1 in the core (r <= start), quintic smoothstep down
// to 0 at r >= end.  C2 at both ends, so the fringe field f'(r) vanishes at
// the core edge and at the wall and the implied background charge stays
// smooth across the taper annulus.
double taper_f(double r, FieldInitializerConfig const& config)
{
    if (!config.TaperActive() || r <= config.taper_r_start_m) {
        return 1.0;
    }
    if (r >= config.taper_r_end_m) {
        return 0.0;
    }
    double const t = (r - config.taper_r_start_m)
        / (config.taper_r_end_m - config.taper_r_start_m);
    return 1.0 - t * t * t * (t * (6.0 * t - 15.0) + 10.0);
}

// Gauge reference for the tapered background: phi_bg(r,z) relaxes toward
// phi_ref as f(r) -> 0, and Er = -f'(r)*(phi_z(z)-phi_ref), so the midrange
// of phi_z over the domain minimizes and symmetrizes the fringe field.  The
// wall column (f=0) is pinned at the constant phi_ref: a distant grounded
// shell instead of a wall carrying the full ambient potential drop.
double taper_phi_reference(
    amrex::Geometry const& geom,
    FieldInitializerConfig const& config)
{
    int constexpr samples = 257;
    double const z_lo = geom.ProbLo(axial_dir);
    double const z_hi = geom.ProbHi(axial_dir);
    double phi_min = std::numeric_limits<double>::infinity();
    double phi_max = -std::numeric_limits<double>::infinity();
    for (int sample = 0; sample < samples; ++sample) {
        double const z = z_lo
            + (z_hi - z_lo) * static_cast<double>(sample)
                / static_cast<double>(samples - 1);
        double const phi = background_phi_from_z(z, config);
        phi_min = std::min(phi_min, phi);
        phi_max = std::max(phi_max, phi);
    }
    return 0.5 * (phi_min + phi_max);
}

void validate_taper(
    amrex::Geometry const& geom,
    FieldInitializerConfig const& config)
{
    bool const configured =
        config.taper_r_start_m >= 0.0 || config.taper_r_end_m >= 0.0;
    if (!configured) {
        return;
    }
    if (!config.TaperActive()) {
        throw std::runtime_error(
            "radial field taper requires 0 <= taper_r_start_m < taper_r_end_m "
            "(set both, or neither)");
    }
#if (AMREX_SPACEDIM == 1)
    throw std::runtime_error("radial field taper requires an RZ (2D) domain");
#else
    if (geom.isPeriodic(axial_dir)) {
        throw std::runtime_error(
            "radial field taper is unsupported with periodic z: the tapered "
            "background potential is z-dependent on the wall column");
    }
    double const r_hi = geom.ProbHi(0);
    double const tolerance = 64.0
        * std::numeric_limits<double>::epsilon() * std::max(1.0, r_hi);
    if (config.taper_r_end_m > r_hi + tolerance) {
        std::ostringstream message;
        message << "radial field taper end " << config.taper_r_end_m
                << " m exceeds the domain radius " << r_hi << " m";
        throw std::runtime_error(message.str());
    }
#endif
}

// Tapered background potential.  With the taper off this is exactly the
// legacy z-only background (bit-identical path).
double background_phi(
    double r,
    double z,
    double phi_ref,
    FieldInitializerConfig const& config)
{
    if (!config.TaperActive()) {
        return background_phi_from_z(z, config);
    }
    double const f = taper_f(r, config);
    return phi_ref + f * (background_phi_from_z(z, config) - phi_ref);
}

void validate_periodic_background(
    amrex::Geometry const& geom,
    FieldInitializerConfig const& config)
{
    if (!geom.isPeriodic(axial_dir)) {
        return;
    }

    // A single-valued electrostatic potential on a periodic domain must have
    // zero potential jump around the period (equivalently, zero mean Ez).
    // Do not silently periodize a requested uniform acceleration field: that
    // would change its physical meaning, and a constant nonzero electrostatic
    // field cannot be represented by periodic phi.
    double const phi_lo = background_phi_from_z(geom.ProbLo(axial_dir), config);
    double const phi_hi = background_phi_from_z(geom.ProbHi(axial_dir), config);
    double const scale = std::max({1.0, std::abs(phi_lo), std::abs(phi_hi)});
    double const tolerance = std::max(
        4096.0 * std::numeric_limits<double>::epsilon() * scale,
        1.0e-12 * scale);
    if (!std::isfinite(phi_lo) || !std::isfinite(phi_hi)
        || std::abs(phi_hi - phi_lo) > tolerance) {
        std::ostringstream message;
        message
            << "periodic axial RREA electrostatics requires a single-valued "
               "background potential (zero integral of Ez over the z period); "
               "the configured initializer has phi(z_hi)-phi(z_lo)="
            << (phi_hi - phi_lo) << " V";
        throw std::runtime_error(message.str());
    }
}

int wrap_periodic_index(int index, int lo, int hi) noexcept
{
    int const count = hi - lo + 1;
    int offset = (index - lo) % count;
    if (offset < 0) {
        offset += count;
    }
    return lo + offset;
}

}  // namespace

amrex::Real RreaFieldInitializer::EvaluateBackgroundEz(
    amrex::Real r_m,
    amrex::Real z_m,
    FieldInitializerConfig const& config)
{
    return static_cast<amrex::Real>(
        taper_f(static_cast<double>(r_m), config)
        * ez_from_z(static_cast<double>(z_m), config));
}

void RreaFieldInitializer::InitializeZero(amrex::MultiFab& field)
{
    field.setVal(0.0);
}

void RreaFieldInitializer::InitializeEz(
    amrex::MultiFab& ez,
    amrex::Geometry const& geom,
    FieldInitializerConfig const& config)
{
    validate_periodic_background(geom, config);
    validate_taper(geom, config);
    ez.setVal(0.0);
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    auto const domain = geom.Domain();
    bool const periodic_z = geom.isPeriodic(axial_dir);
    int const zlo = domain.smallEnd(axial_dir);
    int const zhi = domain.bigEnd(axial_dir);
#if (AMREX_SPACEDIM >= 2)
    int const rlo = domain.smallEnd(0);
#endif

    for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const arr = ez.array(mfi);
        amrex::LoopOnCpu(
            bx,
            [&](int i, int j, int k) {
#if (AMREX_SPACEDIM == 1)
                int const iz = periodic_z ? wrap_periodic_index(i, zlo, zhi) : i;
                double const z = plo[0]
                    + (static_cast<double>(iz - zlo) + 0.5) * dx[0];
                arr(i, j, k) = RreaFieldInitializer::EvaluateBackgroundEz(
                    amrex::Real(0.0), static_cast<amrex::Real>(z), config);
#else
                int const iz = periodic_z ? wrap_periodic_index(j, zlo, zhi) : j;
                double const z = plo[1]
                    + (static_cast<double>(iz - zlo) + 0.5) * dx[1];
                double const r = plo[0]
                    + (static_cast<double>(i - rlo) + 0.5) * dx[0];
                arr(i, j, k) = RreaFieldInitializer::EvaluateBackgroundEz(
                    static_cast<amrex::Real>(r),
                    static_cast<amrex::Real>(z),
                    config);
#endif
            });
    }
    if (periodic_z) {
        ez.FillBoundary(geom.periodicity());
    }
}

void RreaFieldInitializer::InitializePhi(
    amrex::MultiFab& phi,
    amrex::Geometry const& geom,
    FieldInitializerConfig const& config)
{
    validate_periodic_background(geom, config);
    validate_taper(geom, config);
    phi.setVal(0.0);
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    auto const phi_domain = geom.Domain();

    int constexpr z_dir = axial_dir;
    int const zlo = phi_domain.smallEnd(z_dir);
    int const zhi = phi_domain.bigEnd(z_dir);
    double const z_face_lo = geom.ProbLo(z_dir);
    double const z_face_hi = geom.ProbHi(z_dir);
    bool const periodic_z = geom.isPeriodic(z_dir);
    double const phi_ref =
        config.TaperActive() ? taper_phi_reference(geom, config) : 0.0;
#if (AMREX_SPACEDIM >= 2)
    int const rlo = phi_domain.smallEnd(0);
    int const rhi = phi_domain.bigEnd(0);
    double const r_face_lo = geom.ProbLo(0);
    double const r_face_hi = geom.ProbHi(0);
#endif

    for (amrex::MFIter mfi(phi, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        amrex::Box const bx = mfi.growntilebox(phi.nGrowVect());
        auto const arr = phi.array(mfi);
        amrex::LoopOnCpu(
            bx,
            [&](int i, int j, int k) {
#if (AMREX_SPACEDIM == 1)
                int const iz = i;
#else
                int const iz = j;
#endif
                double z = 0.0;
                if (periodic_z) {
                    int const wrapped = wrap_periodic_index(iz, zlo, zhi);
                    z = plo[z_dir]
                        + (static_cast<double>(wrapped - zlo) + 0.5) * dx[z_dir];
                } else if (iz < zlo) {
                    z = z_face_lo;
                } else if (iz > zhi) {
                    z = z_face_hi;
                } else {
                    z = plo[z_dir]
                        + (static_cast<double>(iz - zlo) + 0.5) * dx[z_dir];
                }
                double r = 0.0;
#if (AMREX_SPACEDIM >= 2)
                // Ghost values sit ON the physical faces (levelbc contract):
                // clamp r the same way z is clamped above.  The low-r ghost
                // is behind the zero-flux axis face and is never read.
                if (i < rlo) {
                    r = r_face_lo;
                } else if (i > rhi) {
                    r = r_face_hi;
                } else {
                    r = plo[0]
                        + (static_cast<double>(i - rlo) + 0.5) * dx[0];
                }
#endif
                arr(i, j, k) = background_phi(r, z, phi_ref, config);
            });
    }
    if (periodic_z) {
        phi.FillBoundary(geom.periodicity());
    }
}

void RreaFieldInitializer::ComputeBackgroundChargeDensity(
    amrex::MultiFab& rho_background_c_per_m3,
    amrex::MultiFab const& phi_background,
    amrex::Geometry const& geom)
{
    int constexpr z_dir = axial_dir;
    if (phi_background.nGrowVect()[z_dir] < 1) {
        throw std::runtime_error(
            "ComputeBackgroundChargeDensity requires phi_background to have at least one z ghost cell");
    }
#if (AMREX_SPACEDIM >= 2)
    if (phi_background.nGrowVect()[0] < 1) {
        throw std::runtime_error(
            "ComputeBackgroundChargeDensity requires phi_background to have at least one r ghost cell");
    }
#endif

    rho_background_c_per_m3.setVal(0.0);
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    auto const domain = geom.Domain();
    bool const periodic_z = geom.isPeriodic(z_dir);

    // background_charge_stencil_fix (EM/fluid review 2026-07): build the
    // background charge with the SAME face-flux discretization the
    // conductivity-Poisson operator applies, including the half-spacing
    // Dirichlet stencil at physical boundaries (ghost values live ON the
    // domain face per the AMReX levelbc contract) and the zero-flux axis
    // face.  The old uniform second difference with face-valued ghosts left
    // spurious +-eps0*E0/(2*dz) sheets in the first/last z cells (a uniform
    // Ez bias of E0/(2*Nz)).  With this form, L(phi_bg) == rho_ext holds
    // discretely, so a plasma-free solve reproduces phi_bg to solver
    // tolerance.  Cells outside the domain (the inert extra row of
    // nodal-tagged coupled grids) get rho_ext = 0.
    for (amrex::MFIter mfi(rho_background_c_per_m3, amrex::TilingIfNotGPU());
         mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const rho = rho_background_c_per_m3.array(mfi);
        auto const phi = phi_background.const_array(mfi);
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                amrex::IntVect const cell(AMREX_D_DECL(i, j, k));
                if (!domain.contains(cell)) {
                    rho(i, j, k) = 0.0;
                    return;
                }
#if (AMREX_SPACEDIM == 1)
                int const jz = i;
#else
                int const jz = j;
#endif
                int const zlo = domain.smallEnd(z_dir);
                int const zhi = domain.bigEnd(z_dir);
                double const dz = dx[z_dir];
                auto phi_z = [&](int jj) {
#if (AMREX_SPACEDIM == 1)
                    return static_cast<double>(phi(jj, j, k));
#else
                    return static_cast<double>(phi(i, jj, k));
#endif
                };
                // dphi/dz at the two z faces of the cell; Dirichlet ghost
                // values sit on the face, so the boundary flux spans dz/2.
                double const flux_z_hi = (!periodic_z && jz == zhi)
                    ? (phi_z(jz + 1) - phi_z(jz)) / (0.5 * dz)
                    : (phi_z(jz + 1) - phi_z(jz)) / dz;
                double const flux_z_lo = (!periodic_z && jz == zlo)
                    ? (phi_z(jz) - phi_z(jz - 1)) / (0.5 * dz)
                    : (phi_z(jz) - phi_z(jz - 1)) / dz;
                double laplace_phi = (flux_z_hi - flux_z_lo) / dz;
#if (AMREX_SPACEDIM >= 2)
                int const ilo = domain.smallEnd(0);
                int const ihi = domain.bigEnd(0);
                double const dr = dx[0];
                double const r_center = plo[0]
                    + (static_cast<double>(i - ilo) + 0.5) * dr;
                double const r_face_lo = plo[0]
                    + static_cast<double>(i - ilo) * dr;
                double const r_face_hi = r_face_lo + dr;
                // dphi/dr at the radial faces: zero-flux (Neumann/axis) at the
                // low-r domain face, half-spacing Dirichlet at the high-r face.
                double const flux_r_hi = (i == ihi)
                    ? (static_cast<double>(phi(i + 1, j, k)) - phi(i, j, k)) / (0.5 * dr)
                    : (static_cast<double>(phi(i + 1, j, k)) - phi(i, j, k)) / dr;
                double const flux_r_lo = (i == ilo)
                    ? 0.0
                    : (static_cast<double>(phi(i, j, k)) - phi(i - 1, j, k)) / dr;
                if (r_center > 0.0) {
                    laplace_phi +=
                        (amrex::max(r_face_hi, 0.0) * flux_r_hi
                         - amrex::max(r_face_lo, 0.0) * flux_r_lo)
                        / (r_center * dr);
                }
#endif
                rho(i, j, k) = -eps0 * laplace_phi;
            });
    }
}

}  // namespace rrea
