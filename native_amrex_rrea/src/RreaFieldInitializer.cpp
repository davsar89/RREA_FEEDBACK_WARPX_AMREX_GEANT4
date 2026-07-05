#include "rrea/RreaFieldInitializer.H"

#include "rrea/RreaConstants.H"

#include <AMReX_Array4.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_IntVect.H>
#include <AMReX_Loop.H>
#include <AMReX_MFIter.H>

#include <cmath>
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

}  // namespace

void RreaFieldInitializer::InitializeZero(amrex::MultiFab& field)
{
    field.setVal(0.0);
}

void RreaFieldInitializer::InitializeEz(
    amrex::MultiFab& ez,
    amrex::Geometry const& geom,
    FieldInitializerConfig const& config)
{
    ez.setVal(0.0);
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();

    for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const arr = ez.array(mfi);
        amrex::LoopOnCpu(
            bx,
            [&](int i, int j, int k) {
#if (AMREX_SPACEDIM == 1)
                double const z = plo[0] + (static_cast<double>(i) + 0.5) * dx[0];
#else
                double const z = plo[1] + (static_cast<double>(j) + 0.5) * dx[1];
#endif
                arr(i, j, k) = ez_from_z(z, config);
            });
    }
}

void RreaFieldInitializer::InitializePhi(
    amrex::MultiFab& phi,
    amrex::Geometry const& geom,
    FieldInitializerConfig const& config)
{
    phi.setVal(0.0);
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    auto const phi_domain = geom.Domain();

#if (AMREX_SPACEDIM == 1)
    int constexpr z_dir = 0;
#else
    int constexpr z_dir = 1;
#endif
    int const zlo = phi_domain.smallEnd(z_dir);
    int const zhi = phi_domain.bigEnd(z_dir);
    double const z_face_lo = geom.ProbLo(z_dir);
    double const z_face_hi = geom.ProbHi(z_dir);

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
                if (iz < zlo) {
                    z = z_face_lo;
                } else if (iz > zhi) {
                    z = z_face_hi;
                } else {
                    z = plo[z_dir] + (static_cast<double>(iz) + 0.5) * dx[z_dir];
                }
                arr(i, j, k) = background_phi_from_z(z, config);
            });
    }
}

void RreaFieldInitializer::ComputeBackgroundChargeDensity(
    amrex::MultiFab& rho_background_c_per_m3,
    amrex::MultiFab const& phi_background,
    amrex::Geometry const& geom)
{
#if (AMREX_SPACEDIM == 1)
    int constexpr z_dir = 0;
#else
    int constexpr z_dir = 1;
#endif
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
                double const flux_z_hi = (jz == zhi)
                    ? (phi_z(jz + 1) - phi_z(jz)) / (0.5 * dz)
                    : (phi_z(jz + 1) - phi_z(jz)) / dz;
                double const flux_z_lo = (jz == zlo)
                    ? (phi_z(jz) - phi_z(jz - 1)) / (0.5 * dz)
                    : (phi_z(jz) - phi_z(jz - 1)) / dz;
                double laplace_phi = (flux_z_hi - flux_z_lo) / dz;
#if (AMREX_SPACEDIM >= 2)
                int const ilo = domain.smallEnd(0);
                int const ihi = domain.bigEnd(0);
                double const dr = dx[0];
                double const r_center = plo[0] + (static_cast<double>(i) + 0.5) * dr;
                double const r_face_lo = plo[0] + static_cast<double>(i) * dr;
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
