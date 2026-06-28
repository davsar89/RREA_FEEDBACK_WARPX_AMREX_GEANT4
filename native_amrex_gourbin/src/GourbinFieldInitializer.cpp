#include "gourbin/GourbinFieldInitializer.H"

#include "gourbin/GourbinConstants.H"

#include <AMReX_Array4.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_IntVect.H>
#include <AMReX_Loop.H>
#include <AMReX_MFIter.H>

#include <cmath>
#include <stdexcept>

namespace gourbin {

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

void GourbinFieldInitializer::InitializeZero(amrex::MultiFab& field)
{
    field.setVal(0.0);
}

void GourbinFieldInitializer::InitializeEz(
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

void GourbinFieldInitializer::InitializePhi(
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

void GourbinFieldInitializer::ComputeBackgroundChargeDensity(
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

    rho_background_c_per_m3.setVal(0.0);
    auto const dx = geom.CellSizeArray();
    double const inv_dz2 = 1.0 / (dx[z_dir] * dx[z_dir]);

    for (amrex::MFIter mfi(rho_background_c_per_m3, amrex::TilingIfNotGPU());
         mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const rho = rho_background_c_per_m3.array(mfi);
        auto const phi = phi_background.const_array(mfi);
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM == 1)
                double const laplace_phi = (phi(i + 1, j, k) - 2.0 * phi(i, j, k)
                    + phi(i - 1, j, k)) * inv_dz2;
#else
                double const laplace_phi = (phi(i, j + 1, k) - 2.0 * phi(i, j, k)
                    + phi(i, j - 1, k)) * inv_dz2;
#endif
                rho(i, j, k) = -eps0 * laplace_phi;
            });
    }
}

}  // namespace gourbin
