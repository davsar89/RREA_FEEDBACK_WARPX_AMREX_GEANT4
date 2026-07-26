#include "rrea/LowEnergyFluidState.H"
#include "rrea/RreaConstants.H"
#include "rrea/RreaFieldHandoff.H"

#include <AMReX.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_REAL.H>
#include <AMReX_Utility.H>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>

namespace {

constexpr double pi = 3.141592653589793238462643383279502884;

struct TestDomain {
    amrex::Geometry geom;
    amrex::BoxArray ba;
    amrex::DistributionMapping dm;
};

TestDomain make_domain(
    int nr,
    int nz,
    double r_max_m,
    double z_max_m,
    bool periodic_z = false,
    int index_offset = 0)
{
    amrex::IntVect lo(index_offset);
    amrex::IntVect hi(index_offset);
    hi[0] = index_offset + nr - 1;
#if (AMREX_SPACEDIM >= 2)
    hi[1] = index_offset + nz - 1;
#endif
#if (AMREX_SPACEDIM >= 3)
    lo[2] = 0;
    hi[2] = 0;
#endif
    amrex::Box domain(lo, hi);
    amrex::RealBox real_box;
    real_box.setLo(0, 0.0);
    real_box.setHi(0, r_max_m);
#if (AMREX_SPACEDIM >= 2)
    real_box.setLo(1, 0.0);
    real_box.setHi(1, z_max_m);
#endif
#if (AMREX_SPACEDIM >= 3)
    real_box.setLo(2, 0.0);
    real_box.setHi(2, 1.0);
#endif
    amrex::Vector<int> periodic(AMREX_SPACEDIM, 0);
#if (AMREX_SPACEDIM >= 2)
    if (periodic_z) {
        periodic[1] = 1;
    }
#else
    amrex::ignore_unused(periodic_z);
#endif
    amrex::Geometry geom(domain, &real_box, 0, periodic.data());
    amrex::BoxArray ba(domain);
    ba.maxSize(8);
    amrex::DistributionMapping dm(ba);
    return {geom, ba, dm};
}

void advance_carriers(
    rrea::LowEnergyFluidState& fluid,
    double dt,
    amrex::Geometry const& geom,
    amrex::MultiFab const& efield_x,
    amrex::MultiFab const& efield_z,
    rrea::LowEnergyFluidConfig const& config,
    amrex::MultiFab const* density_ratio = nullptr,
    bool collect_center_diagnostics = true)
{
    if (!std::isfinite(dt) || dt < 0.0) {
        throw std::runtime_error("carrier drift requires finite, non-negative dt");
    }
    fluid.ComputeFluidChargeDensity();
    if (dt == 0.0 || (!config.ion_drift_enable && !config.electron_drift_enable)) {
        return;
    }
    fluid.PrepareImplicitCarrierDrift(geom, config, density_ratio);

    amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM> face_e;
    amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM> face_sigma;
    amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM> face_flux;
    amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM> face_donor;
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        amrex::BoxArray face_ba = fluid.PositiveIonDensity().boxArray();
        face_ba.surroundingNodes(dir);
        face_e[dir] = std::make_unique<amrex::MultiFab>(
            face_ba, fluid.PositiveIonDensity().DistributionMap(), 1, 0);
        face_sigma[dir] = std::make_unique<amrex::MultiFab>(
            face_ba, fluid.PositiveIonDensity().DistributionMap(), 1, 0);
        face_flux[dir] = std::make_unique<amrex::MultiFab>(
            face_ba, fluid.PositiveIonDensity().DistributionMap(), 3, 0);
        face_donor[dir] = std::make_unique<amrex::MultiFab>(
            face_ba, fluid.PositiveIonDensity().DistributionMap(), 3, 0);
    }
    rrea::InitializePhysicalFaceElectricField(
        amrex::GetArrOfPtrs(face_e), efield_x, efield_z, geom);
    fluid.BuildImplicitFaceTransport(
        geom,
        amrex::GetArrOfConstPtrs(face_e),
        config,
        amrex::GetArrOfPtrs(face_sigma),
        amrex::GetArrOfPtrs(face_flux),
        amrex::GetArrOfPtrs(face_donor));
    fluid.ApplyImplicitCarrierDrift(
        dt,
        geom,
        amrex::GetArrOfConstPtrs(face_flux),
        config,
        density_ratio,
        collect_center_diagnostics);
}

double cell_volume_rz(amrex::Geometry const& geom, int i, int j)
{
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    int const radial_lo = geom.Domain().smallEnd(0);
    double const r_lo = plo[0]
        + static_cast<double>(i - radial_lo) * dx[0];
    double const r_hi = r_lo + dx[0];
#if (AMREX_SPACEDIM >= 2)
    amrex::ignore_unused(j);
    double const dz = dx[1];
#else
    amrex::ignore_unused(j);
    double const dz = 1.0;
#endif
    return pi * std::max(r_hi * r_hi - r_lo * r_lo, 0.0) * dz;
}

double center_z(
    amrex::MultiFab const& density,
    amrex::Geometry const& geom)
{
    double count = 0.0;
    double moment = 0.0;
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    auto const domain = geom.Domain();
    for (amrex::MFIter mfi(density, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const arr = density.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
            double const z = plo[1]
                + (static_cast<double>(j - domain.smallEnd(1)) + 0.5) * dx[1];
#else
            amrex::ignore_unused(j);
            double const z = 0.0;
#endif
            double const w = std::max(static_cast<double>(arr(i, j, k)), 0.0)
                * cell_volume_rz(geom, i, j);
            count += w;
            moment += w * z;
        });
    }
    amrex::ParallelDescriptor::ReduceRealSum(count);
    amrex::ParallelDescriptor::ReduceRealSum(moment);
    if (count <= 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return moment / count;
}

double total_count(
    amrex::MultiFab const& density,
    amrex::Geometry const& geom)
{
    double count = 0.0;
    for (amrex::MFIter mfi(density, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const arr = density.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            count += std::max(static_cast<double>(arr(i, j, k)), 0.0)
                * cell_volume_rz(geom, i, j);
        });
    }
    amrex::ParallelDescriptor::ReduceRealSum(count);
    return count;
}

double first_value(amrex::MultiFab const& field)
{
    for (amrex::MFIter mfi(field, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const arr = field.const_array(mfi);
#if (AMREX_SPACEDIM >= 3)
        int const k = bx.smallEnd(2);
#else
        int const k = 0;
#endif
        return static_cast<double>(
            arr(bx.smallEnd(0), bx.smallEnd(1), k));
    }
    return std::numeric_limits<double>::quiet_NaN();
}

void fill_gaussian(
    amrex::MultiFab& density,
    amrex::Geometry const& geom,
    double z0,
    double sigma_z)
{
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    auto const domain = geom.Domain();
    for (amrex::MFIter mfi(density, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const arr = density.array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
            double const z = plo[1]
                + (static_cast<double>(j - domain.smallEnd(1)) + 0.5) * dx[1];
#else
            amrex::ignore_unused(j);
            double const z = 0.0;
#endif
            double const dz = (z - z0) / sigma_z;
            arr(i, j, k) = static_cast<amrex::Real>(std::exp(-0.5 * dz * dz));
        });
    }
}

void require(bool ok, char const* message)
{
    if (!ok) {
        throw std::runtime_error(message);
    }
}

template <typename F>
void require_throws(F&& function, char const* message)
{
    bool threw = false;
    try {
        function();
    } catch (std::runtime_error const&) {
        threw = true;
    }
    require(threw, message);
}

void run_smoke()
{
    auto domain = make_domain(24, 128, 12.0, 128.0);
    rrea::LowEnergyFluidState fluid(domain.ba, domain.dm, 1);
    amrex::MultiFab er(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab ez(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab density_ratio(domain.ba, domain.dm, 1, 0);
    er.setVal(0.0);
    ez.setVal(1000.0);
    density_ratio.setVal(0.25);

    rrea::LowEnergyFluidConfig config;
    config.ion_drift_enable = true;
    config.ion_mobility_model = "reduced_stp_density_scaled";
    config.positive_ion_reduced_mobility_stp_m2_per_vs = 1.4e-4;
    config.negative_ion_reduced_mobility_stp_m2_per_vs = 1.9e-4;
    config.ion_mobility_density_ratio_floor = 0.05;
    config.ion_drift_cfl = 0.5;
    config.transport_density_ratio = 0.25;
    config.attachment_frequency_s = 0.0;
    config.recombination_coefficient_m3_per_s = 0.0;

    auto mobility_domain = make_domain(4, 4, 4.0, 4.0);
    rrea::LowEnergyFluidState mobility_fluid(
        mobility_domain.ba, mobility_domain.dm, 1);
    amrex::MultiFab mobility_density(
        mobility_domain.ba, mobility_domain.dm, 1, 0);
    mobility_density.setVal(0.25);
    mobility_fluid.PositiveIonDensity().setVal(1.0);
    mobility_fluid.ComputeConductivity(config, &mobility_density);
    double const inferred_mu_pos =
        first_value(mobility_fluid.Conductivity()) / rrea::qe;
    require(std::abs(inferred_mu_pos - 5.6e-4) < 1.0e-12,
            "density_ratio=0.25 did not give 4x positive reduced mobility");

    // Attachment and positive/negative recombination are charge-conserving
    // reactions.  Deliberately use unequal explicit source channels so the
    // check cannot pass merely because the total fluid charge is zero.
    {
        rrea::LowEnergyFluidState chemistry(
            mobility_domain.ba, mobility_domain.dm, 1);
        chemistry.LowElectronDensity().setVal(7.0);
        chemistry.PositiveIonDensity().setVal(11.0);
        chemistry.NegativeIonDensity().setVal(3.0);
        chemistry.LowElectronSourceRate().setVal(5.0);
        chemistry.PositiveIonSourceRate().setVal(9.0);
        chemistry.DirectNegativeIonSourceRate().setVal(2.0);
        // Direct carrier edits require a one-time conservative-charge
        // reconstruction; production initializes/restores rho_fluid before
        // chemistry and thereafter advances it from exact sources/currents.
        chemistry.ComputeFluidChargeDensity();
        rrea::LowEnergyFluidConfig chemistry_config;
        chemistry_config.attachment_frequency_s = 3.0;
        chemistry_config.recombination_coefficient_m3_per_s = 0.01;
        chemistry.UpdateFromIonizationSource(0.1, chemistry_config);
        require(
            chemistry.LastReactionChargeConservationResidual()
                <= 512.0 * std::numeric_limits<amrex::Real>::epsilon(),
            "charge-conserving fluid reactions changed local charge");
        require(
            std::abs(first_value(chemistry.FluidChargeDensity()) / rrea::qe - 1.2)
                < 1.0e-12,
            "fluid chemistry charge does not equal the explicit source charge");
    }

    // Conductivity and persisted drift charge must use exactly the same
    // enabled species.  Disabled carriers may intentionally carry zero or
    // otherwise-unused mobility settings.
    {
        rrea::LowEnergyFluidState enabled_fluid(
            mobility_domain.ba, mobility_domain.dm, 1);
        enabled_fluid.LowElectronDensity().setVal(2.0);
        enabled_fluid.PositiveIonDensity().setVal(3.0);
        enabled_fluid.NegativeIonDensity().setVal(5.0);

        rrea::LowEnergyFluidConfig enabled_config;
        enabled_config.electron_drift_enable = true;
        enabled_config.ion_drift_enable = false;
        enabled_config.electron_mobility_model = "absolute";
        enabled_config.electron_mobility_m2_per_vs = 0.25;
        enabled_config.ion_mobility_model = "unused-invalid-model";
        enabled_config.positive_ion_mobility_m2_per_vs = 0.0;
        enabled_config.negative_ion_mobility_m2_per_vs = 0.0;
        enabled_fluid.ComputeConductivity(enabled_config);
        require(
            std::abs(first_value(enabled_fluid.Conductivity())
                    - rrea::qe * 0.25 * 2.0)
                < 1.0e-30,
            "disabled ions contributed to conductivity");

        enabled_config.electron_drift_enable = false;
        enabled_config.ion_drift_enable = true;
        enabled_config.ion_mobility_model = "absolute";
        enabled_config.positive_ion_mobility_m2_per_vs = 0.2;
        enabled_config.negative_ion_mobility_m2_per_vs = 0.3;
        enabled_config.electron_mobility_model = "unused-invalid-model";
        enabled_config.electron_mobility_m2_per_vs = 0.0;
        enabled_fluid.ComputeConductivity(enabled_config);
        require(
            std::abs(first_value(enabled_fluid.Conductivity())
                    - rrea::qe * (0.2 * 3.0 + 0.3 * 5.0))
                < 1.0e-30,
            "disabled electrons contributed to conductivity");

        enabled_config.electron_drift_enable = true;
        enabled_config.electron_mobility_model = "absolute";
        enabled_config.electron_mobility_m2_per_vs = 0.25;
        enabled_fluid.ComputeConductivity(enabled_config);
        require(
            std::abs(first_value(enabled_fluid.Conductivity())
                    - rrea::qe * (0.25 * 2.0 + 0.2 * 3.0 + 0.3 * 5.0))
                < 1.0e-30,
            "simultaneously enabled electron/ion conductivity is inconsistent");

        enabled_config.electron_drift_enable = false;
        enabled_config.ion_drift_enable = false;
        enabled_config.ion_mobility_model = "unused-invalid-model";
        enabled_config.positive_ion_mobility_m2_per_vs = 0.0;
        enabled_config.negative_ion_mobility_m2_per_vs = 0.0;
        enabled_fluid.ComputeConductivity(enabled_config);
        require(
            first_value(enabled_fluid.Conductivity()) == 0.0,
            "conductivity was nonzero with every carrier disabled");

        enabled_config.electron_drift_enable = true;
        enabled_config.electron_mobility_model = "absolute";
        enabled_config.electron_mobility_m2_per_vs = 0.0;
        require_throws(
            [&]() { enabled_fluid.ComputeConductivity(enabled_config); },
            "enabled zero-mobility electron did not fail closed");

        enabled_config.electron_drift_enable = false;
        enabled_config.ion_drift_enable = true;
        enabled_config.positive_ion_mobility_m2_per_vs = 0.0;
        enabled_config.negative_ion_mobility_m2_per_vs = 0.3;
        require_throws(
            [&]() { enabled_fluid.ComputeConductivity(enabled_config); },
            "enabled zero-mobility positive ion did not fail closed");
    }

    // Analytic drift-enable matrix: the same enabled-species contract used by
    // conductivity must control the persisted carrier advection.  With a
    // uniform axial field and an interior Gaussian, the finite-volume first
    // moment translates by sign(q)*mu*Ez*dt while conserving particle count.
    auto require_drift_close = [](double actual, double expected, char const* message) {
        require(std::abs(actual - expected) < 1.0e-8, message);
    };
    {
        double const dt = 0.2;
        double const electron_mu = 2.0e-3;

        rrea::LowEnergyFluidState electron_only(domain.ba, domain.dm, 1);
        fill_gaussian(electron_only.LowElectronDensity(), domain.geom, 72.0, 4.0);
        fill_gaussian(electron_only.PositiveIonDensity(), domain.geom, 72.0, 4.0);
        double const electron_z0 = center_z(
            electron_only.LowElectronDensity(), domain.geom);
        double const positive_z0 = center_z(
            electron_only.PositiveIonDensity(), domain.geom);
        double const electron_total0 = total_count(
            electron_only.LowElectronDensity(), domain.geom);
        double const positive_total0 = total_count(
            electron_only.PositiveIonDensity(), domain.geom);
        rrea::LowEnergyFluidConfig electron_only_config;
        electron_only_config.electron_drift_enable = true;
        electron_only_config.ion_drift_enable = false;
        electron_only_config.electron_mobility_model = "absolute";
        electron_only_config.electron_mobility_m2_per_vs = electron_mu;
        electron_only_config.ion_mobility_model = "unused-invalid-model";
        electron_only_config.positive_ion_mobility_m2_per_vs = 0.0;
        electron_only_config.negative_ion_mobility_m2_per_vs = 0.0;
        rrea::LowEnergyFluidState cfl_rejected(domain.ba, domain.dm, 1);
        fill_gaussian(cfl_rejected.LowElectronDensity(), domain.geom, 72.0, 4.0);
        require_throws(
            [&]() {
                advance_carriers(
                    cfl_rejected,
                    2.0,
                    domain.geom,
                    er,
                    ez,
                    electron_only_config,
                    &density_ratio);
            },
            "full-step electron drift did not fail closed above its outgoing CFL");
        advance_carriers(
            electron_only,
            dt,
            domain.geom,
            er,
            ez,
            electron_only_config,
            &density_ratio);
        require_drift_close(
            center_z(electron_only.LowElectronDensity(), domain.geom) - electron_z0,
            -electron_mu * 1000.0 * dt,
            "electron-only drift did not match -mu_e*Ez*dt");
        require_drift_close(
            center_z(electron_only.PositiveIonDensity(), domain.geom),
            positive_z0,
            "disabled positive ions moved in electron-only drift");
        require(
            std::abs(total_count(electron_only.LowElectronDensity(), domain.geom)
                    - electron_total0) / electron_total0 < 1.0e-12,
            "electron-only drift did not conserve electron count");
        require(
            std::abs(total_count(electron_only.PositiveIonDensity(), domain.geom)
                    - positive_total0) / positive_total0 < 1.0e-12,
            "electron-only drift changed disabled positive-ion count");

        // The speed diagnostic must divide a face flux by its upwind donor
        // density, not by the density of a nearly empty recipient cell.  A
        // negative electron velocity carries density 1 across this sharp front
        // into density 1e-30; the physical speed remains exactly 1 m/s.
        {
            auto front_domain = make_domain(2, 4, 2.0, 4.0);
            rrea::LowEnergyFluidState front_fluid(
                front_domain.ba, front_domain.dm, 1);
            amrex::MultiFab front_er(front_domain.ba, front_domain.dm, 1, 0);
            amrex::MultiFab front_ez(front_domain.ba, front_domain.dm, 1, 0);
            front_er.setVal(0.0);
            front_ez.setVal(4.0);
            front_fluid.LowElectronDensity().setVal(1.0e-30);
            int const front_j = front_domain.geom.Domain().smallEnd(1) + 2;
            for (amrex::MFIter mfi(
                     front_fluid.LowElectronDensity(),
                     amrex::TilingIfNotGPU());
                 mfi.isValid();
                 ++mfi) {
                auto const bx = mfi.validbox();
                auto const density = front_fluid.LowElectronDensity().array(mfi);
                amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
                    if (j >= front_j) {
                        density(i, j, k) = 1.0;
                    }
                });
            }
            rrea::LowEnergyFluidConfig front_config;
            front_config.electron_drift_enable = true;
            front_config.ion_drift_enable = false;
            front_config.electron_mobility_model = "absolute";
            front_config.electron_mobility_m2_per_vs = 0.25;
            front_config.ion_drift_cfl = 0.5;
            constexpr double front_dt = 0.1;
            advance_carriers(
                front_fluid,
                front_dt,
                front_domain.geom,
                front_er,
                front_ez,
                front_config);
            auto const& front_drift =
                front_fluid.LastCarrierDriftDiagnostics();
            require(
                std::abs(front_drift.max_drift_speed_m_per_s - 1.0) < 1.0e-12,
                "sharp-front drift diagnostic divided by recipient density");
            require(
                std::abs(front_drift.cfl_dt_s - 0.5) < 1.0e-12
                    && std::abs(front_drift.max_outgoing_cfl - front_dt)
                        < 1.0e-12
                    && front_drift.substeps == 1,
                "sharp-front drift diagnostic changed the physical CFL");
        }

        rrea::LowEnergyFluidState both_enabled(domain.ba, domain.dm, 1);
        fill_gaussian(both_enabled.LowElectronDensity(), domain.geom, 72.0, 4.0);
        fill_gaussian(both_enabled.PositiveIonDensity(), domain.geom, 72.0, 4.0);
        fill_gaussian(both_enabled.NegativeIonDensity(), domain.geom, 72.0, 4.0);
        double const both_e_z0 = center_z(
            both_enabled.LowElectronDensity(), domain.geom);
        double const both_p_z0 = center_z(
            both_enabled.PositiveIonDensity(), domain.geom);
        double const both_n_z0 = center_z(
            both_enabled.NegativeIonDensity(), domain.geom);
        double const both_e_total0 = total_count(
            both_enabled.LowElectronDensity(), domain.geom);
        double const both_p_total0 = total_count(
            both_enabled.PositiveIonDensity(), domain.geom);
        double const both_n_total0 = total_count(
            both_enabled.NegativeIonDensity(), domain.geom);
        rrea::LowEnergyFluidConfig both_config = config;
        both_config.electron_drift_enable = true;
        both_config.ion_drift_enable = true;
        both_config.electron_mobility_model = "absolute";
        both_config.electron_mobility_m2_per_vs = electron_mu;
        advance_carriers(
            both_enabled,
            dt,
            domain.geom,
            er,
            ez,
            both_config,
            &density_ratio);
        require_drift_close(
            center_z(both_enabled.LowElectronDensity(), domain.geom) - both_e_z0,
            -electron_mu * 1000.0 * dt,
            "both-enabled electron drift did not match -mu_e*Ez*dt");
        require_drift_close(
            center_z(both_enabled.PositiveIonDensity(), domain.geom) - both_p_z0,
            (1.4e-4 / 0.25) * 1000.0 * dt,
            "both-enabled positive-ion drift did not match +mu_pos*Ez*dt");
        require_drift_close(
            center_z(both_enabled.NegativeIonDensity(), domain.geom) - both_n_z0,
            -(1.9e-4 / 0.25) * 1000.0 * dt,
            "both-enabled negative-ion drift did not match -mu_neg*Ez*dt");
        require(
            std::abs(total_count(both_enabled.LowElectronDensity(), domain.geom)
                    - both_e_total0) / both_e_total0 < 1.0e-12
                && std::abs(total_count(both_enabled.PositiveIonDensity(), domain.geom)
                    - both_p_total0) / both_p_total0 < 1.0e-12
                && std::abs(total_count(both_enabled.NegativeIonDensity(), domain.geom)
                    - both_n_total0) / both_n_total0 < 1.0e-12,
            "both-enabled drift did not conserve every carrier count");

        rrea::LowEnergyFluidState all_disabled(domain.ba, domain.dm, 1);
        fill_gaussian(all_disabled.LowElectronDensity(), domain.geom, 72.0, 4.0);
        fill_gaussian(all_disabled.PositiveIonDensity(), domain.geom, 72.0, 4.0);
        fill_gaussian(all_disabled.NegativeIonDensity(), domain.geom, 72.0, 4.0);
        double const disabled_e_z0 = center_z(
            all_disabled.LowElectronDensity(), domain.geom);
        double const disabled_p_z0 = center_z(
            all_disabled.PositiveIonDensity(), domain.geom);
        double const disabled_n_z0 = center_z(
            all_disabled.NegativeIonDensity(), domain.geom);
        rrea::LowEnergyFluidConfig disabled_config;
        disabled_config.electron_drift_enable = false;
        disabled_config.ion_drift_enable = false;
        disabled_config.electron_mobility_model = "unused-invalid-model";
        disabled_config.ion_mobility_model = "unused-invalid-model";
        disabled_config.electron_mobility_m2_per_vs = 0.0;
        disabled_config.positive_ion_mobility_m2_per_vs = 0.0;
        disabled_config.negative_ion_mobility_m2_per_vs = 0.0;
        advance_carriers(
            all_disabled,
            dt,
            domain.geom,
            er,
            ez,
            disabled_config,
            &density_ratio);
        require_drift_close(
            center_z(all_disabled.LowElectronDensity(), domain.geom),
            disabled_e_z0,
            "all-disabled drift moved low-energy electrons");
        require_drift_close(
            center_z(all_disabled.PositiveIonDensity(), domain.geom),
            disabled_p_z0,
            "all-disabled drift moved positive ions");
        require_drift_close(
            center_z(all_disabled.NegativeIonDensity(), domain.geom),
            disabled_n_z0,
            "all-disabled drift moved negative ions");
        require(
            all_disabled.LastCarrierDriftDiagnostics().substeps == 0,
            "all-disabled drift performed an advection substep");
    }

    // periodic_z_fluid_seam_fix (external review 2026-07-10, item 3): carriers
    // crossing a periodic z seam must wrap, not vanish.  Place the positive-ion
    // blob against the upper seam and drift it upward far enough that most of
    // it crosses; exact conservation catches the historical absorbing-seam
    // defect, and the wrapped mass must reappear in the lower quarter.
    {
        auto periodic_domain = make_domain(24, 128, 12.0, 128.0, true);
        rrea::LowEnergyFluidState periodic_fluid(
            periodic_domain.ba, periodic_domain.dm, 1);
        amrex::MultiFab er_p(periodic_domain.ba, periodic_domain.dm, 1, 0);
        amrex::MultiFab ez_p(periodic_domain.ba, periodic_domain.dm, 1, 0);
        amrex::MultiFab den_p(periodic_domain.ba, periodic_domain.dm, 1, 0);
        er_p.setVal(0.0);
        ez_p.setVal(1000.0);
        den_p.setVal(0.25);
        fill_gaussian(
            periodic_fluid.PositiveIonDensity(), periodic_domain.geom, 127.5, 0.15);
        double const wrap_total0 = total_count(
            periodic_fluid.PositiveIonDensity(), periodic_domain.geom);
        auto lower_quarter_count = [&]() {
            double count = 0.0;
            auto const& density = periodic_fluid.PositiveIonDensity();
            for (amrex::MFIter mfi(density, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                auto const bx = mfi.validbox();
                auto const arr = density.const_array(mfi);
                amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
                    if (j >= 32) {
                        return;
                    }
#endif
                    count += std::max(static_cast<double>(arr(i, j, k)), 0.0)
                        * cell_volume_rz(periodic_domain.geom, i, j);
                });
            }
            amrex::ParallelDescriptor::ReduceRealSum(count);
            return count;
        };
        double const wrap_low0 = lower_quarter_count();
        rrea::LowEnergyFluidConfig wrap_config = config;
        wrap_config.electron_drift_enable = false;
        wrap_config.ion_drift_enable = true;
        // +mu_pos/den * Ez * dt = 0.42 m upward.  The narrow blob occupies the
        // last one-metre cell, so its 0.42 outgoing CFL transfers a resolvable
        // fraction through the periodic seam without hidden subcycling.
        advance_carriers(
            periodic_fluid,
            0.75,
            periodic_domain.geom,
            er_p,
            ez_p,
            wrap_config,
            &den_p);
        double const wrap_total1 = total_count(
            periodic_fluid.PositiveIonDensity(), periodic_domain.geom);
        require(
            std::abs(wrap_total1 - wrap_total0) / wrap_total0 < 1.0e-12,
            "periodic-z drift did not conserve carriers across the seam");
        require(
            lower_quarter_count() - wrap_low0 > 0.3 * wrap_total0,
            "periodic-z drift did not wrap carriers across the seam");
    }

    fill_gaussian(fluid.PositiveIonDensity(), domain.geom, 72.0, 4.0);
    fill_gaussian(fluid.NegativeIonDensity(), domain.geom, 72.0, 4.0);
    double const pos_z0 = center_z(fluid.PositiveIonDensity(), domain.geom);
    double const neg_z0 = center_z(fluid.NegativeIonDensity(), domain.geom);
    double const pos_total0 = total_count(fluid.PositiveIonDensity(), domain.geom);
    double const neg_total0 = total_count(fluid.NegativeIonDensity(), domain.geom);

    advance_carriers(
        fluid,
        0.5,
        domain.geom,
        er,
        ez,
        config,
        &density_ratio);

    auto const& drift = fluid.LastCarrierDriftDiagnostics();
    require(drift.substeps > 0, "ion drift did not report substeps");
    double const pos_z1 = center_z(fluid.PositiveIonDensity(), domain.geom);
    double const neg_z1 = center_z(fluid.NegativeIonDensity(), domain.geom);
    require(pos_z1 > pos_z0, "positive ions did not drift with +Ez");
    require(neg_z1 < neg_z0, "negative ions did not drift opposite +Ez");
    require(std::abs(total_count(fluid.PositiveIonDensity(), domain.geom) - pos_total0)
                / std::max(pos_total0, 1.0) < 1.0e-8,
            "positive ion count changed in interior drift smoke");
    require(std::abs(total_count(fluid.NegativeIonDensity(), domain.geom) - neg_total0)
                / std::max(neg_total0, 1.0) < 1.0e-8,
            "negative ion count changed in interior drift smoke");

    // AMReX permits index domains whose small end is not zero.  Geometry
    // coordinates and RZ shell volumes must depend on the offset from the
    // domain small end, not on the raw integer index.
    {
        auto shifted = make_domain(8, 32, 4.0, 32.0, false, 7);
        rrea::LowEnergyFluidState shifted_fluid(shifted.ba, shifted.dm, 1);
        amrex::MultiFab shifted_er(shifted.ba, shifted.dm, 1, 0);
        amrex::MultiFab shifted_ez(shifted.ba, shifted.dm, 1, 0);
        amrex::MultiFab shifted_density(shifted.ba, shifted.dm, 1, 0);
        shifted_er.setVal(0.0);
        shifted_ez.setVal(1000.0);
        shifted_density.setVal(0.25);
        fill_gaussian(
            shifted_fluid.PositiveIonDensity(), shifted.geom, 16.0, 2.0);
        double const shifted_z0 = center_z(
            shifted_fluid.PositiveIonDensity(), shifted.geom);
        double const shifted_total0 = total_count(
            shifted_fluid.PositiveIonDensity(), shifted.geom);
        require(
            std::abs(shifted_z0 - 16.0) < 1.0e-10,
            "nonzero-index geometry mapped the carrier center incorrectly");
        advance_carriers(
            shifted_fluid,
            0.5,
            shifted.geom,
            shifted_er,
            shifted_ez,
            config,
            &shifted_density);
        double const shifted_z1 = center_z(
            shifted_fluid.PositiveIonDensity(), shifted.geom);
        require(
            std::abs(shifted_z1 - shifted_z0 - 0.28) < 1.0e-8,
            "nonzero-index geometry changed the physical drift distance");
        require(
            std::abs(total_count(
                         shifted_fluid.PositiveIonDensity(), shifted.geom)
                    - shifted_total0)
                    / shifted_total0
                < 1.0e-12,
            "nonzero-index geometry did not conserve carrier count");
    }

    // density_scaled_fluid_coefficients (EM/fluid review 2026-07): the exact
    // exponential attachment update at two density ratios must reproduce
    // ne(dt) = ne0 * exp(-nu(rho) * dt) with nu = nu2*rho + nu3*rho^2.
    {
        auto att_domain = make_domain(4, 4, 4.0, 4.0);
        rrea::LowEnergyFluidConfig att_config;
        att_config.attachment_model = "density_scaled";
        att_config.attachment_nu2_stp_s = 1.0e7;
        att_config.attachment_nu3_stp_s = 1.0e8;
        double const dt = 1.0e-7;
        for (double rho : {1.0, 0.25}) {
            rrea::LowEnergyFluidState att_fluid(att_domain.ba, att_domain.dm, 1);
            amrex::MultiFab att_density(att_domain.ba, att_domain.dm, 1, 0);
            att_density.setVal(static_cast<amrex::Real>(rho));
            att_fluid.LowElectronDensity().setVal(1.0e12);
            att_fluid.UpdateFromIonizationSource(dt, att_config, &att_density);
            double const nu = att_config.attachment_nu2_stp_s * rho
                + att_config.attachment_nu3_stp_s * rho * rho;
            double const expected = 1.0e12 * std::exp(-nu * dt);
            double const got = first_value(att_fluid.LowElectronDensity());
            require(std::abs(got - expected) / expected < 1.0e-12,
                    "density-scaled attachment did not match exact exponential");
            double const attached = first_value(att_fluid.NegativeIonDensity());
            require(std::abs(attached - (1.0e12 - expected)) / 1.0e12 < 1.0e-12,
                    "attached electrons did not appear as negative ions");
        }
        // The constant model must ignore the density field entirely.
        rrea::LowEnergyFluidConfig const_config;
        const_config.attachment_model = "constant";
        const_config.attachment_frequency_s = 2.0e6;
        rrea::LowEnergyFluidState const_fluid(att_domain.ba, att_domain.dm, 1);
        amrex::MultiFab att_density(att_domain.ba, att_domain.dm, 1, 0);
        att_density.setVal(0.25);
        const_fluid.LowElectronDensity().setVal(1.0e12);
        const_fluid.UpdateFromIonizationSource(dt, const_config, &att_density);
        double const expected_const = 1.0e12 * std::exp(-2.0e6 * dt);
        require(std::abs(first_value(const_fluid.LowElectronDensity()) - expected_const)
                    / expected_const < 1.0e-12,
                "constant attachment model changed behavior");
    }

    auto domain_zero = make_domain(8, 16, 4.0, 16.0);
    rrea::LowEnergyFluidState zero(domain_zero.ba, domain_zero.dm, 1);
    amrex::MultiFab zerofield(domain_zero.ba, domain_zero.dm, 1, 0);
    amrex::MultiFab zerodensity(domain_zero.ba, domain_zero.dm, 1, 0);
    zerofield.setVal(0.0);
    zerodensity.setVal(0.25);
    fill_gaussian(zero.PositiveIonDensity(), domain_zero.geom, 8.0, 2.0);
    double const zero_z0 = center_z(zero.PositiveIonDensity(), domain_zero.geom);
    advance_carriers(
        zero,
        10.0,
        domain_zero.geom,
        zerofield,
        zerofield,
        config,
        &zerodensity);
    double const zero_z1 = center_z(zero.PositiveIonDensity(), domain_zero.geom);
    require(std::abs(zero_z1 - zero_z0) < 1.0e-12, "zero-field drift moved ions");
}

}  // namespace

int main(int argc, char** argv)
{
    amrex::Initialize(argc, argv);
    int result = 0;
    try {
        run_smoke();
        amrex::Print() << "rrea_low_energy_fluid_smoke passed\n";
    } catch (std::exception const& exc) {
        result = 1;
        amrex::AllPrint() << "rrea_low_energy_fluid_smoke failed: "
                          << exc.what() << "\n";
    }
    amrex::Finalize();
    return result;
}
