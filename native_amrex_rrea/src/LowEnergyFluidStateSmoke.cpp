#include "rrea/LowEnergyFluidState.H"
#include "rrea/RreaConstants.H"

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
#include <stdexcept>

namespace {

constexpr double pi = 3.141592653589793238462643383279502884;

struct TestDomain {
    amrex::Geometry geom;
    amrex::BoxArray ba;
    amrex::DistributionMapping dm;
};

TestDomain make_domain(int nr, int nz, double r_max_m, double z_max_m)
{
    amrex::IntVect lo(0);
    amrex::IntVect hi(0);
    hi[0] = nr - 1;
#if (AMREX_SPACEDIM >= 2)
    hi[1] = nz - 1;
#endif
#if (AMREX_SPACEDIM >= 3)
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
    amrex::Geometry geom(domain, &real_box, 0, periodic.data());
    amrex::BoxArray ba(domain);
    ba.maxSize(8);
    amrex::DistributionMapping dm(ba);
    return {geom, ba, dm};
}

double cell_volume_rz(amrex::Geometry const& geom, int i, int j)
{
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    double const r_lo = plo[0] + static_cast<double>(i) * dx[0];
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
    for (amrex::MFIter mfi(density, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const arr = density.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
            double const z = plo[1] + (static_cast<double>(j) + 0.5) * dx[1];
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
    for (amrex::MFIter mfi(density, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const arr = density.array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
            double const z = plo[1] + (static_cast<double>(j) + 0.5) * dx[1];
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

    fill_gaussian(fluid.PositiveIonDensity(), domain.geom, 72.0, 4.0);
    fill_gaussian(fluid.NegativeIonDensity(), domain.geom, 72.0, 4.0);
    double const pos_z0 = center_z(fluid.PositiveIonDensity(), domain.geom);
    double const neg_z0 = center_z(fluid.NegativeIonDensity(), domain.geom);
    double const pos_total0 = total_count(fluid.PositiveIonDensity(), domain.geom);
    double const neg_total0 = total_count(fluid.NegativeIonDensity(), domain.geom);

    fluid.UpdateIonDriftFiniteVolume(
        5.0, domain.geom, er, ez, config, &density_ratio);

    auto const& drift = fluid.LastIonDriftDiagnostics();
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
    zero.UpdateIonDriftFiniteVolume(
        10.0, domain_zero.geom, zerofield, zerofield, config, &zerodensity);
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
