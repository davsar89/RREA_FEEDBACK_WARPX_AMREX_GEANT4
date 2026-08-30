#include "rrea/RreaAmrexAdvance.H"
#include "rrea/RreaSmokeRequire.H"
#include "rrea/RreaConstants.H"

#include <AMReX.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Print.H>

#include <limits>
#include <stdexcept>
#include <vector>

namespace {

struct TestDomain {
    amrex::Geometry geom;
    amrex::BoxArray ba;
    amrex::DistributionMapping dm;
};

TestDomain make_domain()
{
    amrex::IntVect lo(0);
    amrex::IntVect hi(0);
    hi[0] = 15;
#if (AMREX_SPACEDIM >= 2)
    hi[1] = 31;
#endif
    amrex::Box domain(lo, hi);
    amrex::RealBox real_box;
    real_box.setLo(0, 0.0);
    real_box.setHi(0, 16.0);
#if (AMREX_SPACEDIM >= 2)
    real_box.setLo(1, 0.0);
    real_box.setHi(1, 32.0);
#endif
    amrex::Vector<int> periodic(AMREX_SPACEDIM, 0);
    amrex::Geometry geom(domain, &real_box, 0, periodic.data());
    amrex::BoxArray ba(domain);
    ba.maxSize(8);
    return {geom, ba, amrex::DistributionMapping(ba)};
}

using rrea::smoke::require;
using rrea::smoke::require_throws;

void run_maxwell_material_continuity_smoke()
{
    auto domain = make_domain();
    amrex::MultiFab phi(domain.ba, domain.dm, 1, 1);
    amrex::MultiFab rho(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab er(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab ez(domain.ba, domain.dm, 1, 0);
    phi.setVal(0.0);
    rho.setVal(0.0);
    er.setVal(0.0);
    ez.setVal(0.0);
    rrea::RreaAmrexLevelBinding binding{
        domain.geom, domain.ba, domain.dm,
        &phi, &rho, nullptr, &er, &ez, nullptr};
    rrea::RreaAmrexAdvance advance({binding}, 1);
    rrea::RreaAmrexAdvanceConfig config;
    config.minimum_represented_charge_e = 1.0;
    config.fluid.electron_drift_enable = true;
    config.fluid.ion_drift_enable = true;
    config.fluid.attachment_frequency_s = 0.0;
    config.fluid.ion_ion_recombination_coefficient_m3_per_s = 0.0;
    advance.InitializeBackgroundState(
        config.field_initializer,
        rrea::BackgroundFieldInitializationMode::InitializeAnalyticField);
    advance.PrimeMaxwellContinuityReference();

    int constexpr pad = 2;
    int const nr = domain.geom.Domain().length(0);
    int const nz = domain.geom.Domain().length(1);
    std::vector<double> jr(
        static_cast<std::size_t>(nr + pad + 1) * (nz + 2 * pad), 0.0);
    std::vector<double> jz(
        static_cast<std::size_t>(nr + pad) * (nz + 2 * pad + 1), 0.0);
    double constexpr stable_dt_s = 1.0e-9;
    advance.BindKineticCurrent(&jr, &jz, pad, rrea::qe);
    advance.AdvanceOneStep(stable_dt_s, config);
    require(
        advance.LastDiagnostics().maxwell_charge_continuity_max_relative
            <= 1.0e-14,
        "zero-source Maxwell step failed material continuity");

    // The material-continuity norm is mixed relative/absolute: its absolute
    // scale is the smallest normal double, so physically empty subnormal
    // charge tails cannot become false O(1) relative defects.
    rho.setVal(std::numeric_limits<double>::denorm_min());
    advance.BindKineticCurrent(&jr, &jz, pad, rrea::qe);
    advance.AdvanceOneStep(stable_dt_s, config);
    require(
        advance.LastDiagnostics().maxwell_charge_continuity_max_relative
            <= 1.0e-14,
        "subnormal Maxwell charge tail produced a false continuity defect");

    // Reproduce the two distinct subnormal magnitudes seen in the failed
    // production tail, not only a one-ULP creation from zero.
    rho.setVal(-3.55e-320);
    advance.PrimeMaxwellContinuityReference();
    rho.setVal(-8.32e-320);
    advance.BindKineticCurrent(&jr, &jz, pad, rrea::qe);
    advance.AdvanceOneStep(stable_dt_s, config);
    require(
        advance.LastDiagnostics().maxwell_charge_continuity_max_relative
            <= rrea::kMaterialContinuityRelativeTolerance,
        "distinct subnormal Maxwell charge tails exceeded the absolute floor");

    // A full 1 ns outer step would have dt*sigma/eps0=0.25.  Adaptive shared
    // coupling must choose four steps (0.0625 each) without weakening the
    // per-substep 0.1 bound or losing material continuity.
    double constexpr full_step_relaxation = 0.25;
    double const sigma = full_step_relaxation * rrea::kMaxwellEps0
        / stable_dt_s;
    double const ne = sigma / (rrea::qe * config.fluid.electron_mobility_m2_per_vs);
    rho.setVal(0.0);
    advance.Fluid(0).SetVal(0.0);
    advance.Fluid(0).LowElectronDensity().setVal(ne);
    advance.Fluid(0).FluidChargeDensity().setVal(-rrea::qe * ne);
    advance.PrimeMaxwellContinuityReference();
    advance.BindKineticCurrent(&jr, &jz, pad, rrea::qe);
    advance.AdvanceOneStep(stable_dt_s, config);
    require(
        std::abs(
            advance.LastDiagnostics().maxwell_max_dt_sigma_face_over_eps0
            - 0.25 * full_step_relaxation) < 1.0e-12,
        "fluid/Maxwell coupling chose the wrong conductive substep size");
    require(
        advance.LastDiagnostics().maxwell_charge_continuity_max_relative
            <= rrea::kMaterialContinuityRelativeTolerance,
        "time-averaged substep current failed full-step continuity");

    // A 0.25 outer-step reaction number selects four material steps at the
    // default 0.08 target; symmetric half reactions preserve exact constant
    // attachment in the zero-field/no-transport limit.
    advance.Fluid(0).SetVal(0.0);
    advance.Fluid(0).LowElectronDensity().setVal(1.0);
    advance.Fluid(0).FluidChargeDensity().setVal(-rrea::qe);
    config.fluid.attachment_frequency_s = 0.25 / stable_dt_s;
    advance.PrimeMaxwellContinuityReference();
    advance.BindKineticCurrent(&jr, &jz, pad, rrea::qe);
    advance.AdvanceOneStep(stable_dt_s, config);
    require(advance.LastDiagnostics().material_substeps == 4,
            "reaction stiffness selected the wrong material substep count");
    require(std::abs(advance.LastDiagnostics().fluid_max_reaction_number - 0.0625)
                < 1.0e-14,
            "realized reaction stiffness diagnostic is wrong");
    require(
        std::abs(advance.Fluid(0).LowElectronDensity().min(0, 0, false)
                 - std::exp(-0.25)) < 1.0e-14,
        "symmetric material substeps changed exact constant attachment");
    config.fluid.attachment_frequency_s = 0.0;

    advance.Fluid(0).SetVal(0.0);
    rho.setVal(0.0);
    advance.PrimeMaxwellContinuityReference();
    rho.setVal(1.0e-12);
    advance.BindKineticCurrent(&jr, &jz, pad, rrea::qe);
    require_throws(
        [&]() { advance.AdvanceOneStep(stable_dt_s, config); },
        "Maxwell accepted charge creation without current");

    rho.setVal(0.0);
    advance.PrimeMaxwellContinuityReference();
    advance.BindKineticCurrent(&jr, &jz, pad, rrea::qe);
    require_throws(
        [&]() { advance.AdvanceOneStep(3.0e-9, config); },
        "Maxwell accepted a timestep above the two-dimensional Yee CFL");

    config.material_conduction_target = 0.2;
    advance.BindKineticCurrent(&jr, &jz, pad, rrea::qe);
    require_throws(
        [&]() { advance.AdvanceOneStep(stable_dt_s, config); },
        "Maxwell accepted a material target above its guard");
}

void run_conditioned_continuity_case(
    double minimum_charge_e,
    double particle_charge_e,
    double fluid_charge_e,
    double residual_charge_e,
    bool should_pass)
{
    auto domain = make_domain();
    amrex::MultiFab phi(domain.ba, domain.dm, 1, 1);
    amrex::MultiFab rho(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab er(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab ez(domain.ba, domain.dm, 1, 0);
    phi.setVal(0.0);
    rho.setVal(0.0);
    er.setVal(0.0);
    ez.setVal(0.0);
    rrea::RreaAmrexLevelBinding binding{
        domain.geom, domain.ba, domain.dm,
        &phi, &rho, nullptr, &er, &ez, nullptr};
    rrea::RreaAmrexAdvance advance({binding}, 1);
    rrea::RreaAmrexAdvanceConfig config;
    config.minimum_represented_charge_e = minimum_charge_e;
    config.fluid.electron_drift_enable = true;
    config.fluid.ion_drift_enable = true;
    config.fluid.attachment_frequency_s = 0.0;
    config.fluid.ion_ion_recombination_coefficient_m3_per_s = 0.0;
    advance.InitializeBackgroundState(
        config.field_initializer,
        rrea::BackgroundFieldInitializationMode::InitializeAnalyticField);
    advance.PrimeMaxwellContinuityReference();

    int constexpr target_i = 4;
    int constexpr target_j = 5;
    auto const dx = domain.geom.CellSizeArray();
    double const r_lo = target_i * dx[0];
    double const r_hi = r_lo + dx[0];
    double const volume = rrea::pi * (r_hi * r_hi - r_lo * r_lo) * dx[1];
    auto set_cell = [&](amrex::MultiFab& field, int i, int j, double value) {
        for (amrex::MFIter mfi(field); mfi.isValid(); ++mfi) {
            auto const bx = mfi.validbox();
            if (bx.contains(amrex::IntVect(AMREX_D_DECL(i, j, 0)))) {
                field[mfi](
                    amrex::IntVect(AMREX_D_DECL(i, j, 0)), 0) = value;
            }
        }
    };
    set_cell(
        rho, target_i, target_j, rrea::qe * particle_charge_e / volume);
    set_cell(
        advance.Fluid(0).FluidChargeDensity(),
        target_i,
        target_j,
        rrea::qe * fluid_charge_e / volume);

    int constexpr pad = 2;
    int const nr = domain.geom.Domain().length(0);
    int const nz = domain.geom.Domain().length(1);
    int const nr_pad = nr + pad;
    std::vector<double> jr(
        static_cast<std::size_t>(nr_pad + 1) * (nz + 2 * pad), 0.0);
    std::vector<double> jz(
        static_cast<std::size_t>(nr_pad) * (nz + 2 * pad + 1), 0.0);
    double constexpr dt_s = 1.0e-9;
    double const net_charge_e = particle_charge_e + fluid_charge_e;
    std::size_t const upper_face = static_cast<std::size_t>(target_i)
        + static_cast<std::size_t>(nr_pad) * (target_j + pad + 1);
    if (amrex::ParallelDescriptor::IOProcessor()) {
        jz[upper_face] = (-net_charge_e + residual_charge_e) / dt_s;
    }
    set_cell(
        rho,
        target_i,
        target_j + 1,
        rrea::qe * (-net_charge_e + residual_charge_e) / volume);
    advance.BindKineticCurrent(&jr, &jz, pad, rrea::qe);

    if (should_pass) {
        advance.AdvanceOneStep(dt_s, config);
        auto const& diagnostics = advance.LastDiagnostics();
        require(
            diagnostics.maxwell_charge_continuity_max_relative
                <= rrea::kMaterialContinuityRelativeTolerance,
            "conditioned continuity fixture rejected a representational residual");
        require(
            std::abs(
                diagnostics.maxwell_charge_continuity_max_abs_e_per_cell
                - std::abs(residual_charge_e))
                <= 1.0e-8 * std::max(std::abs(residual_charge_e), 1.0),
            "conditioned continuity fixture reported the wrong absolute residual");
    } else {
        require_throws(
            [&]() { advance.AdvanceOneStep(dt_s, config); },
            "conditioned continuity fixture accepted an unrepresented charge");
    }
}

void run_conditioned_continuity_smoke()
{
    // Express the recorded cancellation case in units of the minimum
    // represented macro charge.  The fixture therefore has no production
    // seed-count or represented-electron setting to go stale.
    double constexpr minimum_charge_e = 1.0;
    double const allowance =
        rrea::kMaterialContinuityAbsoluteMacroFraction * minimum_charge_e;
    double constexpr particle_e = -0.020957538863424576;
    double constexpr fluid_e = 0.02191829374705534;
    double constexpr observed_residual_e = 2.8093064505064065e-13;
    run_conditioned_continuity_case(
        minimum_charge_e, particle_e, fluid_e, observed_residual_e, true);
    run_conditioned_continuity_case(
        minimum_charge_e, particle_e, fluid_e, 0.99 * allowance, true);
    run_conditioned_continuity_case(
        minimum_charge_e, particle_e, fluid_e, 1.01 * allowance, false);
    run_conditioned_continuity_case(
        minimum_charge_e, particle_e, fluid_e, minimum_charge_e, false);
}

}  // namespace

int main(int argc, char** argv)
{
    amrex::Initialize(argc, argv);
    int result = 0;
    try {
        run_maxwell_material_continuity_smoke();
        run_conditioned_continuity_smoke();
        amrex::Print() << "rrea_amrex_advance_smoke passed\n";
    } catch (std::exception const& exc) {
        result = 1;
        amrex::AllPrint() << "rrea_amrex_advance_smoke failed: "
                          << exc.what() << "\n";
    }
    amrex::Finalize();
    return result;
}
