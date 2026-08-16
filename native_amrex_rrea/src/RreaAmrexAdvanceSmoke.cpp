#include "rrea/RreaAmrexAdvance.H"
#include "rrea/RreaConstants.H"
#include "rrea/RreaFieldInitializer.H"
#include "rrea/RreaInteractionTables.H"
#include "RreaClosureSmokeBundle.H"

#include <AMReX.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MFIter.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_REAL.H>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

namespace {

struct TestDomain {
    amrex::Geometry geom;
    amrex::BoxArray ba;
    amrex::DistributionMapping dm;
};

TestDomain make_domain(int index_offset = 0)
{
    amrex::IntVect lo(index_offset);
    amrex::IntVect hi(index_offset);
    hi[0] = index_offset + 15;
#if (AMREX_SPACEDIM >= 2)
    hi[1] = index_offset + 31;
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
    amrex::DistributionMapping dm(ba);
    return {geom, ba, dm};
}

double first_value(amrex::MultiFab const& field);
void require(bool condition, char const* message);

void run_shifted_field_initializer_smoke()
{
    auto base = make_domain();
    auto shifted = make_domain(7);
    amrex::MultiFab base_phi(base.ba, base.dm, 1, 1);
    amrex::MultiFab shifted_phi(shifted.ba, shifted.dm, 1, 1);
    amrex::MultiFab base_ez(base.ba, base.dm, 1, 0);
    amrex::MultiFab shifted_ez(shifted.ba, shifted.dm, 1, 0);
    amrex::MultiFab base_rho(base.ba, base.dm, 1, 0);
    amrex::MultiFab shifted_rho(shifted.ba, shifted.dm, 1, 0);
    rrea::FieldInitializerConfig config;
    rrea::RreaFieldInitializer::InitializePhi(base_phi, base.geom, config);
    rrea::RreaFieldInitializer::InitializePhi(
        shifted_phi, shifted.geom, config);
    rrea::RreaFieldInitializer::InitializeEz(base_ez, base.geom, config);
    rrea::RreaFieldInitializer::InitializeEz(
        shifted_ez, shifted.geom, config);
    rrea::RreaFieldInitializer::ComputeBackgroundChargeDensity(
        base_rho, base_phi, base.geom);
    rrea::RreaFieldInitializer::ComputeBackgroundChargeDensity(
        shifted_rho, shifted_phi, shifted.geom);

    double const tolerance = 128.0
        * std::numeric_limits<amrex::Real>::epsilon();
    require(
        std::abs(first_value(base_phi) - first_value(shifted_phi))
                <= tolerance
                    * std::max(1.0, std::abs(first_value(base_phi)))
            && std::abs(first_value(base_ez) - first_value(shifted_ez))
                <= tolerance
                    * std::max(1.0, std::abs(first_value(base_ez)))
            && std::abs(first_value(base_rho) - first_value(shifted_rho))
                <= tolerance
                    * std::max(1.0, std::abs(first_value(base_rho))),
        "field initialization depends on the arbitrary AMReX domain index origin");
}

double first_value(amrex::MultiFab const& field)
{
    for (amrex::MFIter mfi(field, false); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const value = field.const_array(mfi);
        return static_cast<double>(value(
            bx.smallEnd(0),
#if (AMREX_SPACEDIM >= 2)
            bx.smallEnd(1),
#else
            0,
#endif
#if (AMREX_SPACEDIM >= 3)
            bx.smallEnd(2)
#else
            0
#endif
        ));
    }
    throw std::runtime_error("empty test field");
}

void require(bool condition, char const* message)
{
    if (!condition) {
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
    auto domain = make_domain();
    amrex::MultiFab phi(domain.ba, domain.dm, 1, 1);
    amrex::MultiFab rho(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab er(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab ez(domain.ba, domain.dm, 1, 0);
    phi.setVal(0.0);
    // Deliberately non-neutral PIC charge: the final Gauss/flux acceptance
    // check must not pass vacuously because equal electron/ion fluids cancel.
    rho.setVal(2.5e-12);
    er.setVal(0.0);
    ez.setVal(0.0);

    rrea::RreaAmrexLevelBinding binding{
        domain.geom,
        domain.ba,
        domain.dm,
        &phi,
        &rho,
        nullptr,
        &er,
        &ez,
        nullptr};
    rrea::RreaAmrexAdvance advance({binding}, 1);
    rrea::RreaAmrexAdvanceConfig config;
    config.poisson.relative_tolerance = 1.0e-10;
    config.poisson.absolute_tolerance = 1.0e-12;
    config.poisson.verbose = 0;
    config.collect_electrostatic_charge_diagnostics = true;

    require_throws(
        [&]() { advance.AdvanceOneStep(1.0e-9, config); },
        "evolution silently initialized its background state");

    auto& fluid = advance.Fluid(0);
    fluid.LowElectronDensity().setVal(1.0e6);
    fluid.PositiveIonDensity().setVal(1.0e6);
    fluid.LowElectronSourceRate().setVal(123.0);
    double const ne_before = first_value(fluid.LowElectronDensity());
    double const source_before = first_value(fluid.LowElectronSourceRate());

    advance.InitializeBackgroundState(
        config.field_initializer,
        rrea::BackgroundFieldInitializationMode::InitializeAnalyticField);
    advance.SolveInitialElectrostaticState(config);
    require(first_value(fluid.LowElectronDensity()) == ne_before,
            "static initialization changed a primary fluid density");
    require(first_value(fluid.LowElectronSourceRate()) == source_before,
            "static initialization consumed an event source");
    auto const& init_diag = advance.LastDiagnostics();
    require(init_diag.has_static_solve && !init_diag.has_implicit_solve,
            "static initialization reported the wrong solve phases");
    require(init_diag.static_solve.static_solve,
            "static initialization used a nonzero-dt operator");

    phi.setVal(123.0);
    er.setVal(456.0);
    ez.setVal(789.0);
    advance.InitializeBackgroundState(
        config.field_initializer,
        rrea::BackgroundFieldInitializationMode::PreserveBoundField);
    require(first_value(phi) == 123.0
            && first_value(er) == 456.0
            && first_value(ez) == 789.0,
            "restart background initialization overwrote bound fields");

    advance.AdvanceOneStep(1.0e-9, config);
    auto const& step_diag = advance.LastDiagnostics();
    require(step_diag.has_implicit_solve && !step_diag.has_static_solve,
            "evolution did not use the single implicit face-current solve");
    require(!step_diag.implicit_solve.static_solve,
            "evolution implicit solve used a zero-dt operator");
    require(step_diag.carrier_picard_iterations >= 2
                && step_diag.carrier_picard_iterations <= 20
                && step_diag.carrier_picard_donor_changes == 0
                && step_diag.carrier_picard_normalized_current_change <= 1.0e-10,
            "face-current Picard iteration did not satisfy its convergence contract");
    require(fluid.LastCarrierDriftDiagnostics().substeps == 1
                && fluid.LastCarrierDriftDiagnostics().max_outgoing_cfl
                    <= config.fluid.ion_drift_cfl
                && fluid.LastCarrierDriftDiagnostics()
                    .max_normalized_continuity_residual
                    <= 512.0 * std::numeric_limits<amrex::Real>::epsilon(),
            "full-step carrier update violated CFL or continuity");
    double const identity_tolerance = 1024.0
        * std::numeric_limits<amrex::Real>::epsilon();
    require(step_diag.max_normalized_reaction_charge_residual
                <= identity_tolerance
            && step_diag.max_normalized_face_current_residual
                <= identity_tolerance
            && step_diag.max_normalized_charge_continuity_residual
                <= identity_tolerance,
            "reaction, face-current, or post-drift charge identity failed");
    require(step_diag.level_charge.size() == 1,
            "charge diagnostics omitted the AMReX level");
    // rho is uniform and read-only across the advance, so the annular cell
    // volumes must telescope to the closed form rho*pi*R^2*Z on this domain.
    double const seeded_charge_c = 2.5e-12 * rrea::pi * 16.0 * 16.0
        * (AMREX_SPACEDIM >= 2 ? 32.0 : 1.0);
    require(std::abs(step_diag.level_charge[0].particle_charge_c - seeded_charge_c)
                <= identity_tolerance * seeded_charge_c,
            "integrated PIC charge lost the analytic seeded charge");
    amrex::Print() << "RreaAmrexAdvanceSmoke: implicit normalized residual = "
                   << step_diag.implicit_solve.normalized_final_residual
                   << ", boundary-flux mismatch = "
                   << step_diag.implicit_solve.normalized_boundary_flux_mismatch
                   << ", final = "
                   << step_diag.implicit_solve.final_residual_norm_inf
                   << ", rhs = " << step_diag.implicit_solve.rhs_norm_inf
                   << ", initial = "
                   << step_diag.implicit_solve.initial_residual_norm_inf
                   << ", integrated rhs = "
                   << step_diag.implicit_solve.rhs_integral
                   << ", integrated boundary flux = "
                   << step_diag.implicit_solve.boundary_flux_integral
                   << ", post-drift weighted Gauss residual = "
                   << step_diag.max_weighted_post_drift_gauss_residual << "\n";
    double const solve_scale = std::max(
        step_diag.implicit_solve.rhs_norm_inf,
        step_diag.implicit_solve.initial_residual_norm_inf);
    double const allowed_residual = config.poisson.absolute_tolerance
        + config.poisson.relative_tolerance * solve_scale;
    require(std::isfinite(step_diag.implicit_solve.final_residual_norm_inf)
            && step_diag.implicit_solve.final_residual_norm_inf
                <= allowed_residual * (1.0 + identity_tolerance),
            "implicit algebraic residual exceeds its configured solver tolerance");
    require(std::isfinite(step_diag.max_weighted_post_drift_gauss_residual)
            && step_diag.max_weighted_post_drift_gauss_residual
                <= allowed_residual
                    + identity_tolerance * std::max(
                        solve_scale,
                        step_diag.post_drift_gauss_residual_scale),
            "post-drift charge and face field violate Gauss's law at solver tolerance");
    require(std::isfinite(step_diag.implicit_solve.rhs_integral)
            && std::isfinite(step_diag.implicit_solve.boundary_flux_integral)
            && std::abs(step_diag.implicit_solve.rhs_integral) > 1.0e-12,
            "implicit Gauss/flux acceptance case has no meaningful net charge");
    require(
        std::isfinite(step_diag.implicit_solve.normalized_boundary_flux_mismatch)
            && std::isfinite(step_diag.implicit_solve.boundary_flux_integral),
        "implicit boundary-flux diagnostic is non-finite");
}

void run_picard_donor_flip_smoke()
{
    auto domain = make_domain();
    amrex::MultiFab phi(domain.ba, domain.dm, 1, 1);
    amrex::MultiFab rho(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab er(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab ez(domain.ba, domain.dm, 1, 0);
    phi.setVal(0.0);
    rho.setVal(0.0);
    er.setVal(0.0);
    // Start the Picard donor map with the opposite axial sign from the
    // analytic boundary field.  The first solve must flip materially carrying
    // electron donors; subsequent solves must settle to the exact fixed point.
    ez.setVal(400000.0);

    rrea::RreaAmrexLevelBinding binding{
        domain.geom,
        domain.ba,
        domain.dm,
        &phi,
        &rho,
        nullptr,
        &er,
        &ez,
        nullptr};
    rrea::RreaAmrexAdvance advance({binding}, 1);
    rrea::RreaAmrexAdvanceConfig config;
    config.poisson.relative_tolerance = 1.0e-10;
    config.poisson.absolute_tolerance = 1.0e-12;
    config.poisson.verbose = 0;
    config.fluid.electron_drift_enable = true;
    config.fluid.ion_drift_enable = false;
    config.fluid.attachment_frequency_s = 0.0;
    config.fluid.recombination_coefficient_m3_per_s = 0.0;
    advance.Fluid(0).LowElectronDensity().setVal(1.0e6);
    advance.InitializeBackgroundState(
        config.field_initializer,
        rrea::BackgroundFieldInitializationMode::PreserveBoundField);
    advance.AdvanceOneStep(1.0e-9, config);

    auto const& diag = advance.LastDiagnostics();
    require(
        diag.carrier_picard_total_donor_changes > 0,
        "adversarial Picard case did not exercise a donor-sign flip");
    require(
        diag.carrier_picard_iterations >= 3
            && diag.carrier_picard_donor_changes == 0
            && diag.carrier_picard_normalized_current_change <= 1.0e-10,
        "Picard iteration did not reconverge after a material donor-sign flip");
    require(
        first_value(ez) < 0.0,
        "adversarial Picard solve did not recover the boundary-field sign");
}

void run_subnormal_face_current_smoke()
{
    auto domain = make_domain();
    amrex::MultiFab phi(domain.ba, domain.dm, 1, 1);
    amrex::MultiFab rho(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab er(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab ez(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab density_ratio(domain.ba, domain.dm, 1, 1);
    phi.setVal(0.0);
    rho.setVal(0.0);
    er.setVal(0.0);
    ez.setVal(0.0);
    density_ratio.setVal(0.5);

    rrea::RreaAmrexLevelBinding binding{
        domain.geom,
        domain.ba,
        domain.dm,
        &phi,
        &rho,
        nullptr,
        &er,
        &ez,
        &density_ratio};
    rrea::RreaAmrexAdvance advance({binding}, 1);
    rrea::RreaAmrexAdvanceConfig config;
    config.poisson.relative_tolerance = 1.0e-10;
    config.poisson.absolute_tolerance = 1.0e-12;
    config.poisson.verbose = 0;
    config.field_initializer.ez_acceleration_v_per_m = -90000.0;
    config.field_initializer.acceleration_z_max_m = 32.0;
    config.fluid.ion_drift_enable = true;
    config.fluid.electron_drift_enable = false;
    config.fluid.ion_mobility_model = "reduced_stp_density_scaled";
    config.fluid.positive_ion_reduced_mobility_stp_m2_per_vs = 1.4e-4;
    config.fluid.ion_mobility_density_ratio_floor = 0.05;
    config.fluid.attachment_frequency_s = 0.0;
    config.fluid.recombination_coefficient_m3_per_s = 0.0;

    // This is the exact IEEE-754 regime reached by physically irrelevant
    // upwind ion tails in the profiled E90 production run.  sigma underflows
    // before sigma*E is formed, while the algebraically equivalent
    // qe*((mu*E)*n) remains a nonzero subnormal current.  The current identity
    // must retain its strict material-current check without treating this
    // representational difference as physics.
    volatile double carrier_density = 2.0e-302;
    volatile double mobility = 2.8e-4;
    volatile double field_magnitude = 90000.0;
    double const sigma_product =
        (rrea::qe * static_cast<double>(mobility))
        * static_cast<double>(carrier_density);
    double const flux_current =
        rrea::qe
        * ((static_cast<double>(mobility)
            * static_cast<double>(field_magnitude))
           * static_cast<double>(carrier_density));
    require(
        sigma_product == 0.0 && flux_current != 0.0
            && std::isfinite(flux_current),
        "subnormal face-current fixture does not exercise asymmetric underflow");

    auto& positive = advance.Fluid(0).PositiveIonDensity();
    auto const target = domain.geom.Domain().smallEnd() + amrex::IntVect(2);
    for (amrex::MFIter mfi(positive, false); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const values = positive.array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            if (i == target[0]
#if (AMREX_SPACEDIM >= 2)
                && j == target[1]
#endif
#if (AMREX_SPACEDIM >= 3)
                && k == target[2]
#endif
            ) {
                values(i, j, k) = static_cast<double>(carrier_density);
            }
        });
    }

    advance.InitializeBackgroundState(
        config.field_initializer,
        rrea::BackgroundFieldInitializationMode::InitializeAnalyticField);
    advance.AdvanceOneStep(2.5e-9, config);

    auto const& diag = advance.LastDiagnostics();
    double const identity_tolerance = 1024.0
        * std::numeric_limits<amrex::Real>::epsilon();
    require(
        diag.has_implicit_solve
            && diag.carrier_picard_iterations >= 2
            && diag.carrier_picard_donor_changes == 0
            && std::isfinite(diag.max_normalized_face_current_residual)
            && diag.max_normalized_face_current_residual <= identity_tolerance
            && std::isfinite(
                diag.max_normalized_charge_continuity_residual)
            && diag.max_normalized_charge_continuity_residual
                <= identity_tolerance
            && std::isfinite(diag.max_weighted_post_drift_gauss_residual),
        "subnormal carrier tail failed a material current or charge identity");
}

void run_quasineutral_source_continuity_smoke()
{
    auto domain = make_domain();
    amrex::MultiFab phi(domain.ba, domain.dm, 1, 1);
    amrex::MultiFab rho(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab er(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab ez(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab density_ratio(domain.ba, domain.dm, 1, 1);
    phi.setVal(0.0);
    rho.setVal(2.5e-12);
    er.setVal(0.0);
    ez.setVal(0.0);

    auto const domain_lo = domain.geom.Domain().smallEnd();
    for (amrex::MFIter mfi(density_ratio, false); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const density = density_ratio.array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            amrex::ignore_unused(i, k);
            density(i, j, k) =
                0.2 + 0.01 * static_cast<double>(j - domain_lo[1]);
        });
    }
    density_ratio.FillBoundary(domain.geom.periodicity());

    rrea::RreaAmrexLevelBinding binding{
        domain.geom,
        domain.ba,
        domain.dm,
        &phi,
        &rho,
        nullptr,
        &er,
        &ez,
        &density_ratio};
    rrea::RreaAmrexAdvance advance({binding}, 1);
    rrea::RreaAmrexAdvanceConfig config;
    config.poisson.relative_tolerance = 1.0e-10;
    config.poisson.absolute_tolerance = 1.0e-12;
    config.poisson.verbose = 0;
    config.fluid.electron_drift_enable = true;
    config.fluid.ion_drift_enable = false;
    config.fluid.electron_mobility_model = "reduced_stp_density_scaled";
    config.fluid.electron_reduced_mobility_stp_m2_per_vs = 0.05;
    config.fluid.attachment_model = "density_scaled";
    config.fluid.attachment_nu2_stp_s = 0.0;
    config.fluid.attachment_nu3_stp_s = 1.0e8;

    auto& fluid = advance.Fluid(0);
    for (amrex::MFIter mfi(fluid.LowElectronDensity(), false);
         mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const electrons = fluid.LowElectronDensity().array(mfi);
        auto const positive = fluid.PositiveIonDensity().array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            amrex::ignore_unused(k);
            double const carrier_density = 1.0e20 * (
                1.0 + 0.01 * static_cast<double>(i - domain_lo[0])
                + 0.005 * static_cast<double>(j - domain_lo[1]));
            electrons(i, j, k) = carrier_density;
            positive(i, j, k) = carrier_density;
        });
    }

    advance.InitializeBackgroundState(
        config.field_initializer,
        rrea::BackgroundFieldInitializationMode::InitializeAnalyticField);
    for (int step = 0; step < 3; ++step) {
        for (amrex::MFIter mfi(fluid.LowElectronSourceRate(), false);
             mfi.isValid(); ++mfi) {
            auto const bx = mfi.validbox();
            auto const electron_source = fluid.LowElectronSourceRate().array(mfi);
            auto const positive_source = fluid.PositiveIonSourceRate().array(mfi);
            amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
                amrex::ignore_unused(k);
                double const source = 1.0e17 * (
                    1.0 + 0.02 * static_cast<double>(i - domain_lo[0])
                    + 0.01 * static_cast<double>(j - domain_lo[1]));
                electron_source(i, j, k) = source;
                positive_source(i, j, k) = source;
            });
        }
        advance.AdvanceOneStep(2.5e-9, config);
    }
    auto const& diag = advance.LastDiagnostics();
    double const identity_tolerance = 1024.0
        * std::numeric_limits<amrex::Real>::epsilon();
    require(
        diag.max_normalized_charge_continuity_residual <= identity_tolerance,
        "quasi-neutral source/drift state failed material-charge continuity");
    require(
        first_value(ez) != 0.0
            && first_value(fluid.PositiveIonDensity()) > 0.0
            && first_value(fluid.LowElectronDensity()) > 0.0
            && std::abs(first_value(fluid.FluidChargeDensity())) > 0.0,
        "quasi-neutral continuity case did not exercise field and carriers");
    amrex::Print()
        << "RreaAmrexAdvanceSmoke: quasi-neutral continuity normalized = "
        << diag.max_normalized_charge_continuity_residual
        << ", absolute = "
        << diag.charge_continuity_absolute_residual_at_max
        << " C/m^3, scale = "
        << diag.charge_continuity_scale_at_max << " C/m^3\n";
}

// ---- en_table closure integration ------------------------------------------
//
// The quasi-neutral source/drift fixture rerun under the table models.  A
// FLAT table (constant K0/nu3 across its nodes) is algebraically the
// constant reduced/density_scaled pair, so the two runs must agree to
// round-off -- the table plumbing itself must not perturb the fixed
// production physics.  A VARYING table must change the answer, converge its
// Picard fixed point with per-iteration reevaluation, and record the
// realized band; a short table must abort above range; a high table must
// hold below range and say so.

struct TableRunResult {
    std::unique_ptr<amrex::MultiFab> ne;
    std::unique_ptr<amrex::MultiFab> np;
    std::unique_ptr<amrex::MultiFab> nn;
    std::unique_ptr<amrex::MultiFab> rho_fluid;
    std::unique_ptr<amrex::MultiFab> ez;
    rrea::RreaAmrexAdvanceDiagnostics diag;
};

TableRunResult run_quasineutral_fixture(
    rrea::LowEnergyElectronClosure const* closure,
    int steps)
{
    auto domain = make_domain();
    amrex::MultiFab phi(domain.ba, domain.dm, 1, 1);
    amrex::MultiFab rho(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab er(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab ez(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab density_ratio(domain.ba, domain.dm, 1, 1);
    phi.setVal(0.0);
    rho.setVal(2.5e-12);
    er.setVal(0.0);
    ez.setVal(0.0);
    density_ratio.setVal(0.25);

    rrea::RreaAmrexLevelBinding binding{
        domain.geom,
        domain.ba,
        domain.dm,
        &phi,
        &rho,
        nullptr,
        &er,
        &ez,
        &density_ratio};
    rrea::RreaAmrexAdvance advance({binding}, 1);
    rrea::RreaAmrexAdvanceConfig config;
    config.poisson.relative_tolerance = 1.0e-10;
    config.poisson.absolute_tolerance = 1.0e-12;
    config.poisson.verbose = 0;
    // Uniform -90 kV/m over the whole 32 m height at chi = 0.25 puts the
    // whole fixture at E/N = 13.4 Td.
    config.field_initializer.ez_acceleration_v_per_m = -90000.0;
    config.field_initializer.acceleration_z_max_m = 32.0;
    config.fluid.electron_drift_enable = true;
    config.fluid.ion_drift_enable = false;
    if (closure != nullptr) {
        config.fluid.electron_mobility_model = "en_table_flux_v1";
        config.fluid.attachment_model = "en_table_attachment_v1";
        config.electron_closure = closure;
    } else {
        config.fluid.electron_mobility_model = "reduced_stp_density_scaled";
        config.fluid.electron_reduced_mobility_stp_m2_per_vs = 0.05;
        config.fluid.attachment_model = "density_scaled";
        config.fluid.attachment_nu2_stp_s = 0.0;
        config.fluid.attachment_nu3_stp_s = 1.0e8;
    }

    auto& fluid = advance.Fluid(0);
    auto const domain_lo = domain.geom.Domain().smallEnd();
    for (amrex::MFIter mfi(fluid.LowElectronDensity(), false);
         mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const electrons = fluid.LowElectronDensity().array(mfi);
        auto const positive = fluid.PositiveIonDensity().array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            amrex::ignore_unused(k);
            // Weakly coupled on purpose (dt*sigma << eps0): at 1e20 the
            // implicit screening response of this closed box swept the trial
            // fields across 0.9-525 Td and the range gate (correctly)
            // aborted.  The table-vs-constant comparison needs the fixture to
            // LIVE at its 13.4 Td operating point, not to re-run the quench.
            double const carrier_density = 1.0e14 * (
                1.0 + 0.01 * static_cast<double>(i - domain_lo[0])
                + 0.005 * static_cast<double>(j - domain_lo[1]));
            electrons(i, j, k) = carrier_density;
            positive(i, j, k) = carrier_density;
        });
    }

    advance.InitializeBackgroundState(
        config.field_initializer,
        rrea::BackgroundFieldInitializationMode::InitializeAnalyticField);
    advance.SolveInitialElectrostaticState(config);
    for (int step = 0; step < steps; ++step) {
        for (amrex::MFIter mfi(fluid.LowElectronSourceRate(), false);
             mfi.isValid(); ++mfi) {
            auto const bx = mfi.validbox();
            auto const electron_source = fluid.LowElectronSourceRate().array(mfi);
            auto const positive_source = fluid.PositiveIonSourceRate().array(mfi);
            amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
                amrex::ignore_unused(k);
                double const source = 1.0e11 * (
                    1.0 + 0.02 * static_cast<double>(i - domain_lo[0])
                    + 0.01 * static_cast<double>(j - domain_lo[1]));
                electron_source(i, j, k) = source;
                positive_source(i, j, k) = source;
            });
        }
        advance.AdvanceOneStep(2.5e-9, config);
    }

    TableRunResult result;
    auto copy_out = [&domain](amrex::MultiFab const& source) {
        auto copy = std::make_unique<amrex::MultiFab>(
            domain.ba, domain.dm, 1, 0);
        amrex::MultiFab::Copy(*copy, source, 0, 0, 1, 0);
        return copy;
    };
    result.ne = copy_out(fluid.LowElectronDensity());
    result.np = copy_out(fluid.PositiveIonDensity());
    result.nn = copy_out(fluid.NegativeIonDensity());
    result.rho_fluid = copy_out(fluid.FluidChargeDensity());
    result.ez = copy_out(ez);
    result.diag = advance.LastDiagnostics();
    return result;
}

// Max |a-b| normalized by the GLOBAL max magnitude: per-cell relative
// differences are meaningless at the zero crossings of signed fields like
// rho_fluid, while any real plumbing difference moves values at the field's
// own scale.
double max_relative_difference(
    amrex::MultiFab const& a,
    amrex::MultiFab const& b)
{
    double worst_absolute = 0.0;
    double scale = 0.0;
    for (amrex::MFIter mfi(a, false); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const a_arr = a.const_array(mfi);
        auto const b_arr = b.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            scale = std::max(
                {scale,
                 std::abs(static_cast<double>(a_arr(i, j, k))),
                 std::abs(static_cast<double>(b_arr(i, j, k)))});
            worst_absolute = std::max(
                worst_absolute,
                std::abs(static_cast<double>(a_arr(i, j, k))
                         - static_cast<double>(b_arr(i, j, k))));
        });
    }
    double maxima[2] = {worst_absolute, scale};
    amrex::ParallelDescriptor::ReduceRealMax(maxima, 2);
    return maxima[0] / std::max(maxima[1], 1.0e-300);
}

void run_table_closure_smoke()
{
    namespace fs = std::filesystem;
    fs::path const dir =
        fs::temp_directory_path() / "rrea_advance_closure_smoke";
    fs::remove_all(dir);
    auto load_bundle = [&dir](std::vector<rrea_closure_smoke::Row> const& rows,
                              double range_lo,
                              double range_hi) {
        auto const bundle = rrea_closure_smoke::write_bundle(
            dir,
            rrea_closure_smoke::csv_text(rows),
            range_lo,
            range_hi);
        return rrea::LowEnergyElectronClosure::Load(
            bundle.first, bundle.second);
    };

    // (1) Flat table == constant pair, to round-off.
    auto const flat = load_bundle(
        {rrea_closure_smoke::row_for_targets(3.0, 0.05, 1.0e8),
         rrea_closure_smoke::row_for_targets(30.0, 0.05, 1.0e8)},
        3.0,
        30.0);
    auto const constant_run = run_quasineutral_fixture(nullptr, 3);
    auto const flat_run = run_quasineutral_fixture(&flat, 3);
    require(!constant_run.diag.closure_evaluated
                && flat_run.diag.closure_evaluated,
            "closure-evaluated flag does not track the selected model");
    require(max_relative_difference(*constant_run.ne, *flat_run.ne) < 1.0e-9
                && max_relative_difference(*constant_run.np, *flat_run.np)
                    < 1.0e-9
                && max_relative_difference(*constant_run.nn, *flat_run.nn)
                    < 1.0e-9
                && max_relative_difference(
                       *constant_run.rho_fluid, *flat_run.rho_fluid)
                    < 1.0e-9
                && max_relative_difference(*constant_run.ez, *flat_run.ez)
                    < 1.0e-9,
            "a FLAT en_table run must reproduce the constant-model run");
    require(flat_run.diag.closure_min_en_td > 3.0
                && flat_run.diag.closure_max_en_td < 30.0
                && flat_run.diag.closure_held_below_cells == 0,
            "flat-table run realized an unexpected E/N band");

    // (2) A varying table changes the physics and still converges its
    // per-iteration reevaluated fixed point.
    auto const varying = load_bundle(
        {rrea_closure_smoke::row_for_targets(3.0, 0.15, 4.0e7),
         rrea_closure_smoke::row_for_targets(30.0, 0.05, 1.2e7)},
        3.0,
        30.0);
    auto const varying_run = run_quasineutral_fixture(&varying, 3);
    require(varying_run.diag.closure_evaluated
                && varying_run.diag.carrier_picard_donor_changes == 0
                && varying_run.diag.carrier_picard_normalized_current_change
                    <= 1.0e-10,
            "varying-table Picard iteration did not confirm its fixed point");
    require(max_relative_difference(*constant_run.ne, *varying_run.ne)
                > 1.0e-4,
            "a varying en_table did not change the dynamics at all");
    double const identity_tolerance = 1024.0
        * std::numeric_limits<amrex::Real>::epsilon();
    require(varying_run.diag.max_normalized_face_current_residual
                <= identity_tolerance
            && varying_run.diag.max_normalized_charge_continuity_residual
                <= identity_tolerance,
            "table-mobility run violated the face-current/continuity identity");

    // (3) Above the certified range the step aborts before committing.
    auto const short_table = load_bundle(
        {rrea_closure_smoke::row_for_targets(3.0, 0.15, 4.0e7),
         rrea_closure_smoke::row_for_targets(10.0, 0.08, 1.5e7)},
        3.0,
        10.0);
    require_throws(
        [&]() { (void)run_quasineutral_fixture(&short_table, 1); },
        "a realized E/N above the certified range did not abort");

    // (4) Below range the declared hold policy runs and is counted.
    auto const high_table = load_bundle(
        {rrea_closure_smoke::row_for_targets(20.0, 0.06, 1.3e7),
         rrea_closure_smoke::row_for_targets(30.0, 0.05, 1.2e7)},
        20.0,
        30.0);
    auto const held_run = run_quasineutral_fixture(&high_table, 1);
    require(held_run.diag.closure_held_below_cells == 16 * 32
                && held_run.diag.closure_min_en_td < 20.0,
            "hold-below policy did not count the whole below-range fixture");

    // (5) A table model without its closure binding fails closed.
    require_throws(
        [&]() {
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
            config.fluid.electron_mobility_model = "en_table_flux_v1";
            advance.InitializeBackgroundState(
                config.field_initializer,
                rrea::BackgroundFieldInitializationMode::PreserveBoundField);
            advance.AdvanceOneStep(1.0e-9, config);
        },
        "en_table model without a closure binding did not fail closed");

    fs::remove_all(dir);
}

#if (AMREX_SPACEDIM >= 2)
// Radial-taper background: a plasma-free static solve must reproduce the
// tapered phi_bg(r,z) through the SAME discrete operator and wall stencils
// (the L(phi_bg) == rho_ext invariant, extended to an r-dependent
// background), and the derived field must be the profile in the core,
// near-zero on the wall column, fringe-only (Er) in the taper annulus.
void run_taper_smoke()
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
        domain.geom,
        domain.ba,
        domain.dm,
        &phi,
        &rho,
        nullptr,
        &er,
        &ez,
        nullptr};
    rrea::RreaAmrexAdvance advance({binding}, 1);
    rrea::RreaAmrexAdvanceConfig config;
    config.poisson.relative_tolerance = 1.0e-10;
    config.poisson.absolute_tolerance = 1.0e-12;
    config.poisson.verbose = 0;
    // Domain is r in [0, 16], z in [0, 32]; uniform Ez with the core ending
    // mid-domain so both the core and the taper annulus have real width.
    double const e0 = std::abs(
        config.field_initializer.ez_acceleration_v_per_m);
    double const taper_start = 8.0;
    config.field_initializer.taper_r_start_m = taper_start;
    config.field_initializer.taper_r_end_m = 16.0;

    {
        auto bad = config.field_initializer;
        bad.taper_r_end_m = 4.0;
        require_throws(
            [&]() {
                advance.InitializeBackgroundState(
                    bad,
                    rrea::BackgroundFieldInitializationMode::
                        InitializeAnalyticField);
            },
            "inverted taper range was accepted");
    }

    advance.InitializeBackgroundState(
        config.field_initializer,
        rrea::BackgroundFieldInitializationMode::InitializeAnalyticField);
    advance.SolveInitialElectrostaticState(config);

    amrex::MultiFab phi_bg(domain.ba, domain.dm, 1, 1);
    rrea::RreaFieldInitializer::InitializePhi(
        phi_bg, domain.geom, config.field_initializer);

    auto const dx = domain.geom.CellSizeArray();
    auto const plo = domain.geom.ProbLoArray();
    int const ihi = domain.geom.Domain().bigEnd(0);
    double max_er_annulus = 0.0;
    double max_abs_phi_bg = 0.0;
    double max_psi_residual = 0.0;
    for (amrex::MFIter mfi(ez, false); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const ez_arr = ez.const_array(mfi);
        auto const er_arr = er.const_array(mfi);
        auto const phi_arr = phi.const_array(mfi);
        auto const bg_arr = phi_bg.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) {
            max_abs_phi_bg = std::max(
                max_abs_phi_bg, std::abs(static_cast<double>(bg_arr(i, j, k))));
            max_psi_residual = std::max(
                max_psi_residual,
                std::abs(
                    static_cast<double>(phi_arr(i, j, k))
                    - static_cast<double>(bg_arr(i, j, k))));
            double const r = plo[0] + (static_cast<double>(i) + 0.5) * dx[0];
            if (r + 0.5 * dx[0] < taper_start) {
                require(std::abs(ez_arr(i, j, k) + e0) <= 1.0e-8 * e0,
                        "core Ez deviates from the requested field");
                require(std::abs(er_arr(i, j, k)) <= 1.0e-8 * e0,
                        "core Er is nonzero inside the untapered radius");
            } else {
                max_er_annulus = std::max(
                    max_er_annulus,
                    std::abs(static_cast<double>(er_arr(i, j, k))));
            }
            if (i == ihi) {
                require(std::abs(ez_arr(i, j, k)) <= 0.02 * e0,
                        "wall-column Ez did not fade out");
            }
        });
    }
    amrex::ParallelDescriptor::ReduceRealMax(max_er_annulus);
    amrex::ParallelDescriptor::ReduceRealMax(max_abs_phi_bg);
    amrex::ParallelDescriptor::ReduceRealMax(max_psi_residual);
    require(max_abs_phi_bg > 0.0
                && max_psi_residual <= 1.0e-6 * max_abs_phi_bg,
            "plasma-free solve does not reproduce the tapered background");
    require(max_er_annulus > 0.1 * e0,
            "taper annulus carries no fringe Er (taper not applied?)");
}
#endif

}  // namespace

int main(int argc, char** argv)
{
    amrex::Initialize(argc, argv);
    int result = 0;
    try {
        run_shifted_field_initializer_smoke();
        run_smoke();
        run_picard_donor_flip_smoke();
        run_subnormal_face_current_smoke();
        run_quasineutral_source_continuity_smoke();
        run_table_closure_smoke();
#if (AMREX_SPACEDIM >= 2)
        run_taper_smoke();
#endif
        amrex::Print() << "rrea_amrex_advance_smoke passed\n";
    } catch (std::exception const& exc) {
        result = 1;
        amrex::AllPrint() << "rrea_amrex_advance_smoke failed: "
                          << exc.what() << "\n";
    }
    amrex::Finalize();
    return result;
}
