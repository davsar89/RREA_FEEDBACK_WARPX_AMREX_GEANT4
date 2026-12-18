#include "rrea/RreaSmokeDomain.H"
#include "rrea/RreaGpuSmoke.H"
#include "rrea/RreaAmrexAdvance.H"
#include "rrea/RreaSmokeRequire.H"
#include "rrea/RreaConstants.H"

#include <AMReX.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

using rrea::smoke::TestDomain;

TestDomain make_domain()
{
    return rrea::smoke::MakeRzDomain(16, 32, 16.0, 32.0);
}

using rrea::smoke::require;
using rrea::smoke::require_throws;

void run_maxwell_material_continuity_smoke()
{
    auto domain = make_domain();
    amrex::MultiFab rho(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab er(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab ez(domain.ba, domain.dm, 1, 0);
    rho.setVal(0.0);
    rrea::RreaAmrexLevelBinding binding{
        domain.geom, domain.ba, domain.dm, &rho, &er, &ez, nullptr};
    rrea::RreaAmrexAdvance advance(binding, 1);
    rrea::RreaAmrexAdvanceConfig config;
    config.maximum_represented_charge_e = 1.0;
    config.fluid.electron_drift_enable = true;
    config.fluid.ion_drift_enable = true;
    config.fluid.attachment_frequency_s = 0.0;
    config.fluid.ion_ion_recombination_coefficient_m3_per_s = 0.0;
    advance.InitializeBackgroundState(config.field_initializer);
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

    // Exercise two distinct subnormal magnitudes, not only a one-ULP creation
    // from zero.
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
    double const sigma = full_step_relaxation * rrea::eps0
        / stable_dt_s;
    double const ne = sigma / (rrea::qe * config.fluid.electron_mobility_m2_per_vs);
    rho.setVal(0.0);
    advance.Fluid().SetVal(0.0);
    advance.Fluid().LowElectronDensity().setVal(ne);
    advance.Fluid().FluidChargeDensity().setVal(-rrea::qe * ne);
    advance.PrimeMaxwellContinuityReference();
    advance.BindKineticCurrent(&jr, &jz, pad, rrea::qe);
    advance.AdvanceOneStep(stable_dt_s, config);
    require(
        std::abs(
            advance.LastDiagnostics().maxwell_max_dt_sigma_face_over_eps0
            - 0.25 * full_step_relaxation) < 1.0e-12,
        "fluid/Maxwell coupling chose the wrong conductive substep size");

    // Initially empty fluid: a neutral source reaches either dt*sigma/eps0
    // or dt*alpha*(ne+np) = 0.4. Two substeps fail the 0.1 realized guard.
    for (bool reaction_limited : {false, true}) {
        advance.Fluid().SetVal(0.0);
        double const source_ne = reaction_limited ? 1.0e12 : 1.6 * ne;
        config.fluid.ion_drift_enable = false;
        config.fluid.electron_ion_recombination_coefficient_m3_per_s =
            reaction_limited ? 0.2 / (source_ne * stable_dt_s) : 0.0;
        advance.Fluid().LowElectronSourceRate().setVal(source_ne / stable_dt_s);
        advance.Fluid().PositiveIonSourceRate().setVal(source_ne / stable_dt_s);
        advance.PrimeMaxwellContinuityReference();
        advance.BindKineticCurrent(&jr, &jz, pad, rrea::qe);
        advance.AdvanceOneStep(stable_dt_s, config);
        auto const& diag = advance.LastDiagnostics();
        require(diag.material_substeps > 2
                    && diag.maxwell_max_dt_sigma_face_over_eps0 <= config.material_conduction_guard
                    && diag.fluid_max_reaction_number <= config.material_reaction_guard
                    && diag.maxwell_charge_continuity_max_relative <= rrea::kMaterialContinuityRelativeTolerance,
                "source burst was not resolved with conserved charge");
        double const final_ne = advance.Fluid().LowElectronDensity().min(0, 0, false);
        require(final_ne > 0.0 && final_ne <= source_ne * (1.0 + 1.0e-14),
                "stiffness probe changed the physical source integral");
        if (!reaction_limited) {
            require(std::abs(final_ne / source_ne - 1.0) < 1.0e-14,
                    "source projection was committed or lost from the physical update");
        }
    }
    config.fluid.ion_drift_enable = true;
    config.fluid.electron_ion_recombination_coefficient_m3_per_s = 0.0;

    // A 0.25 outer-step reaction number selects four material steps at the
    // default 0.08 target; symmetric half reactions preserve exact constant
    // attachment in the zero-field/no-transport limit.
    advance.Fluid().SetVal(0.0);
    advance.Fluid().LowElectronDensity().setVal(1.0);
    advance.Fluid().FluidChargeDensity().setVal(-rrea::qe);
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
        std::abs(advance.Fluid().LowElectronDensity().min(0, 0, false)
                 - std::exp(-0.25)) < 1.0e-14,
        "symmetric material substeps changed exact constant attachment");
    config.fluid.attachment_frequency_s = 0.0;

    advance.Fluid().SetVal(0.0);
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

// A tapered curl-free ambient (phi = phi_ref + f(r)(phi_z - phi_ref), taper
// 0-12 m, E0 = -400 kV/m over the whole 32 m domain): Ez = f(r) E0 varies in
// r, and Er = -f'(r)(phi_z - phi_ref) varies in r and z and is non-zero in the
// first cell, so neither the gather nor the continuity check compares zeros.
//
// The particle gather must reproduce the committed cell field exactly: the
// same bilinear of the cell-centred averages, with Er continued oddly to zero
// on the axis.  Then a conducting fluid in that field must move charge, and
// the time-averaged substep current must account for every bit of it.
void run_tapered_field_smoke()
{
    auto domain = make_domain();
    amrex::MultiFab rho(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab er(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab ez(domain.ba, domain.dm, 1, 0);
    rho.setVal(0.0);
    rrea::RreaAmrexLevelBinding binding{
        domain.geom, domain.ba, domain.dm, &rho, &er, &ez, nullptr};
    rrea::RreaAmrexAdvance advance(binding, 1);
    rrea::RreaAmrexAdvanceConfig config;
    config.field_initializer.ez_acceleration_v_per_m = -4.0e5;
    config.field_initializer.acceleration_z_max_m = 64.0;
    config.field_initializer.taper_r_start_m = 0.0;
    config.field_initializer.taper_r_end_m = 12.0;
    advance.InitializeBackgroundState(config.field_initializer);
    auto const dx = domain.geom.CellSizeArray();
    auto const cell = [&](amrex::MultiFab const& field, int i, int j) {
        double value = 0.0;
        for (amrex::MFIter mfi(field); mfi.isValid(); ++mfi) {
            if (mfi.validbox().contains(amrex::IntVect(AMREX_D_DECL(i, j, 0)))) {
                value = field[mfi](amrex::IntVect(AMREX_D_DECL(i, j, 0)), 0);
            }
        }
        amrex::ParallelDescriptor::ReduceRealSum(value);
        return value;
    };
    // Binary-exact offsets, so the gathered value must reproduce the cell
    // bilinear to the last bit rather than to an interpolation tolerance.
    int constexpr i = 4;
    int constexpr j = 7;
    for (double const frac : {0.25, 0.5, 0.75}) {
        double gathered[3] = {0.0, 0.0, 0.0};
        advance.KineticFieldView().Gather(
            (i + 0.5 + frac) * dx[0], (j + 0.5 + frac) * dx[1],
            gathered[0], gathered[1], gathered[2]);
        char const* const names[2] = {
            "gathered Er does not match the committed cell field",
            "gathered Ez does not match the committed cell field"};
        amrex::MultiFab const* const fields[2] = {&er, &ez};
        for (int component = 0; component < 2; ++component) {
            auto const& f = *fields[component];
            double const f00 = cell(f, i, j);
            double const f01 = cell(f, i, j + 1);
            double const f10 = cell(f, i + 1, j);
            double const f11 = cell(f, i + 1, j + 1);
            require(f00 != 0.0 && f01 != 0.0 && f10 != 0.0 && f11 != 0.0
                        && (f00 != f01 || f00 != f10 || f00 != f11),
                    "gather fixture corners are zero or uniform");
            double const expect =
                (1.0 - frac) * ((1.0 - frac) * f00 + frac * f01)
                + frac * ((1.0 - frac) * f10 + frac * f11);
            require(std::abs(gathered[component] - expect)
                        <= 1.0e-15 * std::max(std::abs(expect), 1.0),
                    names[component]);
        }
    }
    // Inside the first half cell Er is the odd continuation of the first cell
    // centre, so it must vanish exactly on the axis.
    double axis[3] = {1.0, 0.0, 0.0};
    advance.KineticFieldView().Gather(0.0, 8.5 * dx[1], axis[0], axis[1], axis[2]);
    require(axis[0] == 0.0, "gathered Er is not odd-continued to zero on the axis");
    advance.KineticFieldView().Gather(
        0.25 * dx[0], 8.5 * dx[1], axis[0], axis[1], axis[2]);
    double const first_cell_er = cell(er, 0, 8);
    require(first_cell_er != 0.0
                && std::abs(axis[0] - 0.5 * first_cell_er)
                       <= 1.0e-15 * std::abs(first_cell_er),
            "the odd radial axis scale is not applied inside r=dr/2");

    // dt*sigma/eps0 = 0.25 over the step: several conductive substeps.
    double constexpr dt_s = 1.0e-9;
    config.maximum_represented_charge_e = 1.0;
    config.fluid.attachment_frequency_s = 0.0;
    double const ne = 0.25 * rrea::eps0
        / (dt_s * rrea::qe * config.fluid.electron_mobility_m2_per_vs);
    advance.Fluid().LowElectronDensity().setVal(ne);
    advance.Fluid().FluidChargeDensity().setVal(-rrea::qe * ne);
    advance.PrimeMaxwellContinuityReference();
    int constexpr pad = 2;
    int const nr = domain.geom.Domain().length(0);
    int const nz = domain.geom.Domain().length(1);
    std::vector<double> jr(
        static_cast<std::size_t>(nr + pad + 1) * (nz + 2 * pad), 0.0);
    std::vector<double> jz(
        static_cast<std::size_t>(nr + pad) * (nz + 2 * pad + 1), 0.0);
    advance.BindKineticCurrent(&jr, &jz, pad, rrea::qe);
    advance.AdvanceOneStep(dt_s, config);
    amrex::MultiFab change(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab::Copy(change, advance.Fluid().FluidChargeDensity(), 0, 0, 1, 0);
    change.plus(rrea::qe * ne, 0, 1, 0);
    // Without its current this change would be the residual against a gross
    // scale of about 2 qe ne; it must be far beyond the relative tolerance.
    require(change.norminf() > 1.0e3 * rrea::kMaterialContinuityRelativeTolerance
                                   * 2.0 * rrea::qe * ne,
            "tapered-field conduction did not move fluid charge");
    require(
        advance.LastDiagnostics().maxwell_charge_continuity_max_relative
            <= rrea::kMaterialContinuityRelativeTolerance,
        "time-averaged substep current failed full-step continuity");
    // Electrons are the only carrier here, so they carry the whole fluid moment,
    // negative: they drift up against the downward field.
    auto const fluid_moment = advance.FluidCurrentMomentProfile(8);
    auto const electron_moment = advance.FluidCurrentMomentProfile(8, true);
    require(electron_moment == fluid_moment
                && *std::min_element(fluid_moment.begin(), fluid_moment.end()) < 0.0,
            "the electron share of an electron-only fluid current is not all of it");
}

// Gaussian charge pockets (RreaChargePockets.H): the closed forms at their
// limits, then the engine's Yee faces against the exact field and Gauss's law
// (a cylinder enclosing q (1 - e^(-a^2/2s^2)) erf(h/sqrt2 s)), both converging
// at second order.
void run_charge_pocket_smoke()
{
    double constexpr q = 1.0e-3;
    double constexpr sigma = 8.0;
    double constexpr zc = 32.0;
    rrea::ChargePocket const pocket{q, zc, sigma};
    double const kq = q / (4.0 * rrea::pi * rrea::eps0);
    auto const at = [&](double r, double z) {
        return rrea::GaussianPocketField(r, z, &pocket, 1);
    };
    rrea::smoke::require_close_rel(at(0.0, zc).phi_v / (kq * std::sqrt(2.0 / rrea::pi) / sigma),
                                   1.0, 1.0e-15, "pocket-centre potential");
    require(at(0.0, zc).ez_v_per_m == 0.0, "the field at a pocket centre is not zero");
    double const far_r = std::hypot(30.0, 70.0);
    rrea::smoke::require_close_rel(at(30.0, zc + 70.0).phi_v * far_r / kq, 1.0, 1.0e-13,
                                   "far potential is not the point charge's");
    // E = -grad phi on both sides of the series switch (x = 1e-2) and in the bulk;
    // below it the series must also match the closed form.
    for (double const x : {0.99e-2, 1.01e-2, 0.7, 2.0}) {
        double const radius = x * std::sqrt(2.0) * sigma;
        double const r = 0.6 * radius;
        double const z = zc + 0.8 * radius;
        double const h = 1.0e-4 * sigma;
        auto const exact = at(r, z);
        double const er = -(at(r + h, z).phi_v - at(r - h, z).phi_v) / (2.0 * h);
        double const ez = -(at(r, z + h).phi_v - at(r, z - h).phi_v) / (2.0 * h);
        double const magnitude = std::hypot(exact.er_v_per_m, exact.ez_v_per_m);
        require(std::hypot(er - exact.er_v_per_m, ez - exact.ez_v_per_m) <= 1.0e-6 * magnitude,
                "pocket field is not -grad phi");
        double const closed = kq * (std::erf(x) - 2.0 / std::sqrt(rrea::pi) * x * std::exp(-x * x))
            / (radius * radius);
        require(std::abs(magnitude / closed - 1.0) <= 1.0e-9
                    && std::abs(exact.phi_v * radius / (kq * std::erf(x)) - 1.0) <= 1.0e-12,
                "pocket series and closed form disagree");
    }
    require(rrea::ChargePocketsFromTriples({1.0, 12000.0, 800.0}, 6000.0)[0].z_m == 6000.0,
            "pocket altitude is not moved into the domain frame");
    for (std::vector<double> const& bad : std::vector<std::vector<double>>{
             {}, {1.0, 2.0}, {1.0, 2.0, 0.0}, {std::nan(""), 2.0, 3.0}}) {
        require_throws([&]() { (void)rrea::ChargePocketsFromTriples(bad, 0.0); },
                       "a malformed charge-pocket list was accepted");
    }

    double field_error[2];
    double gauss_error[2];
    for (int level = 0; level < 2; ++level) {
        int const n = 1 << level;   // cells per metre
        double const d = 1.0 / n;
        auto domain = rrea::smoke::MakeRzDomain(32 * n, 64 * n, 32.0, 64.0, 16);
        amrex::MultiFab rho(domain.ba, domain.dm, 1, 0);
        amrex::MultiFab er(domain.ba, domain.dm, 1, 0);
        amrex::MultiFab ez(domain.ba, domain.dm, 1, 0);
        rrea::RreaAmrexLevelBinding binding{
            domain.geom, domain.ba, domain.dm, &rho, &er, &ez, nullptr};
        rrea::RreaAmrexAdvance advance(binding, 1);
        rrea::FieldInitializerConfig config;
        config.charge_pockets = {pocket};
        advance.InitializeBackgroundState(config);   // includes the curl check
        auto const& a = advance.Ambient();
        // Interior faces at their centres; a wall face's half-cell difference is
        // centred a quarter cell inside the wall.
        auto const inset = [](int index, int last) {
            return index == 0 ? 0.25 : index == last ? last - 0.25 : double(index);
        };
        double worst = 0.0;
        double scale = 0.0;
        for (int j = 0; j < a.nz; ++j) {
            for (int i = 1; i <= a.nr; ++i) {
                double const exact = at(inset(i, a.nr) * d, (j + 0.5) * d).er_v_per_m;
                worst = std::max(worst, std::abs(a.Er(i, j) - exact));
                scale = std::max(scale, std::abs(exact));
            }
        }
        for (int j = 0; j <= a.nz; ++j) {
            for (int i = 0; i < a.nr; ++i) {
                double const exact = at((i + 0.5) * d, inset(j, a.nz) * d).ez_v_per_m;
                worst = std::max(worst, std::abs(a.Ez(i, j) - exact));
            }
        }
        field_error[level] = worst / scale;
        int const ia = 24 * n;
        int const j0 = 8 * n;
        int const j1 = 56 * n;
        double flux = 0.0;
        for (int j = j0; j < j1; ++j) { flux += a.Er(ia, j) * 2.0 * rrea::pi * 24.0 * d; }
        for (int i = 0; i < ia; ++i) {
            flux += (a.Ez(i, j1) - a.Ez(i, j0)) * rrea::pi * d * d * (2 * i + 1);
        }
        double const enclosed = q * (1.0 - std::exp(-24.0 * 24.0 / (2.0 * sigma * sigma)))
            * std::erf(24.0 / (std::sqrt(2.0) * sigma));
        gauss_error[level] = std::abs(rrea::eps0 * flux / enclosed - 1.0);
    }
    amrex::Print() << "charge pockets: face error " << field_error[0] << " -> " << field_error[1]
                   << ", Gauss error " << gauss_error[0] << " -> " << gauss_error[1] << "\n";
    require(field_error[0] < 2.0e-3 && field_error[0] > 3.0 * field_error[1],
            "pocket Yee faces do not converge to the exact field at second order");
    require(gauss_error[0] < 2.0e-3 && gauss_error[0] > 3.0 * gauss_error[1],
            "pocket face flux does not converge to the enclosed charge at second order");
}

void run_conditioned_continuity_case(
    double maximum_charge_e,
    double particle_charge_e,
    double fluid_charge_e,
    double residual_charge_e,
    bool should_pass,
    double source_pair_e = 0.0,
    double source_imbalance_e = 0.0)
{
    auto domain = make_domain();
    amrex::MultiFab rho(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab er(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab ez(domain.ba, domain.dm, 1, 0);
    rho.setVal(0.0);
    rrea::RreaAmrexLevelBinding binding{
        domain.geom, domain.ba, domain.dm, &rho, &er, &ez, nullptr};
    rrea::RreaAmrexAdvance advance(binding, 1);
    rrea::RreaAmrexAdvanceConfig config;
    config.maximum_represented_charge_e = maximum_charge_e;
    config.fluid.electron_drift_enable = true;
    config.fluid.ion_drift_enable = true;
    config.fluid.attachment_frequency_s = 0.0;
    config.fluid.ion_ion_recombination_coefficient_m3_per_s = 0.0;
    advance.InitializeBackgroundState(config.field_initializer);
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
        advance.Fluid().FluidChargeDensity(),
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
    set_cell(
        advance.Fluid().LowElectronSourceRate(), target_i, target_j,
        source_pair_e / (volume * dt_s));
    set_cell(
        advance.Fluid().PositiveIonSourceRate(), target_i, target_j,
        (source_pair_e + source_imbalance_e) / (volume * dt_s));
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
        if (source_pair_e == 0.0) {
            // The planted residual, up to the binary64 cancellation of the
            // cell's own charge operands.
            require(
                std::abs(
                    diagnostics.maxwell_charge_continuity_max_abs_e_per_cell
                    - std::abs(residual_charge_e))
                    <= 1.0e-6 * std::abs(residual_charge_e)
                        + 64.0 * std::numeric_limits<double>::epsilon()
                            * (std::abs(particle_charge_e) + std::abs(fluid_charge_e)),
                "conditioned continuity fixture reported the wrong absolute residual");
        } else {
            require(
                diagnostics.maxwell_charge_continuity_max_abs_e_per_cell
                    > rrea::kMaterialContinuityAbsoluteMacroFraction
                        * maximum_charge_e,
                "source-conditioned fixture did not exceed the absolute floor");
            require(
                advance.Fluid().LowElectronSourceRate().max(0, 0, false) == 0.0
                    && advance.Fluid().PositiveIonSourceRate().max(0, 0, false) == 0.0,
                "source rates were not cleared after the continuity gate");
        }
    } else {
        require_throws(
            [&]() { advance.AdvanceOneStep(dt_s, config); },
            "conditioned continuity fixture accepted an unrepresented charge");
    }
}

void run_conditioned_continuity_smoke()
{
    // Express a cancellation-limited case in units of represented macro charge
    // so the fixture is independent of any run's seed count.
    double constexpr maximum_charge_e = 1.0;
    double const allowance =
        rrea::kMaterialContinuityAbsoluteMacroFraction * maximum_charge_e;
    double constexpr particle_e = -0.020957538863424576;
    double constexpr fluid_e = 0.02191829374705534;
    run_conditioned_continuity_case(
        maximum_charge_e, particle_e, fluid_e, 0.99 * allowance, true);
    run_conditioned_continuity_case(
        maximum_charge_e, particle_e, fluid_e, 1.01 * allowance, false);

    // An eps-scale residue from a heavy macro can land in a quiet cell. The
    // absolute floor must scale with that macro, not with the initial seed.
    double constexpr heavy_macro_charge_e = 3.470060620638e12;
    double constexpr seed_macro_charge_e = 364.898070162699887;
    double constexpr quiet_cell_residual_e = 7.77174759244298044e-05;
    double constexpr quiet_cell_particle_e = -2.468e5;
    run_conditioned_continuity_case(
        heavy_macro_charge_e, quiet_cell_particle_e, 0.0, quiet_cell_residual_e, true);
    run_conditioned_continuity_case(
        seed_macro_charge_e, quiet_cell_particle_e, 0.0, quiet_cell_residual_e, false);

    // Large, separately accumulated charge-neutral source channels carry a
    // binary64 cancellation scale even when their net charge is nearly zero.
    run_conditioned_continuity_case(
        seed_macro_charge_e, 0.0, 0.0, 0.0, true, 3.0e11, 1.0e-3);
    run_conditioned_continuity_case(
        seed_macro_charge_e, 0.0, 0.0, 0.0, false, 3.0e11, seed_macro_charge_e);
}

// Storm charging in vacuum: Q0 is the column flux of a uniform field, the
// ambient grows as 1 + I t/Q0 with no scattered field, and a restart that sets
// the scale before building the ambient reproduces the charged field.
void run_storm_charging_smoke()
{
    auto domain = make_domain();
    amrex::MultiFab rho(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab er(domain.ba, domain.dm, 1, 0);
    amrex::MultiFab ez(domain.ba, domain.dm, 1, 0);
    rho.setVal(0.0);
    rrea::RreaAmrexLevelBinding binding{
        domain.geom, domain.ba, domain.dm, &rho, &er, &ez, nullptr};
    rrea::RreaAmrexAdvanceConfig config;
    config.maximum_represented_charge_e = 1.0;
    config.field_initializer.ez_acceleration_v_per_m = -4.0e5;
    config.field_initializer.acceleration_z_max_m = 64.0;
    rrea::RreaAmrexAdvance advance(binding, 1);
    advance.InitializeBackgroundState(config.field_initializer);
    double const q0 = rrea::eps0 * 4.0e5 * rrea::pi * 16.0 * 16.0;
    rrea::smoke::require_close_rel(advance.AmbientChargeC() / q0, 1.0, 1.0e-14,
        "ambient charge is not the column flux of the uniform field");
    double constexpr dt_s = 1.0e-9;
    int constexpr steps = 5;
    config.charging_current_a = 1.0e-3 * q0 / dt_s;   // 0.1% per step
    advance.PrimeMaxwellContinuityReference();
    std::vector<double> jr(static_cast<std::size_t>(16 + 3) * (32 + 4), 0.0);
    std::vector<double> jz(static_cast<std::size_t>(16 + 2) * (32 + 5), 0.0);
    for (int n = 0; n < steps; ++n) {
        advance.BindKineticCurrent(&jr, &jz, 2, rrea::qe);
        advance.AdvanceOneStep(dt_s, config);
    }
    double const expected = -4.0e5 * (1.0 + 1.0e-3 * steps);
    auto const require_field = [&](char const* label) {
        rrea::smoke::require_close_rel(ez.min(0) / expected, 1.0, 1.0e-12, label);
        rrea::smoke::require_close_rel(ez.max(0) / expected, 1.0, 1.0e-12, label);
    };
    require_field("charged ambient is not (1 + I t/Q0) E0");
    require(advance.LastDiagnostics().maxwell_btheta_max_t == 0.0
                && advance.LastDiagnostics().maxwell_energy_balance_residual_j == 0.0,
            "storm charging produced a scattered field");
    rrea::RreaAmrexAdvance restarted(binding, 1);
    restarted.SetAmbientScale(advance.AmbientScale());
    restarted.InitializeBackgroundState(config.field_initializer);
    require_field("restart did not restore the charged ambient");
    require_throws([&]() { restarted.SetAmbientScale(0.0); },
                   "a non-positive storm-charge scale was accepted");
}

}  // namespace

int main(int argc, char** argv)
{
    rrea::smoke::InitializeAmrexSmoke(argc, argv);
    int result = 0;
    try {
        run_maxwell_material_continuity_smoke();
        run_tapered_field_smoke();
        run_conditioned_continuity_smoke();
        run_storm_charging_smoke();
        run_charge_pocket_smoke();
        amrex::Print() << "rrea_amrex_advance_smoke passed\n";
    } catch (std::exception const& exc) {
        result = 1;
        amrex::AllPrint() << "rrea_amrex_advance_smoke failed: "
                          << exc.what() << "\n";
    }
    amrex::Finalize();
    return result;
}
