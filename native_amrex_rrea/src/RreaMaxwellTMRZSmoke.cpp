// Maxwell TM RZ smoke: three physics checks, no reference runs.
//
//   LIGHT CONE   a compact Jz ring pulse at the center reaches a probe at
//                distance d no earlier than d/c and has clearly arrived by
//                d/c + pulse width (front speed = c on the grid);
//   RELAXATION   with uniform sigma and a uniform initial Ez, the field
//                decays as exp(-sigma t / eps0) -- the semi-implicit update
//                must track the analytic curve to < 0.5% over 3 tau;
//   ABSORBER     after the pulse leaves, residual field energy is a small
//                fraction of peak (first-order Silver-Mueller, measured).

#include "rrea/RreaMaxwellTMRZ.H"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {

int failures = 0;

void check(bool ok, char const* what)
{
    if (!ok) {
        std::fprintf(stderr, "FAIL: %s\n", what);
        ++failures;
    }
}

void light_cone_and_absorber()
{
    rrea::MaxwellTMRZ f;
    f.nr = 120;
    f.nz = 240;
    f.dr = 5.0;
    f.dz = 5.0;
    f.resize();
    double const dt = 2.5e-9;
    check(f.CflNumber(dt) < 1.0, "CFL below 1");

    // Driven Jz pulse near the axis at mid-height, Gaussian in r and z,
    // BIPOLAR in time (Gaussian derivative): zero net charge transfer, so
    // no static remnant survives -- everything must radiate and be
    // absorbed.  Turn-on sits deep in the tail (exp(-13) of peak) so the
    // light-cone probe is not polluted by a switch-on precursor.
    int const jc = f.nz / 2;
    double const t_peak = 72 * dt;
    double const t_width = 14 * dt;
    // Probe on the same z row, 100 cells = 500 m out in r.  Flight distance
    // is measured from the source's 6-sigma edge (amplitude ~1.5e-8): the
    // source tail is part of the source, not a causality violation.
    int const ip = 100;
    double const src_w = 3.0 * f.dr;
    double const d = ip * f.dr - 6.0 * src_w;
    double const t_front = d / rrea::kMaxwellC;

    std::vector<double> jz(f.ez.size(), 0.0);
    double peak_energy = 0.0;
    double probe_first_arrival = -1.0;
    double early_max = 0.0;
    double late_max = 0.0;
    int const n_steps = 1600;
    for (int n = 0; n < n_steps; ++n) {
        double const t = n * dt;
        double const gt = -((t - t_peak) / t_width)
            * std::exp(-0.5 * std::pow((t - t_peak) / t_width, 2));
        for (int j = 0; j <= f.nz; ++j) {
            for (int i = 0; i < f.nr; ++i) {
                double const r = (i + 0.5) * f.dr;
                double const z = (j - jc) * f.dz;
                jz[static_cast<std::size_t>(i)
                   + static_cast<std::size_t>(f.nr) * j] =
                    1.0e-6 * gt
                    * std::exp(-0.5 * std::pow(r / src_w, 2))
                    * std::exp(-0.5 * std::pow(z / (4.0 * f.dz), 2));
            }
        }
        rrea::MaxwellStep(f, dt, nullptr, nullptr, nullptr, &jz,
                          nullptr, nullptr);
        double const e_probe = std::fabs(f.Ez(ip, jc));
        if (t < 0.95 * t_front) {
            early_max = std::fmax(early_max, e_probe);
        }
        if (t > t_front && t < t_front + t_peak + 4.0 * t_width) {
            late_max = std::fmax(late_max, e_probe);
            if (probe_first_arrival < 0.0 && e_probe > 0.0) {
                probe_first_arrival = t;
            }
        }
        peak_energy = std::fmax(peak_energy, rrea::MaxwellFieldEnergy(f));
    }
    check(late_max > 0.0, "pulse reaches the probe");
    check(early_max <= 3.0e-3 * late_max,
          "probe quiet before the light cone (front at c)");
    double const residual = rrea::MaxwellFieldEnergy(f) / peak_energy;
    std::printf("light cone: early %.3e vs late %.3e; absorber residual "
                "%.2f%% of peak\n", early_max, late_max, 100.0 * residual);
    check(residual < 0.05, "Silver-Mueller absorbs (< 5% residual energy)");
}

void conductive_relaxation()
{
    rrea::MaxwellTMRZ f;
    f.nr = 24;
    f.nz = 48;
    f.dr = 5.0;
    f.dz = 5.0;
    f.resize();
    double const sigma0 = 5.0e-6;             // S/m, collapse-peak scale
    double const tau = rrea::kMaxwellEps0 / sigma0;   // ~1.77 us
    double const dt = 2.5e-9;                 // a = sigma dt/2eps0 ~ 7e-4
    std::vector<double> sigma_r(f.er.size(), sigma0);
    std::vector<double> sigma_z(f.ez.size(), sigma0);

    // Uniform initial Ez; no curl develops from a uniform interior, so with
    // closed boundaries (no Silver-Mueller -- an OPEN uniform field also
    // drains radiatively, which is physics but not what this isolates) the
    // evolution is the pure semi-implicit conductive decay.
    for (double& value : f.ez) { value = 1.0e5; }
    int const ic = f.nr / 2;
    int const jc = f.nz / 2;
    double worst = 0.0;
    int const n_steps = 2400;                 // ~3.4 tau
    for (int n = 1; n <= n_steps; ++n) {
        rrea::MaxwellAdvanceB(f, dt);
        rrea::MaxwellAdvanceE(f, dt, &sigma_r, &sigma_z, nullptr, nullptr,
                              nullptr, nullptr);
        double const analytic = 1.0e5 * std::exp(-n * dt / tau);
        double const rel =
            std::fabs(f.Ez(ic, jc) - analytic) / std::fmax(analytic, 1.0);
        worst = std::fmax(worst, rel);
    }
    std::printf("relaxation: worst relative error vs exp(-t/tau) over "
                "3.4 tau = %.3e\n", worst);
    check(worst < 5.0e-3, "semi-implicit decay tracks eps0/sigma to <0.5%");
}

void compatible_gradient_has_zero_curl()
{
    rrea::MaxwellTMRZ f;
    f.nr = 17;
    f.nz = 23;
    f.dr = 5.0;
    f.dz = 7.0;
    f.resize();
    std::vector<double> phi(static_cast<std::size_t>(f.nr) * f.nz, 0.0);
    auto p = [&](int i, int j) -> double& {
        return phi[static_cast<std::size_t>(i)
                   + static_cast<std::size_t>(f.nr) * j];
    };
    for (int j = 0; j < f.nz; ++j) {
        for (int i = 0; i < f.nr; ++i) {
            double const r = (i + 0.5) * f.dr;
            double const z = (j + 0.5) * f.dz;
            p(i, j) = 0.013 * r * r + 0.021 * r * z
                - 0.017 * z * z + 3.0 * std::sin(0.01 * r);
        }
    }
    for (int j = 0; j < f.nz; ++j) {
        for (int i = 1; i < f.nr; ++i) {
            f.Er(i, j) = -(p(i, j) - p(i - 1, j)) / f.dr;
        }
    }
    for (int j = 1; j < f.nz; ++j) {
        for (int i = 0; i < f.nr; ++i) {
            f.Ez(i, j) = -(p(i, j) - p(i, j - 1)) / f.dz;
        }
    }
    rrea::MaxwellAdvanceB(f, 1.0);
    double worst = 0.0;
    double scale = 0.0;
    for (int j = 1; j < f.nz; ++j) {
        for (int i = 1; i < f.nr; ++i) {
            worst = std::max(worst, std::abs(f.Bt(i, j)));
            scale = std::max(scale,
                std::abs((f.Ez(i, j) - f.Ez(i - 1, j)) / f.dr)
                + std::abs((f.Er(i, j) - f.Er(i, j - 1)) / f.dz));
        }
    }
    check(worst <= 2.0e-13 * std::max(scale, 1.0),
          "compatible face gradient has zero discrete curl");
}

void divergence_of_curl_is_zero()
{
    rrea::MaxwellTMRZ f;
    f.nr = 19;
    f.nz = 27;
    f.dr = 5.0;
    f.dz = 6.0;
    f.resize();
    for (int j = 0; j <= f.nz; ++j) {
        for (int i = 1; i <= f.nr; ++i) {
            double const r = i * f.dr;
            f.Bt(i, j) = 2.0e-11 * r
                * (0.7 * std::sin(0.23 * j) + 0.2 * std::cos(0.19 * i));
        }
        f.Bt(0, j) = 0.0;
    }
    double const dt = 2.5e-9;
    rrea::MaxwellAdvanceE(
        f, dt, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
    long double worst = 0.0L;
    long double scale = 0.0L;
    for (int j = 0; j < f.nz; ++j) {
        for (int i = 0; i < f.nr; ++i) {
            long double const r_lo = i * static_cast<long double>(f.dr);
            long double const r_hi = (i + 1) * static_cast<long double>(f.dr);
            long double const r_c = (i + 0.5L) * f.dr;
            long double const radial =
                (r_hi * f.Er(i + 1, j) - r_lo * f.Er(i, j))
                / (r_c * f.dr);
            long double const axial =
                (static_cast<long double>(f.Ez(i, j + 1)) - f.Ez(i, j))
                / f.dz;
            worst = std::max(worst, std::abs(radial + axial));
            scale = std::max(scale, std::abs(radial) + std::abs(axial));
        }
    }
    check(worst <= 2.0e-12L * std::max(scale, 1.0L),
          "discrete divergence of the Maxwell curl is zero");
}

void axis_radial_curl_limit()
{
    rrea::MaxwellTMRZ f;
    f.nr = 12;
    f.nz = 9;
    f.dr = 5.0;
    f.dz = 5.0;
    f.resize();
    double const slope = 2.0e-12;  // Btheta = slope * r
    for (int j = 0; j <= f.nz; ++j) {
        for (int i = 0; i <= f.nr; ++i) {
            f.Bt(i, j) = slope * i * f.dr;
        }
    }
    double const dt = 2.5e-9;
    rrea::MaxwellAdvanceE(
        f, dt, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
    double const expected = dt / (rrea::kMaxwellEps0 * rrea::kMaxwellMu0)
        * 2.0 * slope;
    double worst = 0.0;
    for (double const value : f.ez) {
        worst = std::max(worst, std::abs(value - expected));
    }
    check(worst <= 2.0e-13 * std::max(std::abs(expected), 1.0),
          "axis (1/r)d(rBtheta)/dr limit equals 2 dBtheta/dr");
}

void gauss_constraint_follows_continuity_current()
{
    rrea::MaxwellTMRZ f;
    f.nr = 15;
    f.nz = 18;
    f.dr = 5.0;
    f.dz = 7.0;
    f.resize();
    std::vector<double> jr(f.er.size(), 0.0);
    std::vector<double> jz(f.ez.size(), 0.0);
    for (int j = 0; j < f.nz; ++j) {
        for (int i = 1; i <= f.nr; ++i) {
            jr[static_cast<std::size_t>(i)
               + static_cast<std::size_t>(f.nr + 1) * j] =
                3.0e-7 * std::sin(0.13 * i + 0.29 * j);
        }
    }
    for (int j = 0; j <= f.nz; ++j) {
        for (int i = 0; i < f.nr; ++i) {
            jz[static_cast<std::size_t>(i)
               + static_cast<std::size_t>(f.nr) * j] =
                2.0e-7 * std::cos(0.17 * i - 0.31 * j);
        }
    }
    double const dt = 2.5e-9;
    rrea::MaxwellAdvanceE(
        f, dt, nullptr, nullptr, &jr, &jz, nullptr, nullptr);
    double worst = 0.0;
    double scale = 0.0;
    for (int j = 0; j < f.nz; ++j) {
        for (int i = 0; i < f.nr; ++i) {
            double const r_lo = i * f.dr;
            double const r_hi = (i + 1) * f.dr;
            double const r_c = (i + 0.5) * f.dr;
            auto const fr_lo = static_cast<std::size_t>(i)
                + static_cast<std::size_t>(f.nr + 1) * j;
            auto const fr_hi = fr_lo + 1;
            auto const fz_lo = static_cast<std::size_t>(i)
                + static_cast<std::size_t>(f.nr) * j;
            auto const fz_hi = fz_lo + f.nr;
            double const div_j =
                (r_hi * jr[fr_hi] - r_lo * jr[fr_lo]) / (r_c * f.dr)
                + (jz[fz_hi] - jz[fz_lo]) / f.dz;
            double const rho_new = -dt * div_j;
            double const div_e =
                (r_hi * f.er[fr_hi] - r_lo * f.er[fr_lo]) / (r_c * f.dr)
                + (f.ez[fz_hi] - f.ez[fz_lo]) / f.dz;
            double const residual = rrea::kMaxwellEps0 * div_e - rho_new;
            worst = std::max(worst, std::abs(residual));
            scale = std::max(scale, std::abs(rho_new));
        }
    }
    check(worst <= 5.0e-13 * std::max(scale, 1.0e-30),
          "continuity-consistent current preserves discrete Gauss law");
}

void huygens_surface_is_inset_from_the_absorber()
{
    // The recorded surface must sit strictly inside the domain: on the
    // boundary Silver-Mueller makes Btheta an algebraic copy of the
    // tangential E (no independent magnetic information), which the
    // charge-vs-current cancellation in the radio integral then amplifies.
    check(rrea::kRreaEmSurfaceMarginCells >= 2,
          "EM Huygens surface is inset from the absorbing boundary");

    rrea::MaxwellTMRZ f;
    f.nr = 40;
    f.nz = 40;
    f.dr = 5.0;
    f.dz = 5.0;
    f.resize();
    for (int j = 0; j < f.nz; ++j) {
        for (int i = 0; i <= f.nr; ++i) {
            f.Er(i, j) = 3.0 + 0.25 * ((j + 0.5) * f.dz);   // linear in z
        }
    }
    int const j_face = f.nz - rrea::kRreaEmSurfaceMarginCells;
    double const interpolated =
        0.5 * (f.Er(7, j_face - 1) + f.Er(7, j_face));
    double const exact = 3.0 + 0.25 * (j_face * f.dz);
    check(std::abs(interpolated - exact) < 1.0e-12,
          "inset surface gets tangential E by exact interpolation");
}

void ambient_relative_energy_includes_cross_term()
{
    rrea::MaxwellTMRZ scattered;
    scattered.nr = 5;
    scattered.nz = 7;
    scattered.dr = 5.0;
    scattered.dz = 7.0;
    scattered.resize();
    std::vector<double> ambient_er(scattered.er.size(), 2.0e4);
    std::vector<double> ambient_ez(scattered.ez.size(), -1.0e5);
    for (std::size_t i = 0; i < scattered.er.size(); ++i) {
        scattered.er[i] = -0.57 * ambient_er[i];
    }
    for (std::size_t i = 0; i < scattered.ez.size(); ++i) {
        scattered.ez[i] = -0.57 * ambient_ez[i];
    }

    rrea::MaxwellTMRZ total = scattered;
    rrea::MaxwellTMRZ ambient = scattered;
    std::fill(ambient.er.begin(), ambient.er.end(), 0.0);
    std::fill(ambient.ez.begin(), ambient.ez.end(), 0.0);
    std::fill(ambient.btheta.begin(), ambient.btheta.end(), 0.0);
    for (std::size_t i = 0; i < total.er.size(); ++i) {
        total.er[i] += ambient_er[i];
        ambient.er[i] = ambient_er[i];
    }
    for (std::size_t i = 0; i < total.ez.size(); ++i) {
        total.ez[i] += ambient_ez[i];
        ambient.ez[i] = ambient_ez[i];
    }

    double const got = rrea::MaxwellFieldEnergyChangeFromAmbient(
        scattered, ambient_er, ambient_ez);
    double const reference = rrea::MaxwellFieldEnergy(total)
        - rrea::MaxwellFieldEnergy(ambient);
    check(std::abs(got - reference)
              <= 2.0e-13 * std::max(std::abs(reference), 1.0),
          "ambient-relative energy equals U(total)-U(ambient)");
    check(got < 0.0,
          "screening lowers physical energy despite positive scattered energy");
}

}  // namespace

int main()
{
    light_cone_and_absorber();
    conductive_relaxation();
    compatible_gradient_has_zero_curl();
    divergence_of_curl_is_zero();
    axis_radial_curl_limit();
    gauss_constraint_follows_continuity_current();
    huygens_surface_is_inset_from_the_absorber();
    ambient_relative_energy_includes_cross_term();
    if (failures) {
        std::fprintf(stderr, "rrea_maxwell_tm_rz_smoke: %d FAILURES\n",
                     failures);
        return 1;
    }
    std::printf("rrea_maxwell_tm_rz_smoke: PASS (light cone, absorber, "
                "relaxation, Yee identities, axis, Gauss, boundary sampling, "
                "ambient-relative energy)\n");
    return 0;
}
