// Sampler-level spectrum smoke for the discrete scattering channels
// (2026-07 scattering review, harness stage B3).
//
// Loads the real v4 manifest/tables and evaluates each sampler's quantile
// function on a dense deterministic u-grid (the samplers are pure functions
// of (E, u), so this measures the exact sampled distribution with no Monte
// Carlo noise), comparing against independent analytic references:
//
//   - Moller secondary energy vs the closed-form Moller CDF and mean transfer
//     (catches the 13-node linear-interpolation tail bias, audit finding F2);
//   - Bhabha secondary energy vs the FULL Bhabha DCS CDF (expected FAIL until
//     the Phase-D full-DCS table regen, audit F1);
//   - brems photon energy endpoints + optional comparison against the fine
//     Seltzer-Berger CDF fixture written by
//     scripts/validate_rrea_scattering_vs_geant4_data.py;
//   - brems photon angle moments vs the Geant4/Tsai contract distribution
//     (expected FAIL until Phase-D, audit F8: runtime uses a plain
//     exponential);
//   - in-flight annihilation final state: energy closure, kinematic support,
//     and mean photon energy fraction vs the Heitler spectrum (expected FAIL
//     until Phase-D, audit F11);
//   - the Moller two-body lab-angle spec: transverse/longitudinal momentum
//     closure of cos^2(theta) = T(K+2mc^2)/(K(T+2mc^2)).
//
// usage: rrea_scattering_sampler_smoke <manifest.json> [brems_fixture.csv]

#include "rrea/RreaInteractionTables.H"

#include <AMReX.H>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr double kMeC2eV = 510998.95069;
constexpr double kWthEv = 1.0e5;
constexpr double kKappaMin = 0.05;
// Golden sampler outputs captured from the reference build (see the golden block
// in main()).  Locks bit-level determinism of the Khan/Sauter-Gavrila rejection
// samplers; update deliberately only when the sampler physics changes.
constexpr double GOLD_C1 = 0.253592432377;  // Compton cos(theta) @ 5 MeV, u=(0.3,0.7)
constexpr double GOLD_C2 = 0.992888749965;  // Compton cos(theta) @ 50 MeV, u=(0.9,0.1)
constexpr double GOLD_P1 = 0.784083862737;  // photoelectron cos(theta) @ 100 keV, u=(0.3,0.7)
constexpr double GOLD_P2 = 0.001476873502;  // photoelectron cos(theta) @ 30 keV, u=(0.8,0.2)
int g_failures = 0;

void check(bool ok, std::string const& label, std::string const& detail, bool required = true)
{
    std::cout << (ok ? "[PASS] " : (required ? "[FAIL] " : "[MEASURED] "))
              << label << ": " << detail << "\n";
    if (!ok && required) { ++g_failures; }
}

struct Kin {
    double gamma, beta2, tau;
};

Kin kin(double k_eV)
{
    Kin out;
    out.tau = k_eV / kMeC2eV;
    out.gamma = 1.0 + out.tau;
    out.beta2 = 1.0 - 1.0 / (out.gamma * out.gamma);
    return out;
}

// ---- Moller closed-form reference ----------------------------------------

double moller_bracket(double k_eV, double eps)
{
    auto const q = kin(k_eV);
    double const g2 = q.gamma * q.gamma;
    return (q.tau * q.tau / g2) * (0.5 - eps) + 1.0 / eps - 1.0 / (1.0 - eps)
           - ((2.0 * q.gamma - 1.0) / g2) * std::log((1.0 - eps) / eps);
}

double moller_cdf(double k_eV, double t_eV)
{
    double const x0 = kWthEv / k_eV;
    double const x = std::min(std::max(t_eV / k_eV, x0), 0.5);
    double const total = moller_bracket(k_eV, x0);
    if (x >= 0.5) { return 1.0; }
    return (total - moller_bracket(k_eV, x)) / total;
}

double moller_dcs_shape(double k_eV, double eps)
{
    auto const q = kin(k_eV);
    double const g2 = q.gamma * q.gamma;
    return 1.0 / (eps * eps) + 1.0 / ((1.0 - eps) * (1.0 - eps)) + (q.tau * q.tau) / g2
           - ((2.0 * q.gamma - 1.0) / g2) / (eps * (1.0 - eps));
}

double moller_mean_secondary_eV(double k_eV)
{
    double const x0 = kWthEv / k_eV;
    int const n = 20000;
    double const l0 = std::log(x0);
    double const l1 = std::log(0.5);
    double num = 0.0;
    double den = 0.0;
    double prev_eps = x0;
    double prev_f = moller_dcs_shape(k_eV, x0);
    for (int i = 1; i <= n; ++i) {
        double const eps = std::exp(l0 + (l1 - l0) * i / n);
        double const f = moller_dcs_shape(k_eV, eps);
        double const w = 0.5 * (eps - prev_eps);
        num += w * (prev_eps * prev_f + eps * f);
        den += w * (prev_f + f);
        prev_eps = eps;
        prev_f = f;
    }
    return k_eV * num / den;
}

// ---- Full-Bhabha reference CDF --------------------------------------------

struct BhabhaRef {
    std::vector<double> eps;
    std::vector<double> cum;  // normalized CDF over [eps_c, 1]
};

BhabhaRef bhabha_reference(double k_eV)
{
    auto const q = kin(k_eV);
    double const y = 1.0 / (q.gamma + 1.0);
    double const one2y = 1.0 - 2.0 * y;
    double const b1 = 2.0 - y * y;
    double const b2 = one2y * (3.0 + y * y);
    double const b3 = one2y * one2y + one2y * one2y * one2y;
    double const b4 = one2y * one2y * one2y;
    auto dcs = [&](double eps) {
        double const v = 1.0 / (q.beta2 * eps * eps) - b1 / eps + b2 - b3 * eps + b4 * eps * eps;
        return std::max(v, 0.0);
    };
    BhabhaRef ref;
    double const eps_c = kWthEv / k_eV;
    int const n = 4000;
    double const l0 = std::log(eps_c);
    ref.eps.push_back(eps_c);
    ref.cum.push_back(0.0);
    double prev_eps = eps_c;
    double prev_f = dcs(eps_c);
    double total = 0.0;
    for (int i = 1; i <= n; ++i) {
        double const eps = std::exp(l0 + (0.0 - l0) * i / n);
        double const f = dcs(eps);
        total += 0.5 * (eps - prev_eps) * (prev_f + f);
        ref.eps.push_back(eps);
        ref.cum.push_back(total);
        prev_eps = eps;
        prev_f = f;
    }
    for (auto& c : ref.cum) { c /= total; }
    return ref;
}

double bhabha_cdf(BhabhaRef const& ref, double eps)
{
    if (eps <= ref.eps.front()) { return 0.0; }
    if (eps >= ref.eps.back()) { return 1.0; }
    auto const it = std::lower_bound(ref.eps.begin(), ref.eps.end(), eps);
    std::size_t const hi = static_cast<std::size_t>(it - ref.eps.begin());
    std::size_t const lo = hi - 1;
    double const t = (eps - ref.eps[lo]) / (ref.eps[hi] - ref.eps[lo]);
    return ref.cum[lo] + t * (ref.cum[hi] - ref.cum[lo]);
}

// ---- Tsai brems-angle contract moments ------------------------------------

void tsai_moments(double& mean_u, double& rms_u)
{
    double const a = 0.625;
    double const d = 27.0;
    int const n = 200000;
    double const umax = 40.0;
    double m0 = 0.0;
    double m1 = 0.0;
    double m2 = 0.0;
    for (int i = 0; i < n; ++i) {
        double const u = umax * (i + 0.5) / n;
        double const f = u * std::exp(-a * u) + d * u * std::exp(-3.0 * a * u);
        m0 += f;
        m1 += f * u;
        m2 += f * u * u;
    }
    mean_u = m1 / m0;
    rms_u = std::sqrt(m2 / m0);
}

// ---- Heitler annihilation spectrum reference -------------------------------

void heitler_reference(double k_eV, double& eps_lo, double& eps_hi, double& mean_eps)
{
    double const gamma = 1.0 + k_eV / kMeC2eV;
    double const beta_cm = std::sqrt((gamma - 1.0) / (gamma + 1.0));
    eps_lo = 0.5 * (1.0 - beta_cm);
    eps_hi = 0.5 * (1.0 + beta_cm);
    double const gp1 = gamma + 1.0;
    auto f = [&](double eps) {
        return (1.0 / eps)
               * (1.0 + 2.0 * gamma / (gp1 * gp1) - eps - 1.0 / (gp1 * gp1 * eps));
    };
    int const n = 20000;
    double m0 = 0.0;
    double m1 = 0.0;
    for (int i = 0; i < n; ++i) {
        double const eps = eps_lo + (eps_hi - eps_lo) * (i + 0.5) / n;
        double const w = std::max(f(eps), 0.0);
        m0 += w;
        m1 += w * eps;
    }
    mean_eps = m1 / m0;
}

// ---- Klein-Nishina reference moments (dsigma/dmu over mu in [-1,1]) ---------

void kn_moments(double alpha, double& mean_eps, double& mean_mu, double& eps_min)
{
    int const n = 400000;
    double const h = 2.0 / n;
    double m0 = 0.0, meps = 0.0, mmu = 0.0;
    for (int i = 0; i <= n; ++i) {
        double const mu = -1.0 + h * i;
        double const w = (i == 0 || i == n) ? 0.5 : 1.0;
        double const eps = 1.0 / (1.0 + alpha * (1.0 - mu));
        double const sin2 = 1.0 - mu * mu;
        double const f = eps * eps * (eps + 1.0 / eps - sin2);  // KN dsigma/dmu shape
        m0 += w * f;
        meps += w * f * eps;
        mmu += w * f * mu;
    }
    mean_eps = meps / m0;
    mean_mu = mmu / m0;
    eps_min = 1.0 / (1.0 + 2.0 * alpha);
}

// ---- Sauter-Gavrila reference <cos theta> (dsigma/dmu over mu) --------------

double sauter_gavrila_mean_mu(double k_eV)
{
    double const gamma = 1.0 + k_eV / kMeC2eV;
    double const beta = std::sqrt(gamma * gamma - 1.0) / gamma;
    double const b = 0.5 * gamma * (gamma - 1.0) * (gamma - 2.0);
    int const n = 400000;
    double const h = 2.0 / n;
    double m0 = 0.0, mmu = 0.0;
    for (int i = 0; i <= n; ++i) {
        double const mu = -1.0 + h * i;
        double const w = (i == 0 || i == n) ? 0.5 : 1.0;
        double const t = 1.0 - beta * mu;
        double f = (1.0 - mu * mu) / (t * t * t * t) * (1.0 + b * t);
        f = std::max(f, 0.0);
        m0 += w * f;
        mmu += w * f * mu;
    }
    return mmu / m0;
}

// ---- fixture ---------------------------------------------------------------

std::map<double, std::vector<std::pair<double, double>>> load_fixture(std::string const& path)
{
    std::map<double, std::vector<std::pair<double, double>>> out;
    std::ifstream in(path);
    if (!in) { return out; }
    std::string line;
    std::getline(in, line);  // header
    while (std::getline(in, line)) {
        std::stringstream ss(line);
        std::string a, b, c;
        if (!std::getline(ss, a, ',') || !std::getline(ss, b, ',') || !std::getline(ss, c, ',')) {
            continue;
        }
        out[std::stod(a)].push_back({std::stod(b), std::stod(c)});
    }
    return out;
}

double fixture_cdf(std::vector<std::pair<double, double>> const& kv, double kappa)
{
    if (kappa <= kv.front().first) { return kv.front().second; }
    if (kappa >= kv.back().first) { return kv.back().second; }
    auto const it = std::lower_bound(
        kv.begin(), kv.end(), std::make_pair(kappa, -1.0));
    std::size_t const hi = static_cast<std::size_t>(it - kv.begin());
    std::size_t const lo = hi - 1;
    double const t = (kappa - kv[lo].first) / (kv[hi].first - kv[lo].first);
    return kv[lo].second + t * (kv[hi].second - kv[lo].second);
}

std::string fmt(double v)
{
    std::ostringstream ss;
    ss.precision(4);
    ss << v;
    return ss.str();
}

}  // namespace

int main(int argc, char** argv)
{
    if (argc < 2) {
        std::cerr << "usage: rrea_scattering_sampler_smoke <manifest.json> [brems_fixture.csv]\n";
        return EXIT_FAILURE;
    }
    rrea::RreaInteractionTables tables;
    try {
        tables.Load(argv[1]);
    } catch (std::exception const& exc) {
        std::cerr << "table load failed: " << exc.what() << "\n";
        return EXIT_FAILURE;
    }
    std::vector<double> const energies_MeV = {0.3, 1.0, 5.0, 20.0, 100.0};
    int const n_u = 200001;

    // ---- Moller secondary spectrum ----------------------------------------
    for (double e_mev : energies_MeV) {
        double const k_eV = e_mev * 1.0e6;
        double max_du = 0.0;
        double mean_t = 0.0;
        double t_min = 1e300;
        double t_max = -1e300;
        for (int i = 0; i < n_u; ++i) {
            double const u = (i + 0.5) / n_u;
            double const t = tables.SampleMollerSecondaryEnergy(k_eV, u);
            mean_t += t;
            t_min = std::min(t_min, t);
            t_max = std::max(t_max, t);
            max_du = std::max(max_du, std::abs(u - moller_cdf(k_eV, t)));
        }
        mean_t /= n_u;
        double const mean_ref = moller_mean_secondary_eV(k_eV);
        check(max_du <= 0.005, "moller_cdf_distance_" + fmt(e_mev) + "MeV",
              "max|u - u_analytic| = " + fmt(max_du) + " (tol 0.005; pre-fix tail-node bias F2)");
        check(std::abs(mean_t / mean_ref - 1.0) <= 0.01,
              "moller_mean_secondary_" + fmt(e_mev) + "MeV",
              "sampled <T> = " + fmt(mean_t) + " eV vs analytic " + fmt(mean_ref)
                  + " eV, ratio " + fmt(mean_t / mean_ref) + " (tol 1%)");
        check(t_min >= kWthEv * (1.0 - 1.0e-9) && t_max <= 0.5 * k_eV * (1.0 + 1.0e-9),
              "moller_support_" + fmt(e_mev) + "MeV",
              "T in [" + fmt(t_min) + ", " + fmt(t_max) + "] eV");
    }

    // ---- Bhabha secondary spectrum vs full DCS -----------------------------
    for (double e_mev : energies_MeV) {
        double const k_eV = e_mev * 1.0e6;
        auto const ref = bhabha_reference(k_eV);
        double max_du = 0.0;
        for (int i = 0; i < n_u; ++i) {
            double const u = (i + 0.5) / n_u;
            double const t = tables.SamplePositronBhabhaSecondaryEnergy(k_eV, u);
            max_du = std::max(max_du, std::abs(u - bhabha_cdf(ref, t / k_eV)));
        }
        check(max_du <= 0.01, "bhabha_cdf_vs_full_dcs_" + fmt(e_mev) + "MeV",
              "max|u - u_fullDCS| = " + fmt(max_du)
                  + " (tol 0.01; pre-fix 1/T^2+K/2 tables, F1)");
    }

    // ---- Brems photon energy ------------------------------------------------
    auto const fixture = (argc >= 3) ? load_fixture(argv[2]) : decltype(load_fixture(""))();
    for (double e_mev : energies_MeV) {
        double const k_eV = e_mev * 1.0e6;
        double const q0 = tables.SampleBremsstrahlungPhotonEnergy(k_eV, 0.0);
        double const q1 = tables.SampleBremsstrahlungPhotonEnergy(k_eV, 1.0);
        check(std::abs(q0 / (kKappaMin * k_eV) - 1.0) <= 1.0e-6
                  && std::abs(q1 / k_eV - 1.0) <= 1.0e-6,
              "brems_energy_endpoints_" + fmt(e_mev) + "MeV",
              "q(0)/0.05K = " + fmt(q0 / (kKappaMin * k_eV)) + ", q(1)/K = " + fmt(q1 / k_eV));
        auto const fx = fixture.find(e_mev);
        if (fx != fixture.end()) {
            double max_du = 0.0;
            for (int i = 0; i < n_u; ++i) {
                double const u = (i + 0.5) / n_u;
                double const kappa = tables.SampleBremsstrahlungPhotonEnergy(k_eV, u) / k_eV;
                max_du = std::max(max_du, std::abs(u - fixture_cdf(fx->second, kappa)));
            }
            check(max_du <= 0.01, "brems_energy_vs_fine_sb_" + fmt(e_mev) + "MeV",
                  "max|u - u_fineSB| = " + fmt(max_du)
                      + " (tol 0.01; pre-fix coarse-trapezoid CDF, S4b)");
        }
    }

    // ---- Brems photon angle vs Tsai contract --------------------------------
    {
        double tsai_mean = 0.0;
        double tsai_rms = 0.0;
        tsai_moments(tsai_mean, tsai_rms);
        for (double e_mev : {1.0, 10.0}) {
            double const k_eV = e_mev * 1.0e6;
            double const gamma_tot = 1.0 + k_eV / kMeC2eV;
            double m1 = 0.0;
            double m2 = 0.0;
            for (int i = 0; i < n_u; ++i) {
                double const u = (i + 0.5) / n_u;
                double const ct = tables.SampleBremsstrahlungCosTheta(k_eV, u);
                double const theta = std::acos(std::min(std::max(ct, -1.0), 1.0));
                double const gu = gamma_tot * theta;
                m1 += gu;
                m2 += gu * gu;
            }
            m1 /= n_u;
            m2 = std::sqrt(m2 / n_u);
            bool const ok = std::abs(m1 / tsai_mean - 1.0) <= 0.05
                            && std::abs(m2 / tsai_rms - 1.0) <= 0.05;
            check(ok, "brems_angle_tsai_" + fmt(e_mev) + "MeV",
                  "<gamma theta> = " + fmt(m1) + " (Tsai " + fmt(tsai_mean) + "), rms = "
                      + fmt(m2) + " (Tsai " + fmt(tsai_rms)
                      + ") (tol 5%; pre-fix exponential sampler, F8)");
        }
    }

    // ---- In-flight annihilation ---------------------------------------------
    for (double e_mev : {0.3, 1.0, 5.0}) {
        double const k_eV = e_mev * 1.0e6;
        double eps_lo = 0.0;
        double eps_hi = 0.0;
        double mean_ref = 0.0;
        heitler_reference(k_eV, eps_lo, eps_hi, mean_ref);
        double const e_total = k_eV + 2.0 * kMeC2eV;
        int const n1 = 601;
        int const n3 = 11;
        long n_draws = 0;
        long n_out = 0;
        double mean_eps = 0.0;
        double worst_closure = 0.0;
        for (int i = 0; i < n1; ++i) {
            for (int j = 0; j < n3; ++j) {
                double const u1 = (i + 0.5) / n1;
                double const u3 = (j + 0.5) / n3;
                auto const fs = tables.SamplePositronAnnihilationFinalState(k_eV, u1, 0.5, u3);
                if (!fs.valid) { continue; }
                ++n_draws;
                double const eps = fs.photon1_energy_eV / e_total;
                mean_eps += eps;
                if (eps < eps_lo * (1.0 - 1.0e-9) || eps > eps_hi * (1.0 + 1.0e-9)) { ++n_out; }
                worst_closure = std::max(
                    worst_closure,
                    std::abs((fs.photon1_energy_eV + fs.photon2_energy_eV) / e_total - 1.0));
            }
        }
        mean_eps /= std::max<long>(n_draws, 1);
        check(worst_closure <= 5.0e-9, "annihilation_energy_closure_" + fmt(e_mev) + "MeV",
              "max |sum(E_gamma)/E_total - 1| = " + fmt(worst_closure));
        check(n_out == 0, "annihilation_support_" + fmt(e_mev) + "MeV",
              fmt(100.0 * n_out / std::max<long>(n_draws, 1))
                  + "% of draws outside the kinematic range ["
                  + fmt(eps_lo) + ", " + fmt(eps_hi) + "] (pre-fix lab-beta support, F11)");
        check(std::abs(mean_eps / mean_ref - 1.0) <= 0.01,
              "annihilation_mean_fraction_" + fmt(e_mev) + "MeV",
              "sampled <eps> = " + fmt(mean_eps) + " vs Heitler " + fmt(mean_ref)
                  + " (tol 1%; pre-fix constant-kernel 1/eps sampling, F11)");
    }

    // ---- Moller two-body lab-angle spec closure ------------------------------
    {
        double worst = 0.0;
        for (double k_mev : {0.5, 2.0, 10.0}) {
            double const k_eV = k_mev * 1.0e6;
            for (int i = 1; i < 20; ++i) {
                double const t_eV = kWthEv + (0.5 * k_eV - kWthEv) * i / 20.0;
                double const kp = k_eV - t_eV;
                auto p_of = [](double ke) {
                    return std::sqrt(ke * (ke + 2.0 * kMeC2eV));
                };
                auto cos_of = [&](double t, double k) {
                    return std::sqrt(t * (k + 2.0 * kMeC2eV) / (k * (t + 2.0 * kMeC2eV)));
                };
                double const c1 = cos_of(kp, k_eV);
                double const c2 = cos_of(t_eV, k_eV);
                double const p0 = p_of(k_eV);
                double const p1 = p_of(kp);
                double const p2 = p_of(t_eV);
                double const dlong = (p1 * c1 + p2 * c2 - p0) / p0;
                double const dtrans =
                    (p1 * std::sqrt(1.0 - c1 * c1) - p2 * std::sqrt(1.0 - c2 * c2)) / p0;
                worst = std::max({worst, std::abs(dlong), std::abs(dtrans)});
            }
        }
        check(worst <= 1.0e-12, "moller_lab_angle_spec_closure",
              "max momentum-closure residual = " + fmt(worst));
    }

    // ---- Compton Klein-Nishina final state (Khan rejection) -----------------
    for (double e_mev : {0.5, 5.0, 50.0}) {
        double const e_eV = e_mev * 1.0e6;
        double const alpha = e_eV / kMeC2eV;
        double mean_eps_ref = 0.0, mean_mu_ref = 0.0, eps_min = 0.0;
        kn_moments(alpha, mean_eps_ref, mean_mu_ref, eps_min);
        double mean_eps = 0.0, mean_mu = 0.0, worst_cons = 0.0;
        long n_out = 0;
        int const n = 200001;
        for (int i = 0; i < n; ++i) {
            double const u1 = (i + 0.5) / n;
            double const u2 = std::fmod(u1 * 7919.0 + 0.5, 1.0);  // decorrelated accept draw
            auto const st = tables.SampleComptonKleinNishinaFinalState(e_eV, u1, u2);
            double const eps = st.scattered_photon_energy_eV / e_eV;
            mean_eps += eps;
            mean_mu += st.cos_theta;
            worst_cons = std::max(worst_cons,
                std::abs((st.scattered_photon_energy_eV + st.recoil_electron_energy_eV) / e_eV - 1.0));
            if (eps < eps_min * (1.0 - 1.0e-6) || eps > 1.0 + 1.0e-6) { ++n_out; }
        }
        mean_eps /= n;
        mean_mu /= n;
        check(worst_cons <= 1.0e-9, "compton_energy_closure_" + fmt(e_mev) + "MeV",
              "max |(E'+T_e)/E - 1| = " + fmt(worst_cons));
        check(n_out == 0, "compton_support_" + fmt(e_mev) + "MeV",
              fmt(100.0 * n_out / n) + "% outside eps in [" + fmt(eps_min) + ", 1]");
        check(std::abs(mean_eps / mean_eps_ref - 1.0) <= 0.02,
              "compton_mean_scattered_fraction_" + fmt(e_mev) + "MeV",
              "sampled <E'/E> = " + fmt(mean_eps) + " vs Klein-Nishina " + fmt(mean_eps_ref)
                  + " (tol 2%)");
        check(std::abs(mean_mu - mean_mu_ref) <= 0.02,
              "compton_mean_costheta_" + fmt(e_mev) + "MeV",
              "sampled <cos theta> = " + fmt(mean_mu) + " vs Klein-Nishina " + fmt(mean_mu_ref)
                  + " (tol 0.02)");
    }

    // ---- Photoelectric Sauter-Gavrila photoelectron angle -------------------
    {
        double prev_mean_mu = -2.0;
        for (double e_kev : {20.0, 100.0, 500.0}) {
            double const t_eV = e_kev * 1.0e3;
            double const mean_mu_ref = sauter_gavrila_mean_mu(t_eV);
            double mean_mu = 0.0;
            long n_out = 0;
            int const n = 200001;
            for (int i = 0; i < n; ++i) {
                double const u = (i + 0.5) / n;
                double const u2 = std::fmod(u * 7919.0 + 0.5, 1.0);  // decorrelated azimuth/seed
                double const mu = tables.SamplePhotoelectronCosTheta(t_eV, u, u2);
                mean_mu += mu;
                if (mu < -1.0 - 1.0e-9 || mu > 1.0 + 1.0e-9) { ++n_out; }
            }
            mean_mu /= n;
            check(n_out == 0, "photoelectron_support_" + fmt(e_kev) + "keV",
                  fmt(n_out) + " out-of-range cos theta");
            check(std::abs(mean_mu - mean_mu_ref) <= 0.03,
                  "photoelectron_mean_costheta_" + fmt(e_kev) + "keV",
                  "sampled <cos theta> = " + fmt(mean_mu) + " vs Sauter-Gavrila "
                      + fmt(mean_mu_ref) + " (tol 0.03)");
            check(mean_mu > prev_mean_mu, "photoelectron_forward_boost_" + fmt(e_kev) + "keV",
                  "<cos theta> = " + fmt(mean_mu) + " increases with energy (was " + fmt(prev_mean_mu)
                      + ")");
            prev_mean_mu = mean_mu;
        }
    }

    // ---- Pair production energy sharing (Geant4 BetheHeitler5D CDF) ----------
    for (double e_mev : {2.0, 10.0, 100.0}) {
        double const e_eV = e_mev * 1.0e6;
        double mean_x = 0.0, worst_closure = 0.0;
        long n_out = 0, n_valid = 0;
        int const n = 100001;
        for (int i = 0; i < n; ++i) {
            double const u = (i + 0.5) / n;
            auto const st = tables.SamplePairFinalState(
                e_eV, rrea::RreaPhotonChannel::PairProduction, u, 0.5, 0.5, 0.5, 0.5);
            if (!st.valid) { continue; }
            ++n_valid;
            double const e_e_tot = st.electron_energy_eV + kMeC2eV;
            double const e_p_tot = st.positron_energy_eV + kMeC2eV;
            double const x = e_e_tot / (e_e_tot + e_p_tot);
            mean_x += x;
            if (x < 0.0 || x > 1.0) { ++n_out; }
            double const ksum = st.electron_energy_eV + st.positron_energy_eV
                + st.recoil_electron_energy_eV + st.local_deposit_energy_eV;
            worst_closure = std::max(worst_closure,
                std::abs(ksum / (e_eV - 2.0 * kMeC2eV) - 1.0));
        }
        mean_x /= std::max<long>(n_valid, 1);
        check(n_valid == n, "pair_valid_" + fmt(e_mev) + "MeV",
              fmt(n_valid) + " / " + fmt(n) + " valid final states");
        check(n_out == 0, "pair_share_support_" + fmt(e_mev) + "MeV",
              fmt(n_out) + " electron fractions outside [0, 1]");
        check(std::abs(mean_x - 0.5) <= 0.02, "pair_share_symmetry_" + fmt(e_mev) + "MeV",
              "sampled <x_e-> = " + fmt(mean_x) + " (Geant4 pair sharing ~symmetric, tol 0.02)");
        check(worst_closure <= 1.0e-6, "pair_energy_closure_" + fmt(e_mev) + "MeV",
              "max |kinetic_sum/(E - 2 mc^2) - 1| = " + fmt(worst_closure));
    }

    // ---- Determinism + golden-value lock -----------------------------------
    {
        double const c1 = tables.SampleComptonKleinNishinaFinalState(5.0e6, 0.3, 0.7).cos_theta;
        double const c2 = tables.SampleComptonKleinNishinaFinalState(5.0e6, 0.3, 0.7).cos_theta;
        check(c1 == c2, "compton_determinism", "reproducible cos theta = " + fmt(c1));
        double const p1 = tables.SamplePhotoelectronCosTheta(1.0e5, 0.3, 0.7);
        double const p2 = tables.SamplePhotoelectronCosTheta(1.0e5, 0.3, 0.7);
        check(p1 == p2, "photoelectron_determinism", "reproducible cos theta = " + fmt(p1));
        struct Golden { double got, want; const char* label; };
        const Golden goldens[] = {
            {tables.SampleComptonKleinNishinaFinalState(5.0e6, 0.3, 0.7).cos_theta, GOLD_C1, "compton_golden_5MeV"},
            {tables.SampleComptonKleinNishinaFinalState(50.0e6, 0.9, 0.1).cos_theta, GOLD_C2, "compton_golden_50MeV"},
            {tables.SamplePhotoelectronCosTheta(1.0e5, 0.3, 0.7), GOLD_P1, "photoelectron_golden_100keV"},
            {tables.SamplePhotoelectronCosTheta(3.0e4, 0.8, 0.2), GOLD_P2, "photoelectron_golden_30keV"},
        };
        auto fmt9 = [](double v) {
            std::ostringstream ss;
            ss.precision(12);
            ss << std::fixed << v;
            return ss.str();
        };
        for (auto const& g : goldens) {
            check(std::abs(g.got - g.want) <= 1.0e-9, g.label,
                  "got " + fmt9(g.got) + " want " + fmt9(g.want));
        }
    }

    if (g_failures > 0) {
        std::cout << "rrea_scattering_sampler_smoke: " << g_failures
                  << " check(s) failed (pre-Phase-D failures are expected guard-rails: "
                     "F1 Bhabha, F2 Moller tail, F8 Tsai angle, F11 annihilation, S4b brems)\n";
        return EXIT_FAILURE;
    }
    std::cout << "rrea_scattering_sampler_smoke passed manifest_sha256="
              << tables.ManifestSha256() << "\n";
    return EXIT_SUCCESS;
}
