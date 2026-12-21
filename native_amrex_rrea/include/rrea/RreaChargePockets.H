#ifndef RREA_CHARGE_POCKETS_H
#define RREA_CHARGE_POCKETS_H

// Electrostatic ambient of isotropic Gaussian charge pockets on the axis
// (rrea.initial_field_mode=charge_pockets): an exact Poisson solution, so the
// lateral extent of the thundercloud field is physical rather than imposed.
// A pocket of charge q and width sigma centred at z_c has
//   rho(R) = q (2 pi)^(-3/2) sigma^-3 exp(-R^2 / 2 sigma^2),
//   phi(R) = q erf(x) / (4 pi eps0 R),                       x = R / (sqrt2 sigma),
//   E(R)   = q [erf(x) - (2/sqrt pi) x exp(-x^2)] / (4 pi eps0 R^2)  along R_hat,
// from Gauss's law for a spherically symmetric charge (Jackson, Classical
// Electrodynamics, 3rd ed., sec. 1.3-1.4).  At the centre phi = q sqrt(2/pi) /
// (4 pi eps0 sigma) and E = 0.  AMReX-free: the engine and the
// rrea_ambient_field_probe that serves the driver share this one owner.

#include "rrea/RreaConstants.H"

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace rrea {

struct ChargePocket {
    double charge_c = 0.0;
    double z_m = 0.0;      // centre on the axis, in the caller's z frame
    double sigma_m = 0.0;
};

struct PocketField {
    double phi_v = 0.0;
    double er_v_per_m = 0.0;
    double ez_v_per_m = 0.0;
};

// phi and E = -grad phi of all pockets at (r, z).  Below x = 1e-2 the erf
// differences cancel, so the Maclaurin series (next terms x^6 relative) apply.
[[nodiscard]] RREA_HOST_DEVICE inline PocketField GaussianPocketField(
    double r, double z, ChargePocket const* pockets, int count) noexcept
{
    double constexpr coulomb = 1.0 / (4.0 * pi * eps0);
    double constexpr two_over_sqrt_pi = 1.1283791670955125739;
    double constexpr sqrt2 = 1.4142135623730950488;
    PocketField out;
    for (int n = 0; n < count; ++n) {
        double const dz = z - pockets[n].z_m;
        double const sigma = pockets[n].sigma_m;
        double const radius = std::sqrt(r * r + dz * dz);
        double const x = radius / (sqrt2 * sigma);
        double const kq = coulomb * pockets[n].charge_c;
        double phi_over_kq;
        double field_per_radius;  // |E| / R, so E = field_per_radius * (r, dz)
        if (x < 1.0e-2) {
            double const x2 = x * x;
            phi_over_kq = two_over_sqrt_pi * (1.0 - x2 / 3.0 + x2 * x2 / 10.0)
                / (sqrt2 * sigma);
            field_per_radius = kq * two_over_sqrt_pi
                * (1.0 / 3.0 - x2 / 5.0 + x2 * x2 / 14.0)
                / (sqrt2 * sigma * sigma * sigma);
        } else {
            double const erf_x = std::erf(x);
            phi_over_kq = erf_x / radius;
            field_per_radius = kq
                * (erf_x - two_over_sqrt_pi * x * std::exp(-x * x))
                / (radius * radius * radius);
        }
        out.phi_v += kq * phi_over_kq;
        out.er_v_per_m += field_per_radius * r;
        out.ez_v_per_m += field_per_radius * dz;
    }
    return out;
}

// Storm-charging Q0 of the pockets: a generator current I between neutral
// pockets gives dQ+/dt = I, so the field scales as (1 + I t / Q0) with Q0 the
// positive charge.  A non-neutral list moves no charge between pockets: 0.
[[nodiscard]] inline double PocketTransferCharge(
    std::vector<ChargePocket> const& pockets) noexcept
{
    double positive = 0.0;
    double net = 0.0;
    for (ChargePocket const& pocket : pockets) {
        positive += pocket.charge_c > 0.0 ? pocket.charge_c : 0.0;
        net += pocket.charge_c;
    }
    return std::abs(net) <= 1.0e-12 * positive ? positive : 0.0;
}

// Pockets from flat (charge C, altitude m MSL, sigma m) triples, centres moved
// into the frame whose z = 0 lies at altitude_at_z0_m.
inline std::vector<ChargePocket> ChargePocketsFromTriples(
    std::vector<double> const& values, double altitude_at_z0_m)
{
    if (values.empty() || values.size() % 3 != 0) {
        throw std::invalid_argument(
            "charge pockets need (charge_C altitude_m_MSL sigma_m) triples");
    }
    std::vector<ChargePocket> pockets;
    for (std::size_t n = 0; n < values.size(); n += 3) {
        ChargePocket const pocket{values[n], values[n + 1] - altitude_at_z0_m, values[n + 2]};
        if (!std::isfinite(pocket.charge_c) || !std::isfinite(pocket.z_m)
            || !std::isfinite(pocket.sigma_m) || !(pocket.sigma_m > 0.0)) {
            throw std::invalid_argument(
                "charge pocket " + std::to_string(n / 3)
                + " needs finite charge and altitude and a positive sigma");
        }
        pockets.push_back(pocket);
    }
    return pockets;
}

}  // namespace rrea

#endif
