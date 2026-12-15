#ifndef RREA_TRANSPORT_PATH_H
#define RREA_TRANSPORT_PATH_H

#include <AMReX_REAL.H>

#include "rrea/RreaKineticSupport.H"
#include <cmath>

namespace rrea {

struct RreaTransportPathSegment {
    amrex::Real start_x_m = 0.0;
    amrex::Real start_y_m = 0.0;
    amrex::Real start_z_m = 0.0;
    amrex::Real end_x_m = 0.0;
    amrex::Real end_y_m = 0.0;
    amrex::Real end_z_m = 0.0;
    amrex::Real full_length_m = 0.0;
    amrex::Real in_domain_begin_fraction = 0.0;
    amrex::Real in_domain_end_fraction = 0.0;
    amrex::Real in_domain_length_m = 0.0;
    bool exits_domain = false;
    amrex::Real domain_r_lo_m = 0.0;
    amrex::Real domain_r_hi_m = 0.0;
    amrex::Real domain_z_lo_m = 0.0;
    amrex::Real domain_z_hi_m = 0.0;

    void PointAtFullPathFraction(
        amrex::Real fraction,
        amrex::Real& x_m,
        amrex::Real& y_m,
        amrex::Real& z_m) const noexcept;
    void PointAtInDomainFraction(
        amrex::Real fraction,
        amrex::Real& x_m,
        amrex::Real& y_m,
        amrex::Real& z_m) const noexcept;
    [[nodiscard]] bool OutsideCertifiedDomain(
        amrex::Real r_m, amrex::Real z_m) const noexcept;
};

inline bool RreaTransportPathSegment::OutsideCertifiedDomain(
    amrex::Real r_m, amrex::Real z_m) const noexcept
{
    if (!std::isfinite(static_cast<double>(r_m))
        || !std::isfinite(static_cast<double>(z_m))) {
        return true;
    }
    if (r_m < domain_r_lo_m || r_m >= domain_r_hi_m) {
        return true;
    }
    return z_m < domain_z_lo_m || z_m >= domain_z_hi_m;
}

inline void RreaTransportPathSegment::PointAtFullPathFraction(
    amrex::Real fraction,
    amrex::Real& x_m,
    amrex::Real& y_m,
    amrex::Real& z_m) const noexcept
{
    fraction = std::max(amrex::Real(0.0), std::min(amrex::Real(1.0), fraction));
    x_m = start_x_m + fraction * (end_x_m - start_x_m);
    y_m = start_y_m + fraction * (end_y_m - start_y_m);
    z_m = start_z_m + fraction * (end_z_m - start_z_m);
}

// A point on the in-domain span, for density and field lookups: the fraction
// is held inside the span and z inside the closed axial interval, so roundoff
// at a clipped exit never looks up a point a few ulps outside the mesh.
inline void RreaTransportPathSegment::PointAtInDomainFraction(
    amrex::Real fraction,
    amrex::Real& x_m,
    amrex::Real& y_m,
    amrex::Real& z_m) const noexcept
{
    fraction = std::max(
        in_domain_begin_fraction,
        std::min(in_domain_end_fraction, fraction));
    x_m = start_x_m + fraction * (end_x_m - start_x_m);
    y_m = start_y_m + fraction * (end_y_m - start_y_m);
    z_m = start_z_m + fraction * (end_z_m - start_z_m);
    z_m = std::max(domain_z_lo_m, std::min(domain_z_hi_m, z_m));
}

inline RreaTransportPathSegment ClipRzTransportPathCartesian(
    amrex::Real start_x_m, amrex::Real start_y_m, amrex::Real start_z_m,
    amrex::Real end_x_m, amrex::Real end_y_m, amrex::Real end_z_m,
    amrex::Real domain_r_lo_m, amrex::Real domain_r_hi_m,
    amrex::Real domain_z_lo_m, amrex::Real domain_z_hi_m)
{
    auto const finite = [](amrex::Real v) { return std::isfinite(static_cast<double>(v)); };
    if (!finite(start_x_m) || !finite(start_y_m) || !finite(start_z_m)
        || !finite(end_x_m) || !finite(end_y_m) || !finite(end_z_m)
        || !finite(domain_r_lo_m) || !finite(domain_r_hi_m)
        || !finite(domain_z_lo_m) || !finite(domain_z_hi_m)
        || domain_r_lo_m < amrex::Real(0.0)
        || !(domain_r_lo_m < domain_r_hi_m) || !(domain_z_lo_m < domain_z_hi_m)) {
        rrea::KineticFail("ClipRzTransportPath received invalid geometry or particle coordinates");
    }

    RreaTransportPathSegment result;
    result.domain_r_lo_m = domain_r_lo_m;
    result.domain_r_hi_m = domain_r_hi_m;
    result.domain_z_lo_m = domain_z_lo_m;
    result.domain_z_hi_m = domain_z_hi_m;
    result.start_x_m = start_x_m;
    result.start_y_m = start_y_m;
    result.start_z_m = start_z_m;
    result.end_x_m = end_x_m;
    result.end_y_m = end_y_m;
    result.end_z_m = end_z_m;
    amrex::Real const dx = end_x_m - start_x_m;
    amrex::Real const dy = end_y_m - start_y_m;
    amrex::Real const dz = end_z_m - start_z_m;
    result.full_length_m = std::sqrt(dx * dx + dy * dy + dz * dz);
    amrex::Real const start_r2 = start_x_m * start_x_m + start_y_m * start_y_m;
    amrex::Real const end_r2 = end_x_m * end_x_m + end_y_m * end_y_m;
    amrex::Real const r_hi2 = domain_r_hi_m * domain_r_hi_m;
    // Convexity fast path: with r_lo == 0 and both endpoints in the closed
    // cylinder, the chord stays inside with exit_fraction == 1.
    if (domain_r_lo_m == amrex::Real(0.0) && start_r2 <= r_hi2 && end_r2 <= r_hi2
        && start_z_m >= domain_z_lo_m && start_z_m <= domain_z_hi_m
        && end_z_m >= domain_z_lo_m && end_z_m <= domain_z_hi_m) {
        result.in_domain_end_fraction = amrex::Real(1.0);
        result.in_domain_length_m = result.full_length_m;
        return result;
    }

    amrex::Real const start_r_m = std::sqrt(start_r2);
    amrex::Real const scale = std::max(
        amrex::Real(1.0),
        std::max(domain_r_hi_m,
            std::max(std::abs(domain_z_lo_m), std::abs(domain_z_hi_m))));
    amrex::Real const tol = amrex::Real(64.0)
        * std::numeric_limits<amrex::Real>::epsilon() * scale;
    if (start_r_m < domain_r_lo_m - tol || start_r_m > domain_r_hi_m + tol
        || start_z_m < domain_z_lo_m - tol || start_z_m > domain_z_hi_m + tol) {
        rrea::KineticFail("RREA previous particle position is outside the physical RZ domain");
    }

    amrex::Real exit_fraction = amrex::Real(1.0);
    auto retain_positive_exit = [&exit_fraction](amrex::Real candidate) {
        if (candidate >= amrex::Real(0.0) && candidate < exit_fraction) {
            exit_fraction = candidate;
        }
    };
    if (dz > amrex::Real(0.0)) {
        retain_positive_exit((domain_z_hi_m - start_z_m) / dz);
    } else if (dz < amrex::Real(0.0)) {
        retain_positive_exit((domain_z_lo_m - start_z_m) / dz);
    }

    amrex::Real const a = dx * dx + dy * dy;
    if (a > amrex::Real(0.0)) {
        amrex::Real const b = amrex::Real(2.0) * (start_x_m * dx + start_y_m * dy);
        // Classify each root (f = 0 included: a start on the wall) from
        // d(r^2)/df = 2 a f + b.  r^2 is convex in f, so the outer cylinder is
        // left iff the derivative is >= 0 there (a tangency lies outside) and
        // an inner cylinder iff < 0 (a grazing tangency stays in the domain).
        auto retain_cylinder_exit = [&](amrex::Real radius_m, bool outer) {
            amrex::Real const c = start_r2 - radius_m * radius_m;
            amrex::Real const discriminant = b * b - amrex::Real(4.0) * a * c;
            if (discriminant < amrex::Real(0.0)) {
                return;
            }
            amrex::Real const root = std::sqrt(std::max(discriminant, amrex::Real(0.0)));
            amrex::Real const inv_2a = amrex::Real(0.5) / a;
            amrex::Real const roots[2] = {
                (-b - root) * inv_2a,
                (-b + root) * inv_2a};
            for (amrex::Real candidate : roots) {
                if (candidate < amrex::Real(0.0) || candidate > amrex::Real(1.0)) {
                    continue;
                }
                amrex::Real const radial_derivative =
                    amrex::Real(2.0) * a * candidate + b;
                bool const leaves = outer
                    ? radial_derivative >= amrex::Real(0.0)
                    : radial_derivative < amrex::Real(0.0);
                if (leaves) {
                    retain_positive_exit(candidate);
                }
            }
        };
        retain_cylinder_exit(domain_r_hi_m, /*outer=*/true);
        if (domain_r_lo_m > amrex::Real(0.0)) {
            retain_cylinder_exit(domain_r_lo_m, /*outer=*/false);
        }
    }

    result.in_domain_end_fraction = std::max(
        amrex::Real(0.0), std::min(amrex::Real(1.0), exit_fraction));
    result.in_domain_length_m = result.full_length_m
        * (result.in_domain_end_fraction - result.in_domain_begin_fraction);
    result.exits_domain = result.in_domain_end_fraction
        < amrex::Real(1.0) - amrex::Real(64.0)
            * std::numeric_limits<amrex::Real>::epsilon();

    return result;
}

inline RreaTransportPathSegment ClipRzTransportPath(
    amrex::Real start_r_m, amrex::Real start_theta, amrex::Real start_z_m,
    amrex::Real end_r_m, amrex::Real end_theta, amrex::Real end_z_m,
    amrex::Real domain_r_lo_m, amrex::Real domain_r_hi_m,
    amrex::Real domain_z_lo_m, amrex::Real domain_z_hi_m)
{
    if (!std::isfinite(static_cast<double>(start_r_m)) || !std::isfinite(static_cast<double>(start_theta))
        || !std::isfinite(static_cast<double>(end_r_m)) || !std::isfinite(static_cast<double>(end_theta))
        || start_r_m < amrex::Real(0.0) || end_r_m < amrex::Real(0.0)) {
        rrea::KineticFail("ClipRzTransportPath received invalid geometry or particle coordinates");
    }
    return ClipRzTransportPathCartesian(
        start_r_m * std::cos(start_theta), start_r_m * std::sin(start_theta), start_z_m,
        end_r_m * std::cos(end_theta), end_r_m * std::sin(end_theta), end_z_m,
        domain_r_lo_m, domain_r_hi_m, domain_z_lo_m, domain_z_hi_m);
}

}  // namespace rrea

#endif
