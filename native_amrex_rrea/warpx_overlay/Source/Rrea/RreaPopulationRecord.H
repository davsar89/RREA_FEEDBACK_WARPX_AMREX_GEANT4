#ifndef RREA_POPULATION_RECORD_H
#define RREA_POPULATION_RECORD_H
#include "rrea/RreaCicConservingResample.H"
#include "rrea/RreaConstants.H"
#include <cmath>
namespace rrea::warpx {
// Thinning group, order and the two conserved fractions of one macroparticle:
// the CIC cell support for charged species, a stratum for photons.
struct PopulationRecordBuilder {
    double plo[2]{},dx[2]{};
    int small[2]{};
    int rank=0;
    bool photon=false;
    static constexpr int kPhotonBlockCells = 128;
    // Bits of v < 256 moved to the even positions (one half of a Morton index).
    RREA_HOST_DEVICE static int Spread(int v) noexcept {
        v = (v | (v << 4)) & 0x0F0F;
        v = (v | (v << 2)) & 0x3333;
        return (v | (v << 1)) & 0x5555;
    }
    // Thinning-block order: signs of uz and ur (the TM-RZ current components),
    // then |u| to 16 mantissa bits, so a block exchanges weight between similar momenta.
    RREA_HOST_DEVICE static int PhaseBin(double ux, double uy, double uz, double theta) noexcept {
        double const ur = ux * std::cos(theta) + uy * std::sin(theta);
        double const magnitude = std::sqrt(ux * ux + uy * uy + uz * uz);
        int exponent = magnitude > 0.0 && std::isfinite(magnitude)
            ? std::ilogb(magnitude) : -1024;
        exponent = rrea::kinetic::max(-1024, rrea::kinetic::min(1023, exponent));
        int const mantissa = exponent > -1024
            ? static_cast<int>((std::scalbn(magnitude, -exponent) - 1.0) * 65536.0) : 0;
        return (((uz >= 0.0 ? 2 : 0) + (ur >= 0.0 ? 1 : 0)) << 27)
            + ((exponent + 1024) << 16) + mantissa;
    }
    RREA_HOST_DEVICE rrea::RreaGlobalCicParticle operator()(double r, double z, double ux, double uy, double uz,
                      double theta, double weight, bool candidate,
                      std::uint64_t high, std::uint64_t low) const noexcept {
        // Live particles lie inside the domain, so the support index fits.
        if (!std::isfinite(r) || !std::isfinite(z)) {
            rrea::KineticFail("adaptive_resample_v1 found an invalid global CIC support");
        }
        rrea::RreaGlobalCicParticle result;
        result.source_rank = rank;
        result.stable_id = low;
        result.weight = weight;
        result.candidate = candidate;
        result.stable_id_high = high;
        if (photon) {
            // A photon deposits nothing on the grid, so its group is a stratum:
            // a block of kPhotonBlockCells^2 cells, the sign of uz and the binade
            // of E = |u|.  The fractions are E inside its binade (linear in E)
            // and |uz|/E, so the kernel keeps photon number, energy and their
            // vertical fluxes exact; the Morton cell index orders a stratum, so
            // a block of five tends to exchange weight between nearby photons.
            // Ceiling: a stratum keeps about as many macros as the rank of its
            // constraints (up to four).  If the photon floor column nears the
            // target, the strata are too fine for the population.
            double const energy = std::sqrt(ux * ux + uy * uy + uz * uz);
            if (!(energy > 0.0) || !std::isfinite(energy)) {
                rrea::KineticFail("adaptive_resample_v1 found an invalid photon energy");
            }
            int const binade = std::ilogb(energy);
            int const cell_r = rrea::kinetic::max(0, static_cast<int>(std::floor((r - plo[0]) / dx[0])));
            int const cell_z = rrea::kinetic::max(0, static_cast<int>(std::floor((z - plo[1]) / dx[1])));
            result.support_r = 2 * (cell_r / kPhotonBlockCells) + (uz >= 0.0 ? 1 : 0);
            result.support_z = 4096 * (cell_z / kPhotonBlockCells) + binade + 1100;
            result.phase = Spread(cell_r % kPhotonBlockCells)
                | (Spread(cell_z % kPhotonBlockCells) << 1);
            result.fraction_r = std::scalbn(energy, -binade) - 1.0;
            result.fraction_z = rrea::kinetic::min(1.0, std::abs(uz) / energy);
            return result;
        }
        auto const cr = rrea::cic_axis(r, plo[0], dx[0], small[0]);
        auto const cz = rrea::cic_axis(z, plo[1], dx[1], small[1]);
        result.support_r = cr.lo;
        result.support_z = cz.lo;
        result.phase = PhaseBin(ux, uy, uz, theta);
        result.fraction_r = cr.frac;
        result.fraction_z = cz.frac;
        return result;
    }
};
} // namespace rrea::warpx
#endif
