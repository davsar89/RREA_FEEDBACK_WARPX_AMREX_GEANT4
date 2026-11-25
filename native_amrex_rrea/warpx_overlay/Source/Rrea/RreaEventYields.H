#ifndef RREA_EVENT_YIELDS_H
#define RREA_EVENT_YIELDS_H

// Yield of the engine's discrete events, for the cosmic-ray source balance
// (scripts/rrea_parma_source.py):
//
//   K_{p->s}(>=T; E') = sum_c Sigma_c(E') <n_s(>=T)>_c    [1/m, reference density]
//
// the particles of species s that the events of one primary p of energy E'
// leave at or above energy T, per metre of its path, a surviving primary
// included.  c runs over the engine's discrete channels of p at their own
// rates, and <n_s> is the mean over `samples` final states built by the
// engine's own final-state functions, so no cross section or kinematics is
// written a second time.  Most events move a primary by far less than an
// energy-grid interval, so the primary energies are spread evenly over
// [energy_lo_eV, energy_hi_eV].  Thresholds ascend; products below the lowest
// are not counted, except that a positron left there annihilates at rest into
// two m c^2 photons.  Pinned by rrea_scattering_sampler_smoke.

#include "RreaChargedFinalStates.H"
#include "RreaPhotonFinalStates.H"

#include <algorithm>
#include <array>
#include <vector>

namespace rrea::warpx {

// Fills above_per_m[s][j] with the mean of K_{p->s}(>=thresholds_eV[j]; E') over
// E' in [energy_lo_eV, energy_hi_eV], indexed by RreaSecondarySpecies, and
// returns the mean of sum_c Sigma_c.
inline amrex::Real RreaEventYieldsAbove(
    rrea::RreaInteractionTablesView const& tables,
    RreaSecondarySpecies primary,
    amrex::Real energy_lo_eV,
    amrex::Real energy_hi_eV,
    std::vector<amrex::Real> const& thresholds_eV,
    int samples,
    std::array<std::vector<amrex::Real>, 3>& above_per_m,
    std::uint64_t seed = 0U)
{
    using Species = RreaSecondarySpecies;
    amrex::Real const floor_eV = thresholds_eV.front();
    amrex::Real const hard_eV = tables.HardMollerSecondaryThresholdEv();
    amrex::Real const photon_cutoff_eV = tables.BremsAbsoluteCutoffEv();
    bool const positron = primary == Species::Positron;
    for (auto& column : above_per_m) {
        column.assign(thresholds_eV.size(), amrex::Real(0.0));
    }
    amrex::Real per_sample = amrex::Real(0.0), total = amrex::Real(0.0);
    auto add = [&](Species species, amrex::Real product_eV) {
        amrex::Real count = per_sample;
        if (species == Species::Positron && product_eV < floor_eV) {
            species = Species::Photon;
            product_eV = amrex::Real(rrea::me_c2_eV);
            count *= amrex::Real(2.0);
        }
        auto const below = std::upper_bound(
            thresholds_eV.begin(), thresholds_eV.end(), product_eV) - thresholds_eV.begin();
        if (below > 0) {
            above_per_m[static_cast<std::size_t>(species)][below - 1] += count;
        }
    };
    RreaInteractionSite const site{};
    auto local = [](amrex::Real) {};
    for (std::uint64_t channel = 0; channel < (primary == Species::Photon ? 1U : 3U); ++channel) {
        for (int i = 0; i < samples; ++i) {
            amrex::Real const energy_eV = energy_lo_eV
                + (energy_hi_eV - energy_lo_eV) * (i + amrex::Real(0.5)) / samples;
            per_sample = (primary == Species::Photon
                ? amrex::Real(1.0) / tables.PhotonFeedbackMeanFreePath(energy_eV, amrex::Real(1.0))
                : RreaChargedChannelStpRate(tables, positron, hard_eV, photon_cutoff_eV,
                                            static_cast<int>(channel), energy_eV)) / samples;
            total += per_sample;
            if (!(per_sample > amrex::Real(0.0))) {
                continue;
            }
            TransportSideEffects fx(floor_eV);
            fx.SetParentContext(static_cast<std::uint64_t>(i), primary);
            auto key = [&](RreaRngChannel draw) {
                return RreaRngKey{0x59494C44U, static_cast<std::uint64_t>(i), seed, channel,
                                  static_cast<std::uint64_t>(draw)};
            };
            amrex::Real after_eV = energy_eV, dx = 0.0, dy = 0.0, dz = 1.0;
            bool survives = true;
            if (primary == Species::Photon) {
                auto const process = tables.SamplePhotonChannel(
                    energy_eV, RreaRng::Uniform01(key(RreaRngChannel::PhotonChannel)));
                if (process == RreaPhotonChannel::Compton) {
                    survives = RreaApplyComptonFinalState(
                        fx, tables, key, local, site, amrex::Real(1.0), floor_eV,
                        photon_cutoff_eV, after_eV, dx, dy, dz);
                } else if (process == RreaPhotonChannel::Photoelectric) {
                    survives = false;
                    RreaApplyPhotoelectricFinalState(
                        fx, tables, key, local, site, amrex::Real(1.0), floor_eV,
                        energy_eV, dx, dy, dz);
                } else {
                    survives = false;
                    RreaApplyPairFinalState(
                        fx, tables, key, local,
                        [&](amrex::Real, amrex::Real, amrex::Real, amrex::Real stopped_eV) {
                            add(Species::Positron, stopped_eV);
                        },
                        site, amrex::Real(1.0), floor_eV, energy_eV, process, dx, dy, dz);
                }
            } else if (channel == 2) {
                // In-flight annihilation (RreaKineticStep's spawn_positron_annihilation).
                survives = false;
                auto const two = tables.SamplePositronAnnihilationFinalState(
                    energy_eV,
                    RreaRng::Uniform01(key(RreaRngChannel::PositronAnnihilationPolar)),
                    amrex::Real(0.0));
                add(Species::Photon, two.photon1_energy_eV);
                add(Species::Photon, two.photon2_energy_eV);
            } else if (channel == 1) {
                RreaApplyBremsFinalState(
                    fx, tables, key, local, site, amrex::Real(1.0),
                    positron ? amrex::Real(1.0) : amrex::Real(-1.0), photon_cutoff_eV,
                    after_eV, dx, dy, dz);
            } else if (positron) {
                RreaApplyBhabhaFinalState(
                    fx, tables, key, site, amrex::Real(1.0), hard_eV, after_eV, dx, dy, dz);
            } else {
                RreaApplyHardMollerFinalState(
                    fx, tables, key, site, amrex::Real(1.0), hard_eV, after_eV, dx, dy, dz);
            }
            if (survives) {
                add(primary, after_eV);
            }
            for (auto const& group : fx.groups) {
                for (auto const& product : group.particles) {
                    add(product.species, product.kinetic_or_photon_energy_eV);
                }
            }
        }
    }
    for (auto& column : above_per_m) {
        for (std::size_t j = column.size() - 1; j-- > 0;) {
            column[j] += column[j + 1];
        }
    }
    return total;
}

}  // namespace rrea::warpx

#endif
