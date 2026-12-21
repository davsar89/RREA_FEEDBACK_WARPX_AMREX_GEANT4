#include "RreaEventYields.H"
#include "rrea/RreaGpuSmoke.H"
#include "rrea/RreaInteractionTables.H"

#include <cstdlib>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

// The engine's own rates on the energy grid read from stdin, at the tables'
// reference density: the realised continuous drag on the nodes (eV/m) and,
// per grid interval, the discrete rate and the event yields of
// RreaEventYieldsAbove, every interval under each threshold node in turn, for
// the cosmic-ray source balance (scripts/rrea_parma_source.py); and the
// electron ensemble drag on the nodes (eV/m), which the quiz plots.
int main(int argc, char** argv)
{
    rrea::smoke::GpuSession gpu_runtime;
    try {
        if (argc != 2 && argc != 4) {
            std::cerr << "usage: rrea_interaction_table_probe "
                         "<transport_physics.json> [samples seed] < energies_eV\n"
                         "(samples 0: the node drags only)\n";
            return EXIT_FAILURE;
        }
        rrea::RreaInteractionTables tables;
        tables.Load(argv[1]);
        auto const& view = tables.View();
        std::vector<amrex::Real> energies_eV;
        for (amrex::Real energy_eV = 0.0; std::cin >> energy_eV;) {
            energies_eV.push_back(energy_eV);
        }
        long const n = static_cast<long>(energies_eV.size()), intervals = n - 1;
        if (n < 2) throw std::invalid_argument("at least two energy edges required");
        auto thresholds = energies_eV;
        for (long i = 0; i < n; ++i) {
            auto const e = energies_eV[i];
            if (!std::isfinite(e) || e <= 0.0 || (i && e < energies_eV[i - 1]))
                throw std::invalid_argument("energy edges must be finite, positive and ordered");
            if (i && e == energies_eV[i - 1]) {
                if (e != rrea::me_c2_eV || (i > 1 && e == energies_eV[i - 2]))
                    throw std::invalid_argument("only the two 511 keV line edges may coincide");
                // The zero-width parent interval is monoenergetic. Its second
                // threshold excludes the atom, without inventing a finite width.
                thresholds[i] = std::nextafter(e, std::numeric_limits<amrex::Real>::infinity());
            }
        }
        // Sampling uncertainty of K must be checked separately from energy resolution.
        int samples = 20000;
        std::uint64_t seed = 0U;
        if (argc == 4) {
            std::size_t end;
            samples = std::stoi(argv[2], &end);
            if (samples < 0 || end != std::string(argv[2]).size())
                throw std::invalid_argument("samples must be a nonnegative integer");
            seed = std::stoull(argv[3], &end);
            if (argv[3][0] == '-' || end != std::string(argv[3]).size())
                throw std::invalid_argument("seed must be a nonnegative integer");
        }
        char const* const names[] = {"electron", "positron", "photon"};
        std::cout << std::setprecision(17);
        for (int p = 0; p < 2; ++p) {
            for (amrex::Real const energy_eV : energies_eV) {
                std::cout << "continuous_drag_eV_per_m_" << names[p] << "="
                          << view.ChargedRealizedDrag(p == 1, energy_eV, 1.0) << "\n";
            }
        }
        for (amrex::Real const energy_eV : energies_eV) {
            std::cout << "ensemble_drag_eV_per_m_electron="
                      << view.ElectronEnsembleDrag(energy_eV, 1.0) << "\n";
        }
        for (int p = 0; samples > 0 && p < 3; ++p) {
            std::vector<amrex::Real> discrete(intervals);
            std::vector<std::array<std::vector<amrex::Real>, 3>> above(intervals);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
            for (long i = 0; i < intervals; ++i) {
                discrete[i] = rrea::warpx::RreaEventYieldsAbove(
                    view, static_cast<rrea::warpx::RreaSecondarySpecies>(p),
                    energies_eV[i], energies_eV[i + 1], thresholds, samples, above[i], seed);
            }
            for (amrex::Real const rate : discrete) {
                std::cout << "discrete_per_m_" << names[p] << "=" << rate << "\n";
            }
            for (int s = 0; s < 3; ++s) {  // each threshold node, then each interval
                for (long j = 0; j < n; ++j) {
                    for (long i = 0; i < intervals; ++i) {
                        std::cout << "yield_above_per_m_" << names[p] << "_" << names[s] << "="
                                  << above[i][s][j] << "\n";
                    }
                }
            }
        }
    } catch (std::exception const& exc) {
        std::cerr << "rrea_interaction_table_probe failed: " << exc.what() << "\n";
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
