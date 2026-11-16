#include "RreaEventYields.H"
#include "rrea/RreaGpuSmoke.H"
#include "rrea/RreaInteractionTables.H"

#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

// The engine's own rates for the cosmic-ray source balance
// (scripts/rrea_parma_source.py) on the energy grid read from stdin: the
// realised continuous drag on the nodes (eV/m) and, per grid interval, the
// discrete rate and the event yields of RreaEventYieldsAbove, every interval
// under each threshold node in turn.
int main(int argc, char** argv)
{
    rrea::smoke::GpuSession gpu_runtime;
    try {
        if (argc != 2) {
            std::cerr << "usage: rrea_interaction_table_probe "
                         "<transport_physics.json> < energies_eV\n";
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
        // 20000 final states per channel: 0.7% on a yield of half the rate.
        int const samples = 20000;
        char const* const names[] = {"electron", "positron", "photon"};
        std::cout << std::setprecision(17);
        for (int p = 0; p < 2; ++p) {
            for (amrex::Real const energy_eV : energies_eV) {
                std::cout << "continuous_drag_eV_per_m_" << names[p] << "="
                          << view.ChargedRealizedDrag(p == 1, energy_eV, 1.0) << "\n";
            }
        }
        for (int p = 0; p < 3; ++p) {
            std::vector<amrex::Real> discrete(intervals);
            std::vector<std::array<std::vector<amrex::Real>, 3>> above(intervals);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
            for (long i = 0; i < intervals; ++i) {
                discrete[i] = rrea::warpx::RreaEventYieldsAbove(
                    view, static_cast<rrea::warpx::RreaSecondarySpecies>(p),
                    energies_eV[i], energies_eV[i + 1], energies_eV, samples, above[i]);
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
