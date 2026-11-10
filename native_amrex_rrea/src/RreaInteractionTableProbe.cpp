#include "rrea/RreaGpuSmoke.H"
#include "rrea/RreaInteractionTables.H"

#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

// The engine's own rates for the PARMA birth-rate source
// (scripts/rrea_parma_source.py), at the tables' reference density on the
// energy grid read from stdin: the ensemble electron drag S (eV/m), the
// in-flight annihilation inverse length (1/m), and Sigma(>T; E') (1/m) for
// hard Moller, then hard Bhabha, with every primary E' of the grid under each
// secondary threshold T of the grid in turn.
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
        std::vector<double> energies_eV;
        for (double energy_eV = 0.0; std::cin >> energy_eV;) {
            energies_eV.push_back(energy_eV);
        }
        std::cout << std::setprecision(17);
        for (double const energy_eV : energies_eV) {
            std::cout << "drag_eV_per_m=" << view.ElectronEnsembleDrag(energy_eV, 1.0, true)
                      << "\nannihilation_per_m=" << view.Require(
                             rrea::RreaTable::PositronAnnihilationInverseLength)
                             .Interpolate(energy_eV) << "\n";
        }
        for (bool const positron : {false, true}) {
            for (double const secondary_eV : energies_eV) {
                for (double const primary_eV : energies_eV) {
                    std::cout << (positron ? "bhabha_above_per_m=" : "moller_above_per_m=")
                              << view.HardKnockOnInverseLengthAbove(
                                     positron, primary_eV, secondary_eV) << "\n";
                }
            }
        }
    } catch (std::exception const& exc) {
        std::cerr << "rrea_interaction_table_probe failed: " << exc.what() << "\n";
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
