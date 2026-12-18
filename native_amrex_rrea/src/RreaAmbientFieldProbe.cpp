#include "rrea/RreaChargePockets.H"

#include <cstdio>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <string>
#include <vector>

// The engine's charge-pocket ambient for the driver's planning and audit
// (scripts/rrea_profiled_atmosphere.py): argv holds the (charge C, altitude m
// MSL, sigma m) triples of rrea.charge_pockets; stdin holds (r m, altitude m
// MSL) points; each output line is phi (V), Er and Ez (V/m) there.
int main(int argc, char** argv)
{
    try {
        std::vector<double> triples;
        for (int arg = 1; arg < argc; ++arg) {
            std::size_t used = 0;
            triples.push_back(std::stod(argv[arg], &used));
            if (used != std::string(argv[arg]).size()) {
                throw std::invalid_argument(std::string("not a number: ") + argv[arg]);
            }
        }
        auto const pockets = rrea::ChargePocketsFromTriples(triples, 0.0);
        int const count = static_cast<int>(pockets.size());
        for (double r = 0.0, z = 0.0; std::cin >> r >> z;) {
            auto const field = rrea::GaussianPocketField(r, z, pockets.data(), count);
            std::printf("%.17g %.17g %.17g\n", field.phi_v, field.er_v_per_m, field.ez_v_per_m);
        }
        if (!std::cin.eof()) { throw std::invalid_argument("malformed (r, z) point on stdin"); }
    } catch (std::exception const& error) {
        std::cerr << "rrea_ambient_field_probe: " << error.what()
                  << "\nusage: rrea_ambient_field_probe q alt sigma [q alt sigma ...] < r_z_points\n";
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
