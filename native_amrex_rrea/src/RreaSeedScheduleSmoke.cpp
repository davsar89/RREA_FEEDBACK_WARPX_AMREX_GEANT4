#include "rrea/RreaSeedSchedule.H"
#include "rrea/RreaSmokeRequire.H"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

std::string const header =
    "case_id,macro_index,time_s,x_m,y_m,z_m,kinetic_energy_eV,"
    "ux,uy,uz,weight_real_electrons\n";

std::string row(
    int macro_index,
    std::string const& time_s,
    std::string const& x_m,
    std::string const& y_m,
    std::string const& z_m,
    std::string const& energy_eV,
    std::string const& ux,
    std::string const& uy,
    std::string const& uz,
    std::string const& weight)
{
    std::ostringstream output;
    output << "case," << macro_index << ',' << time_s << ',' << x_m << ','
           << y_m << ',' << z_m << ',' << energy_eV << ','
           << ux << ',' << uy << ',' << uz << ',' << weight << '\n';
    return output.str();
}

void write_file(std::filesystem::path const& path, std::string const& body)
{
    std::ofstream output(path, std::ios::binary | std::ios::trunc);
    output << header << body;
    if (!output) {
        throw std::runtime_error("could not write seed-schedule smoke fixture");
    }
}

void validate(std::filesystem::path const& path)
{
    rrea::RreaSeedSchedule schedule;
    schedule.Load(path.string(), "case");
    schedule.ValidateProduction(1.0e3, 1.0e10, 0.0, 10.0, -5.0, 5.0);
}

void require_invalid(
    std::filesystem::path const& path,
    std::string const& body,
    char const* label)
{
    write_file(path, body);
    try {
        validate(path);
    } catch (std::exception const&) {
        return;
    }
    throw std::runtime_error(std::string("invalid schedule was accepted: ") + label);
}

std::string number(double value)
{
    std::ostringstream output;
    output << std::setprecision(17) << value;
    return output.str();
}

using rrea::smoke::require;

// Proper-velocity conversion.  Independent references:
//  (1) EXACT hand-derivable pin: E = rest/4 gives gamma = 1.25 exactly
//      (rest/4 and its ratio are exact in binary FP), gamma^2 - 1 =
//      0.5625 = 9/16, sqrt = 0.75 exact, so u == 0.75 * c BIT-FOR-BIT.
//  (2) Closure through the INVERSE identity E = rest * q * (q / (gamma + 1))
//      with gamma = hypot(1, q) -- different algebra, so a transcription
//      error breaks the round trip.
void exercise_proper_velocity_conversion()
{
    using rrea::RreaElectronProperVelocityFromKineticEv;
    constexpr double rest_eV = rrea::me_c2_eV;
    constexpr double c = rrea::c_m_per_s;
    require(
        RreaElectronProperVelocityFromKineticEv(rest_eV / 4.0) == 0.75 * c,
        "u(rest/4) must be exactly 3c/4");
    for (double e_eV : {1.0e3, 5.11e5, 1.0e6, 1.0e7, 1.0e9}) {
        double const u = RreaElectronProperVelocityFromKineticEv(e_eV);
        double const q = u / c;
        double const gamma = std::hypot(1.0, q);
        double const e_back = rest_eV * q * (q / (gamma + 1.0));
        // The production forward uses the ill-conditioned gamma^2 - 1
        // form, whose cancellation error is ~eps * gamma^2 relative to
        // gamma^2 - 1, i.e. an ABSOLUTE energy error ~eps * (E + rest)
        // -- at 1 keV that alone is ~250 eps of E.  Bound with the
        // correct error model rather than a relative fudge; a wrong sign
        // or a dropped -1 is off by ~rest and still fails by 10^9 x.
        require(
            std::abs(e_back - e_eV)
                <= 64.0 * std::numeric_limits<double>::epsilon()
                    * (e_eV + rest_eV),
            "proper velocity does not close through the inverse");
    }
    require(RreaElectronProperVelocityFromKineticEv(0.0) == 0.0
            && RreaElectronProperVelocityFromKineticEv(-5.0) == 0.0,
        "nonpositive energy must map to zero proper velocity");
}

// Momentum along a direction of any magnitude: u(K) for a charged particle,
// E in eV for a photon; a zero direction means +z.
void exercise_momentum_along()
{
    using rrea::RreaMomentumAlong;
    double const u_1mev =
        rrea::RreaElectronProperVelocityFromKineticEv(1.0e6);
    for (double const scale : {1.0, 1.0e7}) {
        auto const charged = RreaMomentumAlong(
            3.0 * scale, 0.0, 4.0 * scale, 1.0e6, false);
        require(std::abs(charged.ux / u_1mev - 0.6) <= 1.0e-14 && charged.uy == 0.0
                    && std::abs(charged.uz / u_1mev - 0.8) <= 1.0e-14,
            "a charged particle must carry u(K) along its direction");
        auto const photon = RreaMomentumAlong(
            3.0 * scale, 0.0, -4.0 * scale, 2.0e6, true);
        require(std::abs(photon.ux - 1.2e6) <= 1.0e-9 && photon.uy == 0.0
                    && std::abs(photon.uz + 1.6e6) <= 1.0e-9,
            "a photon must carry its energy along its direction");
    }
    require(RreaMomentumAlong(0.0, 0.0, 0.0, 1.0e6, false).uz == u_1mev
            && RreaMomentumAlong(0.0, 0.0, 0.0, 2.0e6, true).uz == 2.0e6,
        "a zero direction must mean +z");
    require(RreaMomentumAlong(0.0, 0.0, 1.0, 0.0, false).uz == 0.0,
        "a charged particle without kinetic energy is at rest");
}

// Window classifier boundaries: begin-inclusive, end-exclusive.
void exercise_seed_event_window()
{
    using rrea::RreaSeedEventWindowClass;
    using rrea::RreaSeedWindowClass;
    double const t = 5.0e-6;
    double const dt = 2.5e-9;
    require(RreaSeedEventWindowClass(t - 1.0e-12, t, t + dt)
            == RreaSeedWindowClass::SkipStale,
        "event before the window must be stale");
    require(RreaSeedEventWindowClass(t, t, t + dt)
            == RreaSeedWindowClass::Inject,
        "event exactly at window begin must inject");
    require(RreaSeedEventWindowClass(t + dt, t, t + dt)
            == RreaSeedWindowClass::BeyondWindow,
        "event exactly at window end belongs to the NEXT step");
    require(RreaSeedEventWindowClass(
                std::nextafter(t + dt, t), t, t + dt)
            == RreaSeedWindowClass::Inject,
        "event just inside the window end must inject");
}

}  // namespace

int main()
{
    try {
        exercise_proper_velocity_conversion();
        exercise_momentum_along();
        exercise_seed_event_window();
        auto const path = std::filesystem::temp_directory_path()
            / "rrea_seed_schedule_smoke.csv";
        write_file(
            path,
            row(0, "0", "1", "0", "0", "1000", "0", "0", "1", "1")
            + row(1, "1", "2", "0", "1", "10000000000", "0", "0", "1", "2")
            // Off-axis position with a full 3-D downward direction -- the
            // general continuous-source row shape (PARMA cosmic seeds).
            + row(3, "3", "3", "4", "1", "2500000",
                  "0.3", "-0.4", "-0.866", "4"));
        validate(path);

        auto const base = row(
            0, "0", "1", "0", "0", "1000", "0", "0", "1", "1");
        require_invalid(
            path,
            row(0, "0", "1", "0", "0",
                number(std::nextafter(1.0e3, 0.0)), "0", "0", "1", "1"),
            "below minimum energy");
        require_invalid(
            path,
            row(0, "0", "1", "0", "0",
                number(std::nextafter(1.0e10, INFINITY)), "0", "0", "1", "1"),
            "above maximum energy");
        require_invalid(
            path,
            row(0, "0", "1", "0", "0", "nan", "0", "0", "1", "1"),
            "NaN energy");
        require_invalid(
            path,
            row(0, "0", "1", "0", "0", "1000eV", "0", "0", "1", "1"),
            "trailing text in a numeric cell");
        require_invalid(
            path,
            row(0, "-1", "1", "0", "0", "1000", "0", "0", "1", "1"),
            "negative time");
        require_invalid(
            path,
            row(0, "0", "1", "0", "0", "1000", "0", "0", "1", "0"),
            "zero weight");
        require_invalid(
            path,
            row(-1, "0", "1", "0", "0", "1000", "0", "0", "1", "1"),
            "negative macro index");
        require_invalid(path, base + base, "duplicate macro index");
        require_invalid(
            path,
            row(0, "0", "10", "0", "0", "1000", "0", "0", "1", "1"),
            "position on high boundary");
        require_invalid(
            path,
            row(0, "0", "1", "0", "0", "1000", "0", "0", "0", "1"),
            "zero direction");

        // species_id column: absent (all fixtures above) pins the electron
        // default; present it must be 1, 2 or 3 -- positron and photon rows
        // (PARMA cosmic seeds) load and validate through the same primitives.
        auto const write_species_file = [&](std::string const& body) {
            std::ofstream output(path, std::ios::binary | std::ios::trunc);
            output << "case_id,macro_index,time_s,x_m,y_m,z_m,"
                      "kinetic_energy_eV,ux,uy,uz,weight_real_electrons,"
                      "species_id\n"
                   << body;
            if (!output) {
                throw std::runtime_error(
                    "could not write seed-schedule species fixture");
            }
        };
        write_species_file(
            "case,0,0,1,0,0,1000,0,0,1,1,1\n"
            "case,1,1,3,4,1,2500000,0.3,-0.4,-0.866,4,2\n"
            "case,2,1,3,4,1,2500000,0.3,-0.4,-0.866,4,3\n");
        validate(path);
        rrea::RreaSeedSchedule seeds;
        seeds.Load(path.string(), "case");
        require(seeds.MatchesInjection(0,0,0) && seeds.MatchesInjection(1,1,1)
                && seeds.MatchesInjection(3,9,2), "valid restart seed prefix rejected");
        require(!seeds.MatchesInjection(0,0,1) && !seeds.MatchesInjection(3,9,1)
                && !seeds.MatchesInjection(3,8,2) && !seeds.MatchesInjection(4,9,2),
                "inconsistent restart time, weight or cursor accepted");
        write_species_file("case,0,0,1,0,0,1000,0,0,1,1,4\n");
        rrea::smoke::require_throws(
            [&]() { validate(path); }, "species_id=4 must be rejected");

        std::filesystem::remove(path);
        std::cout << "PASS: schema-6 retained seed schedule validation\n";
        return 0;
    } catch (std::exception const& error) {
        std::cerr << "FAILED: " << error.what() << '\n';
        return 1;
    }
}
