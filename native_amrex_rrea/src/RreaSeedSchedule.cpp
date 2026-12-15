#include "rrea/RreaSeedSchedule.H"
#include "rrea/RreaCsvTextUtil.H"

#include <AMReX_BLassert.H>

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <fstream>
#include <cmath>
#include <iomanip>
#include <limits>
#include <iterator>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace rrea {

namespace {

using rrea::csv_text::split_csv_line;
using rrea::csv_text::trim;

using rrea::csv_text::parse_number;

std::string require_cell(
    amrex::Vector<std::string> const& row,
    std::map<std::string, int> const& columns,
    char const* name)
{
    auto const it = columns.find(name);
    if (it == columns.end()) {
        throw std::runtime_error(std::string("Missing seed schedule column: ") + name);
    }
    int const index = it->second;
    if (index < 0 || static_cast<std::size_t>(index) >= row.size()) {
        return {};
    }
    return row[static_cast<std::size_t>(index)];
}

std::string optional_cell(
    amrex::Vector<std::string> const& row,
    std::map<std::string, int> const& columns,
    char const* name)
{
    auto const it = columns.find(name);
    if (it == columns.end()) {
        return {};
    }
    int const index = it->second;
    if (index < 0 || static_cast<std::size_t>(index) >= row.size()) {
        return {};
    }
    return row[static_cast<std::size_t>(index)];
}

}  // namespace

void RreaSeedSchedule::Load(std::string const& path, std::string const& case_id)
{
    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error("Could not open RREA seed schedule: " + path);
    }

    std::string header_line;
    if (!std::getline(input, header_line)) {
        throw std::runtime_error("Empty RREA seed schedule: " + path);
    }
    auto const columns = rrea::csv_text::column_indices(header_line, "seed schedule");

    amrex::Vector<RreaSeedEvent> events;
    std::string line;
    int line_number = 1;
    while (std::getline(input, line)) {
        ++line_number;
        if (trim(line).empty()) {
            continue;
        }
        auto const row = split_csv_line(line);
        RreaSeedEvent event;
        auto const row_case = require_cell(row, columns, "case_id");
        if (!case_id.empty() && row_case != case_id) {
            continue;
        }
        std::string const macro = optional_cell(row, columns, "macro_index");
        event.macro_index = macro.empty() ? line_number : parse_number<int>(macro, "macro_index");
        std::string const species = optional_cell(row, columns, "species_id");
        event.species_id = species.empty()
            ? RreaSeedSpeciesElectron
            : parse_number<int>(species, "species_id");
        // Checked for every schedule: the injection indexes by species.
        if (event.species_id < RreaSeedSpeciesElectron
            || event.species_id > RreaSeedSpeciesPhoton) {
            throw std::runtime_error(
                "RREA seed species_id must be 1 (electron), 2 (positron) or 3 (photon)");
        }
        event.time_s = parse_number<amrex::Real>(
            require_cell(row, columns, "time_s"),
            "time_s");
        event.x_m = parse_number<amrex::Real>(require_cell(row, columns, "x_m"), "x_m");
        event.y_m = parse_number<amrex::Real>(require_cell(row, columns, "y_m"), "y_m");
        event.z_m = parse_number<amrex::Real>(require_cell(row, columns, "z_m"), "z_m");
        event.kinetic_energy_eV = parse_number<amrex::Real>(
            require_cell(row, columns, "kinetic_energy_eV"),
            "kinetic_energy_eV");
        event.ux = parse_number<amrex::Real>(require_cell(row, columns, "ux"), "ux");
        event.uy = parse_number<amrex::Real>(require_cell(row, columns, "uy"), "uy");
        event.uz = parse_number<amrex::Real>(require_cell(row, columns, "uz"), "uz");
        event.weight_real_electrons = parse_number<amrex::Real>(
            require_cell(row, columns, "weight_real_electrons"),
            "weight_real_electrons");
        events.push_back(std::move(event));
    }

    std::sort(events.begin(), events.end(), [](auto const& lhs, auto const& rhs) {
        if (lhs.time_s != rhs.time_s) {
            return lhs.time_s < rhs.time_s;
        }
        return lhs.macro_index < rhs.macro_index;
    });

    m_events = std::move(events);
}

void RreaSeedSchedule::ValidateProduction(
    amrex::Real electron_min_energy_eV,
    amrex::Real electron_max_energy_eV,
    amrex::Real radial_min_m,
    amrex::Real radial_max_m,
    amrex::Real axial_min_m,
    amrex::Real axial_max_m) const
{
    auto const finite = [](amrex::Real value) {
        return std::isfinite(static_cast<double>(value));
    };
    if (!finite(electron_min_energy_eV) || !finite(electron_max_energy_eV)
        || !(electron_min_energy_eV > amrex::Real(0.0))
        || electron_max_energy_eV < electron_min_energy_eV
        || !finite(radial_min_m) || !finite(radial_max_m)
        || !finite(axial_min_m) || !finite(axial_max_m)
        || !(radial_max_m > radial_min_m)
        || !(axial_max_m > axial_min_m)) {
        throw std::runtime_error(
            "RREA seed validation received invalid schema-6 energy/domain bounds");
    }

    std::set<int> macro_indices;
    for (auto const& event : m_events) {
        auto fail = [&](std::string const& detail) {
            std::ostringstream message;
            message << "Invalid retained RREA seed macro_index="
                    << event.macro_index << ": " << detail;
            throw std::runtime_error(message.str());
        };
        if (event.macro_index < 0) {
            fail("macro_index must be nonnegative");
        }
        if (!macro_indices.insert(event.macro_index).second) {
            fail("macro_index must be unique within the retained case schedule");
        }
        if (!finite(event.time_s) || event.time_s < amrex::Real(0.0)) {
            fail("time_s must be finite and nonnegative");
        }
        if (!finite(event.weight_real_electrons)
            || !(event.weight_real_electrons > amrex::Real(0.0))) {
            fail("weight_real_electrons must be finite and positive");
        }
        if (!finite(event.x_m) || !finite(event.y_m) || !finite(event.z_m)) {
            fail("initial position components must be finite");
        }
        amrex::Real const radius = std::hypot(event.x_m, event.y_m);
        if (radius < radial_min_m || !(radius < radial_max_m)
            || event.z_m < axial_min_m || !(event.z_m < axial_max_m)) {
            fail("initial position is outside the half-open physical RZ domain");
        }
        if (!finite(event.kinetic_energy_eV)
            || event.kinetic_energy_eV < electron_min_energy_eV
            || event.kinetic_energy_eV > electron_max_energy_eV) {
            // One bound for all species: the photon tables cover this range.
            fail("declared kinetic energy is outside the certified inclusive charged range");
        }
        amrex::Real const u_norm = std::hypot(std::hypot(event.ux, event.uy), event.uz);
        if (!finite(u_norm) || !(u_norm > amrex::Real(0.0))) {
            fail("direction must be nonzero and finite");
        }
    }
}

// Events are sorted by time. The restored cursor must separate the flown
// prefix [0,t) from future injections, including any newly appended interval.
bool RreaSeedSchedule::MatchesInjection(
    std::size_t cursor, amrex::Real weight, amrex::Real time_s) const
{
    if (cursor > Size() || !std::isfinite(time_s) || time_s < 0) return false;
    if ((cursor && Event(cursor - 1).time_s >= time_s)
        || (cursor < Size() && Event(cursor).time_s < time_s)) return false;
    amrex::Real expected = 0;
    for (std::size_t i = 0; i < cursor; ++i) expected += Event(i).weight_real_electrons;
    return std::isfinite(expected) && std::abs(expected - weight) <= 1.e-12 * expected;
}

bool RreaSeedSchedule::Empty() const noexcept
{
    return m_events.empty();
}

std::size_t RreaSeedSchedule::Size() const noexcept
{
    return m_events.size();
}

RreaSeedEvent const& RreaSeedSchedule::Event(std::size_t index) const
{
    AMREX_ALWAYS_ASSERT(index < m_events.size());
    return m_events[index];
}

}  // namespace rrea
