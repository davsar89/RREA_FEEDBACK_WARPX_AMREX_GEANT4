#include "rrea/RreaSeedSchedule.H"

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

std::string trim(std::string value)
{
    auto const first = std::find_if_not(value.begin(), value.end(), [](unsigned char c) {
        return std::isspace(c) != 0;
    });
    auto const last = std::find_if_not(value.rbegin(), value.rend(), [](unsigned char c) {
        return std::isspace(c) != 0;
    }).base();
    if (first >= last) {
        return {};
    }
    return std::string(first, last);
}

amrex::Vector<std::string> split_csv_line(std::string const& line)
{
    amrex::Vector<std::string> cells;
    std::string cell;
    bool in_quotes = false;
    for (std::size_t i = 0; i < line.size(); ++i) {
        char const c = line[i];
        if (c == '"') {
            if (in_quotes && i + 1 < line.size() && line[i + 1] == '"') {
                cell.push_back('"');
                ++i;
            } else {
                in_quotes = !in_quotes;
            }
        } else if (c == ',' && !in_quotes) {
            cells.push_back(trim(cell));
            cell.clear();
        } else {
            cell.push_back(c);
        }
    }
    cells.push_back(trim(cell));
    return cells;
}

template <typename T>
T parse_number(std::string const& text, char const* column)
{
    std::istringstream stream(text);
    T value{};
    stream >> value;
    if (!stream || !stream.eof()) {
        throw std::runtime_error(std::string("Invalid numeric value in seed schedule column ")
            + column + ": " + text);
    }
    return value;
}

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

std::uint32_t rotr(std::uint32_t value, int bits)
{
    return (value >> bits) | (value << (32 - bits));
}

std::string sha256_file(std::string const& path)
{
    static constexpr std::array<std::uint32_t, 64> k = {
        0x428a2f98U, 0x71374491U, 0xb5c0fbcfU, 0xe9b5dba5U,
        0x3956c25bU, 0x59f111f1U, 0x923f82a4U, 0xab1c5ed5U,
        0xd807aa98U, 0x12835b01U, 0x243185beU, 0x550c7dc3U,
        0x72be5d74U, 0x80deb1feU, 0x9bdc06a7U, 0xc19bf174U,
        0xe49b69c1U, 0xefbe4786U, 0x0fc19dc6U, 0x240ca1ccU,
        0x2de92c6fU, 0x4a7484aaU, 0x5cb0a9dcU, 0x76f988daU,
        0x983e5152U, 0xa831c66dU, 0xb00327c8U, 0xbf597fc7U,
        0xc6e00bf3U, 0xd5a79147U, 0x06ca6351U, 0x14292967U,
        0x27b70a85U, 0x2e1b2138U, 0x4d2c6dfcU, 0x53380d13U,
        0x650a7354U, 0x766a0abbU, 0x81c2c92eU, 0x92722c85U,
        0xa2bfe8a1U, 0xa81a664bU, 0xc24b8b70U, 0xc76c51a3U,
        0xd192e819U, 0xd6990624U, 0xf40e3585U, 0x106aa070U,
        0x19a4c116U, 0x1e376c08U, 0x2748774cU, 0x34b0bcb5U,
        0x391c0cb3U, 0x4ed8aa4aU, 0x5b9cca4fU, 0x682e6ff3U,
        0x748f82eeU, 0x78a5636fU, 0x84c87814U, 0x8cc70208U,
        0x90befffaU, 0xa4506cebU, 0xbef9a3f7U, 0xc67178f2U,
    };

    std::ifstream input(path, std::ios::binary);
    if (!input) {
        throw std::runtime_error("Could not open seed schedule for SHA256: " + path);
    }
    std::string data(
        (std::istreambuf_iterator<char>(input)),
        std::istreambuf_iterator<char>());
    std::uint64_t const bit_length = static_cast<std::uint64_t>(data.size()) * 8U;
    data.push_back(static_cast<char>(0x80));
    while ((data.size() % 64U) != 56U) {
        data.push_back('\0');
    }
    for (int shift = 56; shift >= 0; shift -= 8) {
        data.push_back(static_cast<char>((bit_length >> shift) & 0xffU));
    }

    std::array<std::uint32_t, 8> h = {
        0x6a09e667U, 0xbb67ae85U, 0x3c6ef372U, 0xa54ff53aU,
        0x510e527fU, 0x9b05688cU, 0x1f83d9abU, 0x5be0cd19U,
    };

    for (std::size_t offset = 0; offset < data.size(); offset += 64U) {
        std::array<std::uint32_t, 64> w{};
        for (int i = 0; i < 16; ++i) {
            std::size_t const j = offset + static_cast<std::size_t>(i) * 4U;
            w[static_cast<std::size_t>(i)] =
                (static_cast<std::uint32_t>(static_cast<unsigned char>(data[j])) << 24)
                | (static_cast<std::uint32_t>(static_cast<unsigned char>(data[j + 1])) << 16)
                | (static_cast<std::uint32_t>(static_cast<unsigned char>(data[j + 2])) << 8)
                | static_cast<std::uint32_t>(static_cast<unsigned char>(data[j + 3]));
        }
        for (int i = 16; i < 64; ++i) {
            std::uint32_t const s0 = rotr(w[static_cast<std::size_t>(i - 15)], 7)
                ^ rotr(w[static_cast<std::size_t>(i - 15)], 18)
                ^ (w[static_cast<std::size_t>(i - 15)] >> 3);
            std::uint32_t const s1 = rotr(w[static_cast<std::size_t>(i - 2)], 17)
                ^ rotr(w[static_cast<std::size_t>(i - 2)], 19)
                ^ (w[static_cast<std::size_t>(i - 2)] >> 10);
            w[static_cast<std::size_t>(i)] = w[static_cast<std::size_t>(i - 16)]
                + s0 + w[static_cast<std::size_t>(i - 7)] + s1;
        }

        std::uint32_t a = h[0];
        std::uint32_t b = h[1];
        std::uint32_t c = h[2];
        std::uint32_t d = h[3];
        std::uint32_t e = h[4];
        std::uint32_t f = h[5];
        std::uint32_t g = h[6];
        std::uint32_t hh = h[7];

        for (int i = 0; i < 64; ++i) {
            std::uint32_t const s1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25);
            std::uint32_t const ch = (e & f) ^ ((~e) & g);
            std::uint32_t const temp1 = hh + s1 + ch + k[static_cast<std::size_t>(i)]
                + w[static_cast<std::size_t>(i)];
            std::uint32_t const s0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22);
            std::uint32_t const maj = (a & b) ^ (a & c) ^ (b & c);
            std::uint32_t const temp2 = s0 + maj;
            hh = g;
            g = f;
            f = e;
            e = d + temp1;
            d = c;
            c = b;
            b = a;
            a = temp1 + temp2;
        }

        h[0] += a;
        h[1] += b;
        h[2] += c;
        h[3] += d;
        h[4] += e;
        h[5] += f;
        h[6] += g;
        h[7] += hh;
    }

    std::ostringstream output;
    output << std::hex << std::setfill('0');
    for (std::uint32_t value : h) {
        output << std::setw(8) << value;
    }
    return output.str();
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
    auto const headers = split_csv_line(header_line);
    std::map<std::string, int> columns;
    for (std::size_t i = 0; i < headers.size(); ++i) {
        auto const [_, inserted] = columns.emplace(headers[i], static_cast<int>(i));
        if (!inserted) {
            throw std::runtime_error("Duplicate seed schedule column: " + headers[i]);
        }
    }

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
        event.case_id = require_cell(row, columns, "case_id");
        if (!case_id.empty() && event.case_id != case_id) {
            continue;
        }
        std::string const macro = optional_cell(row, columns, "macro_index");
        event.macro_index = macro.empty() ? line_number : parse_number<int>(macro, "macro_index");
        event.time_s = parse_number<amrex::Real>(
            require_cell(row, columns, "time_s"),
            "time_s");
        event.x_m = parse_number<amrex::Real>(require_cell(row, columns, "x_m"), "x_m");
        event.y_m = parse_number<amrex::Real>(require_cell(row, columns, "y_m"), "y_m");
        event.z_m = parse_number<amrex::Real>(require_cell(row, columns, "z_m"), "z_m");
        event.r_m = parse_number<amrex::Real>(require_cell(row, columns, "r_m"), "r_m");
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

    m_path = path;
    m_case_id = case_id;
    m_sha256 = sha256_file(path);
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

    constexpr amrex::Real rest_energy_eV = amrex::Real(rrea::me_c2_eV);
    constexpr amrex::Real c_m_per_s = amrex::Real(rrea::c_m_per_s);
    // Shared with the injection hook's momentum dispatch -- see the
    // documentation on the constant in RreaSeedSchedule.H.
    constexpr amrex::Real direction_hint_max_m_per_s =
        RreaSeedDirectionHintMaxMPerS;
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
        if (!finite(event.x_m) || !finite(event.y_m) || !finite(event.r_m)
            || !finite(event.z_m)) {
            fail("initial position components must be finite");
        }
        amrex::Real const actual_radius = std::hypot(event.x_m, event.y_m);
        amrex::Real const radius_tolerance = amrex::Real(128.0)
            * std::numeric_limits<amrex::Real>::epsilon()
            * std::max({amrex::Real(1.0), actual_radius, std::abs(event.r_m)});
        if (std::abs(event.r_m - actual_radius) > radius_tolerance) {
            fail("r_m is inconsistent with hypot(x_m,y_m)");
        }
        if (actual_radius < radial_min_m || !(actual_radius < radial_max_m)
            || event.z_m < axial_min_m || !(event.z_m < axial_max_m)) {
            fail("initial position is outside the half-open physical RZ domain");
        }
        if (!finite(event.kinetic_energy_eV)
            || event.kinetic_energy_eV < electron_min_energy_eV
            || event.kinetic_energy_eV > electron_max_energy_eV) {
            fail("declared electron kinetic energy is outside the certified inclusive range");
        }
        if (!finite(event.ux) || !finite(event.uy) || !finite(event.uz)) {
            fail("direction/proper-velocity components must be finite");
        }
        amrex::Real const u_norm = std::hypot(std::hypot(event.ux, event.uy), event.uz);
        if (!finite(u_norm) || !(u_norm > amrex::Real(0.0))) {
            fail("direction/proper-velocity vector must be nonzero and finite");
        }
        amrex::Real actual_energy_eV = event.kinetic_energy_eV;
        if (!(u_norm < direction_hint_max_m_per_s)) {
            amrex::Real const q = u_norm / c_m_per_s;
            amrex::Real const gamma = std::hypot(amrex::Real(1.0), q);
            actual_energy_eV = rest_energy_eV * q * (q / (gamma + amrex::Real(1.0)));
        }
        if (!finite(actual_energy_eV)
            || actual_energy_eV < electron_min_energy_eV
            || actual_energy_eV > electron_max_energy_eV) {
            fail("effective electron kinetic energy is outside the certified inclusive range");
        }
        amrex::Real const energy_tolerance = amrex::Real(256.0)
            * std::numeric_limits<amrex::Real>::epsilon()
            * std::max({amrex::Real(1.0), actual_energy_eV, event.kinetic_energy_eV});
        if (std::abs(actual_energy_eV - event.kinetic_energy_eV) > energy_tolerance) {
            fail("proper-velocity kinetic energy disagrees with kinetic_energy_eV");
        }
    }
}

bool RreaSeedSchedule::Empty() const noexcept
{
    return m_events.empty();
}

std::size_t RreaSeedSchedule::Size() const noexcept
{
    return m_events.size();
}

std::string const& RreaSeedSchedule::Path() const noexcept
{
    return m_path;
}

std::string const& RreaSeedSchedule::Sha256() const noexcept
{
    return m_sha256;
}

RreaSeedEvent const& RreaSeedSchedule::Event(std::size_t index) const
{
    AMREX_ALWAYS_ASSERT(index < m_events.size());
    return m_events[index];
}

}  // namespace rrea
