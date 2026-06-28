#include "gourbin/GourbinInteractionTables.H"
#include "gourbin/GourbinDebugOptions.H"

#include <AMReX.H>
#include <AMReX_BLassert.H>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <filesystem>

namespace gourbin {

namespace {

constexpr amrex::Real kElectronRestEnergyEv = amrex::Real(510998.95000);
constexpr amrex::Real kPairNuclearThresholdEv = amrex::Real(2.0) * kElectronRestEnergyEv;
constexpr amrex::Real kPairTripletThresholdEv = amrex::Real(4.0) * kElectronRestEnergyEv;
constexpr amrex::Real kTwoPi = amrex::Real(6.283185307179586476925286766559);

constexpr amrex::Real kAtomicMassUnitEnergyEv = amrex::Real(931494102.42);
constexpr amrex::Real kDryAirEffectiveNuclearMassEv = amrex::Real(14.534) * kAtomicMassUnitEnergyEv;
struct FourVectorEv {
    amrex::Real e = 0.0;
    amrex::Real px = 0.0;
    amrex::Real py = 0.0;
    amrex::Real pz = 0.0;
};

amrex::Real clamp_unit(amrex::Real value)
{
    if (!std::isfinite(static_cast<double>(value))) {
        return amrex::Real(0.5);
    }
    return std::max(amrex::Real(0.0), std::min(amrex::Real(1.0), value));
}

amrex::Real clamp_unit_interval(amrex::Real value)
{
    return clamp_unit(value);
}

amrex::Real wrap_unit_interval(amrex::Real value)
{
    if (!std::isfinite(static_cast<double>(value))) {
        return amrex::Real(0.0);
    }
    value = value - std::floor(value);
    if (value < amrex::Real(0.0)) {
        value += amrex::Real(1.0);
    }
    return value;
}

amrex::Real sample_annihilation_photon_energy_fraction(
    amrex::Real gamma,
    amrex::Real draw_energy,
    amrex::Real draw_accept)
{
    if (gamma <= amrex::Real(1.0 + 1.0e-12)) {
        return amrex::Real(0.5);
    }
    amrex::Real const beta = std::sqrt(std::max(
        amrex::Real(0.0),
        amrex::Real(1.0) - amrex::Real(1.0) / (gamma * gamma)));
    amrex::Real const eps_min = amrex::Real(0.5) * (amrex::Real(1.0) - beta);
    amrex::Real const eps_max = amrex::Real(0.5) * (amrex::Real(1.0) + beta);
    amrex::Real const u = clamp_unit_interval(draw_energy);
    amrex::Real const v = clamp_unit_interval(draw_accept);

    amrex::Real eps = eps_min
        * std::pow(eps_max / std::max(eps_min, amrex::Real(1.0e-30)), u);
    auto kernel = [gamma](amrex::Real e) {
        e = std::max(
            amrex::Real(1.0e-15),
            std::min(amrex::Real(1.0) - amrex::Real(1.0e-15), e));
        return amrex::max(
            amrex::Real(0.0),
            amrex::Real(1.0) + amrex::Real(2.0) * gamma
                + amrex::Real(1.0) / (e * (amrex::Real(1.0) - e))
                - amrex::Real(1.0) / e
                - amrex::Real(1.0) / (amrex::Real(1.0) - e));
    };
    amrex::Real const k = kernel(eps);
    amrex::Real const kmax = std::max(
        kernel(eps_min + amrex::Real(1.0e-12)),
        kernel(eps_max - amrex::Real(1.0e-12)));
    if (kmax > amrex::Real(0.0) && v * kmax > k) {
        eps = eps_min + (eps_max - eps_min) * u;
    }
    return std::max(eps_min, std::min(eps_max, eps));
}

amrex::Real safe_sqrt(amrex::Real value)
{
    return std::sqrt(std::max(value, amrex::Real(0.0)));
}

std::pair<amrex::Real, amrex::Real> beta_pc_MeV_local(amrex::Real kinetic_energy_eV)
{
    amrex::Real const t_mev = amrex::max(kinetic_energy_eV, amrex::Real(0.0))
        * amrex::Real(1.0e-6);
    amrex::Real const m_mev = kElectronRestEnergyEv * amrex::Real(1.0e-6);
    amrex::Real const total_mev = t_mev + m_mev;
    amrex::Real const pc_mev = std::sqrt(std::max(
        amrex::Real(0.0),
        t_mev * (t_mev + amrex::Real(2.0) * m_mev)));
    amrex::Real const beta = total_mev > amrex::Real(0.0) ? pc_mev / total_mev : amrex::Real(0.0);
    return {beta, pc_mev};
}

amrex::Real moliere_core_theta_rms_from_transport_mfp(
    amrex::Real kinetic_energy_eV,
    amrex::Real ds_m,
    amrex::Real density_ratio,
    amrex::Real transport_mfp_m_stp)
{
    amrex::ignore_unused(kinetic_energy_eV);
    if (ds_m <= amrex::Real(0.0)
        || density_ratio <= amrex::Real(0.0)
        || transport_mfp_m_stp <= amrex::Real(0.0)) {
        return amrex::Real(0.0);
    }
    amrex::Real const x_over_lambda = ds_m * density_ratio / transport_mfp_m_stp;
    if (x_over_lambda <= amrex::Real(0.0)) {
        return amrex::Real(0.0);
    }
    amrex::Real const log_correction = amrex::max(
        amrex::Real(0.25),
        amrex::Real(1.0)
            + amrex::Real(0.038)
                * std::log(std::max(x_over_lambda, amrex::Real(1.0e-30))));
    return std::sqrt(x_over_lambda) * log_correction;
}

amrex::Real sample_screened_wentzel_cos_theta(amrex::Real cdf_u)
{
    cdf_u = clamp_unit_interval(cdf_u);
    amrex::Real constexpr theta_min = amrex::Real(0.02);
    amrex::Real constexpr theta_max = amrex::Real(0.50);
    amrex::Real constexpr theta_screen = amrex::Real(1.0e-4);
    amrex::Real const y0 = theta_min * theta_min;
    amrex::Real const y1 = theta_max * theta_max;
    amrex::Real const a = theta_screen * theta_screen;
    amrex::Real const inv = amrex::Real(1.0) / (y0 + a)
        - cdf_u * (amrex::Real(1.0) / (y0 + a) - amrex::Real(1.0) / (y1 + a));
    amrex::Real const theta2 = std::max(amrex::Real(0.0), amrex::Real(1.0) / inv - a);
    return std::cos(std::sqrt(theta2));
}

amrex::Real interpolate_clamped_energy(
    GourbinInteractionTable const& table,
    amrex::Real energy_eV)
{
    if (table.energy_eV.empty()) {
        amrex::Abort("cannot interpolate empty Gourbin interaction table");
    }
    amrex::Real const clamped_energy = std::max(
        table.energy_eV.front(),
        std::min(table.energy_eV.back(), energy_eV));
    return table.Interpolate(clamped_energy);
}

amrex::Real kallen_lambda(amrex::Real a, amrex::Real b, amrex::Real c)
{
    return a * a + b * b + c * c - amrex::Real(2.0) * (a * b + a * c + b * c);
}

void normalize_local_direction(amrex::Real& x, amrex::Real& y, amrex::Real& z)
{
    amrex::Real const norm = std::sqrt(x * x + y * y + z * z);
    if (norm <= amrex::Real(0.0) || !std::isfinite(static_cast<double>(norm))) {
        x = amrex::Real(0.0);
        y = amrex::Real(0.0);
        z = amrex::Real(1.0);
        return;
    }
    x /= norm;
    y /= norm;
    z /= norm;
}

FourVectorEv boost_z(FourVectorEv const& p, amrex::Real beta)
{
    beta = std::max(amrex::Real(-0.999999999999), std::min(amrex::Real(0.999999999999), beta));
    amrex::Real const gamma = amrex::Real(1.0) / safe_sqrt(amrex::Real(1.0) - beta * beta);
    return FourVectorEv{
        gamma * (p.e + beta * p.pz),
        p.px,
        p.py,
        gamma * (p.pz + beta * p.e)};
}

FourVectorEv boost_vector(FourVectorEv const& p, amrex::Real bx, amrex::Real by, amrex::Real bz)
{
    amrex::Real b2 = bx * bx + by * by + bz * bz;
    if (b2 <= amrex::Real(0.0)) {
        return p;
    }
    if (b2 >= amrex::Real(1.0)) {
        amrex::Real const scale = amrex::Real(0.999999999999) / std::sqrt(b2);
        bx *= scale;
        by *= scale;
        bz *= scale;
        b2 = bx * bx + by * by + bz * bz;
    }
    amrex::Real const gamma = amrex::Real(1.0) / safe_sqrt(amrex::Real(1.0) - b2);
    amrex::Real const bp = bx * p.px + by * p.py + bz * p.pz;
    amrex::Real const gamma_minus_one_over_b2 = (gamma - amrex::Real(1.0)) / b2;
    amrex::Real const factor = gamma_minus_one_over_b2 * bp + gamma * p.e;
    return FourVectorEv{
        gamma * (p.e + bp),
        p.px + factor * bx,
        p.py + factor * by,
        p.pz + factor * bz};
}

void set_direction_from_momentum(
    FourVectorEv const& p,
    amrex::Real& x,
    amrex::Real& y,
    amrex::Real& z)
{
    x = p.px;
    y = p.py;
    z = p.pz;
    normalize_local_direction(x, y, z);
}

void transverse_basis_local(
    amrex::Real dir_x,
    amrex::Real dir_y,
    amrex::Real dir_z,
    amrex::Real& b1x,
    amrex::Real& b1y,
    amrex::Real& b1z,
    amrex::Real& b2x,
    amrex::Real& b2y,
    amrex::Real& b2z)
{
    normalize_local_direction(dir_x, dir_y, dir_z);
    amrex::Real ref_x = amrex::Real(0.0);
    amrex::Real ref_y = amrex::Real(0.0);
    amrex::Real ref_z = amrex::Real(1.0);
    if (std::abs(dir_z) > amrex::Real(0.9)) {
        ref_x = amrex::Real(1.0);
        ref_z = amrex::Real(0.0);
    }
    b1x = ref_y * dir_z - ref_z * dir_y;
    b1y = ref_z * dir_x - ref_x * dir_z;
    b1z = ref_x * dir_y - ref_y * dir_x;
    normalize_local_direction(b1x, b1y, b1z);
    b2x = dir_y * b1z - dir_z * b1y;
    b2y = dir_z * b1x - dir_x * b1z;
    b2z = dir_x * b1y - dir_y * b1x;
    normalize_local_direction(b2x, b2y, b2z);
}

void sample_direction_around_axis_local(
    amrex::Real axis_x,
    amrex::Real axis_y,
    amrex::Real axis_z,
    amrex::Real cos_theta,
    amrex::Real azimuth_u,
    amrex::Real& out_x,
    amrex::Real& out_y,
    amrex::Real& out_z)
{
    normalize_local_direction(axis_x, axis_y, axis_z);
    amrex::Real b1x, b1y, b1z, b2x, b2y, b2z;
    transverse_basis_local(axis_x, axis_y, axis_z, b1x, b1y, b1z, b2x, b2y, b2z);
    cos_theta = std::max(amrex::Real(-1.0), std::min(amrex::Real(1.0), cos_theta));
    amrex::Real const sin_theta = safe_sqrt(amrex::Real(1.0) - cos_theta * cos_theta);
    amrex::Real const phi = kTwoPi * clamp_unit(azimuth_u);
    out_x = axis_x * cos_theta + sin_theta * (std::cos(phi) * b1x + std::sin(phi) * b2x);
    out_y = axis_y * cos_theta + sin_theta * (std::cos(phi) * b1y + std::sin(phi) * b2y);
    out_z = axis_z * cos_theta + sin_theta * (std::cos(phi) * b1z + std::sin(phi) * b2z);
    normalize_local_direction(out_x, out_y, out_z);
}

std::array<char const*, 7> const kSchema4ForbiddenProxyFiles = {
    "compton_recoil_energy_cdf_air.csv",
    "compton_scatter_angle_cdf_air.csv",
    "pair_energy_share_cdf_air.csv",
    "pair_angle_cdf_air.csv",
    "photoelectric_electron_energy_air.csv",
    "electron_elastic_transport_mfp_air.csv",
    "positron_elastic_transport_mfp_air.csv",
};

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
T parse_number(std::string const& text, std::string const& column)
{
    std::istringstream stream(text);
    T value{};
    stream >> value;
    if (!stream || !stream.eof()) {
        throw std::runtime_error("Invalid numeric value in " + column + ": " + text);
    }
    return value;
}

std::string file_text(std::string const& path)
{
    std::ifstream input(path, std::ios::binary);
    if (!input) {
        throw std::runtime_error("Could not open file: " + path);
    }
    return std::string(
        (std::istreambuf_iterator<char>(input)),
        std::istreambuf_iterator<char>());
}

std::string json_string(std::string const& object, std::string const& key)
{
    std::string const quoted_key = "\"" + key + "\"";
    std::size_t pos = object.find(quoted_key);
    if (pos == std::string::npos) {
        throw std::runtime_error("Missing manifest string key: " + key);
    }
    pos = object.find(':', pos + quoted_key.size());
    if (pos == std::string::npos) {
        throw std::runtime_error("Malformed manifest string key: " + key);
    }
    pos = object.find('"', pos);
    if (pos == std::string::npos) {
        throw std::runtime_error("Malformed manifest string value: " + key);
    }
    ++pos;
    std::string value;
    bool escaped = false;
    for (; pos < object.size(); ++pos) {
        char const c = object[pos];
        if (escaped) {
            value.push_back(c);
            escaped = false;
        } else if (c == '\\') {
            escaped = true;
        } else if (c == '"') {
            return value;
        } else {
            value.push_back(c);
        }
    }
    throw std::runtime_error("Unterminated manifest string value: " + key);
}

std::string json_string_or_empty(std::string const& object, std::string const& key)
{
    try {
        return json_string(object, key);
    } catch (std::runtime_error const&) {
        return {};
    }
}

std::string json_string_or_number(std::string const& object, std::string const& key)
{
    std::string const quoted_key = "\"" + key + "\"";
    std::size_t pos = object.find(quoted_key);
    if (pos == std::string::npos) {
        throw std::runtime_error("Missing manifest key: " + key);
    }
    pos = object.find(':', pos + quoted_key.size());
    if (pos == std::string::npos) {
        throw std::runtime_error("Malformed manifest key: " + key);
    }
    ++pos;
    while (pos < object.size() && std::isspace(static_cast<unsigned char>(object[pos])) != 0) {
        ++pos;
    }
    if (pos < object.size() && object[pos] == '"') {
        --pos;
        return json_string(object, key);
    }
    std::size_t end = pos;
    while (end < object.size()) {
        char const c = object[end];
        if ((c >= '0' && c <= '9') || c == '-' || c == '+'
            || c == '.' || c == 'e' || c == 'E') {
            ++end;
        } else {
            break;
        }
    }
    if (end == pos) {
        throw std::runtime_error("Malformed manifest numeric value: " + key);
    }
    return trim(object.substr(pos, end - pos));
}


bool json_bool_or_default(
    std::string const& object,
    std::string const& key,
    bool default_value)
{
    std::string const quoted_key = "\"" + key + "\"";
    std::size_t pos = object.find(quoted_key);
    if (pos == std::string::npos) {
        return default_value;
    }
    pos = object.find(':', pos + quoted_key.size());
    if (pos == std::string::npos) {
        throw std::runtime_error("Malformed manifest boolean key: " + key);
    }
    ++pos;
    while (pos < object.size() && std::isspace(static_cast<unsigned char>(object[pos])) != 0) {
        ++pos;
    }
    if (object.compare(pos, 4, "true") == 0) {
        return true;
    }
    if (object.compare(pos, 5, "false") == 0) {
        return false;
    }
    throw std::runtime_error("Malformed manifest boolean value: " + key);
}

amrex::Real json_number_or_default(
    std::string const& object,
    std::string const& key,
    amrex::Real default_value)
{
    std::string const quoted_key = "\"" + key + "\"";
    std::size_t pos = object.find(quoted_key);
    if (pos == std::string::npos) {
        return default_value;
    }
    pos = object.find(':', pos + quoted_key.size());
    if (pos == std::string::npos) {
        throw std::runtime_error("Malformed manifest numeric key: " + key);
    }
    ++pos;
    while (pos < object.size() && std::isspace(static_cast<unsigned char>(object[pos])) != 0) {
        ++pos;
    }
    std::size_t end = pos;
    while (end < object.size()) {
        char const c = object[end];
        if ((c >= '0' && c <= '9') || c == '-' || c == '+' || c == '.'
            || c == 'e' || c == 'E') {
            ++end;
        } else {
            break;
        }
    }
    if (end == pos) {
        throw std::runtime_error("Malformed manifest numeric value: " + key);
    }
    return parse_number<amrex::Real>(object.substr(pos, end - pos), key);
}

amrex::Vector<std::string> table_objects(std::string const& text)
{
    auto const tables_pos = text.find("\"tables\"");
    if (tables_pos == std::string::npos) {
        throw std::runtime_error("Interaction manifest missing tables array");
    }
    auto const array_begin = text.find('[', tables_pos);
    if (array_begin == std::string::npos) {
        throw std::runtime_error("Interaction manifest has malformed tables array");
    }
    std::size_t array_end = std::string::npos;
    int bracket_depth = 0;
    bool in_quotes = false;
    bool escaped = false;
    for (std::size_t i = array_begin; i < text.size(); ++i) {
        char const c = text[i];
        if (escaped) {
            escaped = false;
            continue;
        }
        if (c == '\\' && in_quotes) {
            escaped = true;
            continue;
        }
        if (c == '"') {
            in_quotes = !in_quotes;
            continue;
        }
        if (in_quotes) {
            continue;
        }
        if (c == '[') {
            ++bracket_depth;
        } else if (c == ']') {
            --bracket_depth;
            if (bracket_depth == 0) {
                array_end = i;
                break;
            }
        }
    }
    if (array_end == std::string::npos) {
        throw std::runtime_error("Interaction manifest has malformed tables array");
    }
    std::string const array_text = text.substr(array_begin + 1, array_end - array_begin - 1);
    amrex::Vector<std::string> objects;
    int depth = 0;
    std::size_t start = std::string::npos;
    in_quotes = false;
    escaped = false;
    for (std::size_t i = 0; i < array_text.size(); ++i) {
        char const c = array_text[i];
        if (escaped) {
            escaped = false;
            continue;
        }
        if (c == '\\' && in_quotes) {
            escaped = true;
            continue;
        }
        if (c == '"') {
            in_quotes = !in_quotes;
            continue;
        }
        if (in_quotes) {
            continue;
        }
        if (c == '{') {
            if (depth == 0) {
                start = i;
            }
            ++depth;
        } else if (c == '}') {
            --depth;
            if (depth == 0 && start != std::string::npos) {
                objects.push_back(array_text.substr(start, i - start + 1));
                start = std::string::npos;
            }
        }
        if (depth < 0) {
            throw std::runtime_error("Interaction manifest has malformed table object braces");
        }
    }
    if (depth != 0 || objects.empty()) {
        throw std::runtime_error("Interaction manifest has no complete table objects");
    }
    return objects;
}

std::uint32_t rotr(std::uint32_t value, int bits)
{
    return (value >> bits) | (value << (32 - bits));
}

bool file_exists(std::filesystem::path const& path)
{
    std::error_code ec;
    return std::filesystem::exists(path, ec);
}

GourbinInteractionTable load_table(
    std::filesystem::path const& manifest_dir,
    std::string const& object,
    std::string const& x_column = "energy_eV")
{
    std::string actual_x_column = json_string_or_empty(object, "x_column");
    if (actual_x_column.empty()) {
        actual_x_column = x_column;
    }
    GourbinInteractionTable table;
    table.name = json_string(object, "name");
    table.path = (manifest_dir / json_string(object, "path")).string();
    table.sha256 = json_string(object, "sha256");
    table.value_column = json_string_or_empty(object, "value_column");
    if (table.value_column.empty()) {
        table.value_column = json_string(object, "primary_value_column");
    }
    table.units = json_string(object, "units");
    table.interpolation = json_string_or_empty(object, "interpolation");
    if (table.interpolation.empty()) {
        table.interpolation = "loglog_linear";
    }
    table.extrapolation = json_string_or_empty(object, "extrapolation");
    if (table.extrapolation.empty()) {
        table.extrapolation = "forbidden";
    }
    bool const allow_duplicate_energy =
        table.name == "photon_interaction_mfp_air"
        || json_bool_or_default(object, "allow_duplicate_x", false);

    std::string const actual_sha = GourbinSha256File(table.path);
    if (actual_sha != table.sha256) {
        throw std::runtime_error(
            "Interaction table SHA256 mismatch for " + table.name
            + ": expected " + table.sha256 + " got " + actual_sha);
    }

    std::ifstream input(table.path);
    if (!input) {
        throw std::runtime_error("Could not open interaction table: " + table.path);
    }
    std::string header_line;
    if (!std::getline(input, header_line)) {
        throw std::runtime_error("Empty interaction table: " + table.path);
    }
    auto const headers = split_csv_line(header_line);
    auto const energy_it = std::find(headers.begin(), headers.end(), actual_x_column);
    auto const value_it = std::find(headers.begin(), headers.end(), table.value_column);
    if (energy_it == headers.end()) {
        throw std::runtime_error("Interaction table missing " + actual_x_column + " column: " + table.path);
    }
    if (value_it == headers.end()) {
        throw std::runtime_error(
            "Interaction table missing value column " + table.value_column + ": " + table.path);
    }
    int const energy_col = static_cast<int>(std::distance(headers.begin(), energy_it));
    int const value_col = static_cast<int>(std::distance(headers.begin(), value_it));

    std::string line;
    int line_number = 1;
    while (std::getline(input, line)) {
        ++line_number;
        if (trim(line).empty() || trim(line).front() == '#') {
            continue;
        }
        auto const row = split_csv_line(line);
        if (static_cast<int>(row.size()) <= std::max(energy_col, value_col)) {
            throw std::runtime_error(
                "Short row in interaction table " + table.path + " at line "
                + std::to_string(line_number));
        }
        table.energy_eV.push_back(parse_number<amrex::Real>(row[energy_col], actual_x_column));
        table.values.push_back(parse_number<amrex::Real>(row[value_col], table.value_column));
    }
    if (table.energy_eV.size() < 2) {
        throw std::runtime_error("Interaction table needs at least two rows: " + table.path);
    }
    for (std::size_t i = 0; i < table.energy_eV.size(); ++i) {
        if (table.energy_eV[i] <= amrex::Real(0.0) || table.values[i] <= amrex::Real(0.0)) {
            throw std::runtime_error("Interaction table values must be positive: " + table.path);
        }
        if (i > 0) {
            bool const nondecreasing = table.energy_eV[i] >= table.energy_eV[i - 1];
            bool const strictly_increasing = table.energy_eV[i] > table.energy_eV[i - 1];
            if (!nondecreasing || (!strictly_increasing && !allow_duplicate_energy)) {
                throw std::runtime_error(
                    allow_duplicate_energy
                    ? "Interaction table energy grid must be nondecreasing: " + table.path
                    : "Interaction table energy grid must be strictly increasing: " + table.path);
            }
        }
    }
    return table;
}

amrex::Vector<GourbinMollerCdfGroup> load_moller_cdf(
    std::filesystem::path const& manifest_dir,
    std::string const& object)
{
    std::string const table_name = json_string(object, "name");
    std::filesystem::path const path = manifest_dir / json_string(object, "path");
    std::string const expected_sha = json_string(object, "sha256");
    std::string const actual_sha = GourbinSha256File(path.string());
    if (actual_sha != expected_sha) {
        throw std::runtime_error(
            "Interaction table SHA256 mismatch for " + table_name
            + ": expected " + expected_sha + " got " + actual_sha);
    }

    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error("Could not open interaction table: " + path.string());
    }
    std::string header_line;
    if (!std::getline(input, header_line)) {
        throw std::runtime_error("Empty Moller CDF table: " + path.string());
    }
    auto const headers = split_csv_line(header_line);
    auto const primary_it = std::find(headers.begin(), headers.end(), "primary_energy_eV");
    auto const cdf_it = std::find(headers.begin(), headers.end(), "cdf_u");
    auto const secondary_it = std::find(headers.begin(), headers.end(), "secondary_energy_eV");
    if (primary_it == headers.end() || cdf_it == headers.end() || secondary_it == headers.end()) {
        throw std::runtime_error(
            "Moller CDF table requires primary_energy_eV,cdf_u,secondary_energy_eV columns: "
            + path.string());
    }
    int const primary_col = static_cast<int>(std::distance(headers.begin(), primary_it));
    int const cdf_col = static_cast<int>(std::distance(headers.begin(), cdf_it));
    int const secondary_col = static_cast<int>(std::distance(headers.begin(), secondary_it));

    amrex::Vector<GourbinMollerCdfGroup> groups;
    std::string line;
    int line_number = 1;
    while (std::getline(input, line)) {
        ++line_number;
        if (trim(line).empty() || trim(line).front() == '#') {
            continue;
        }
        auto const row = split_csv_line(line);
        if (static_cast<int>(row.size()) <= std::max({primary_col, cdf_col, secondary_col})) {
            throw std::runtime_error(
                "Short row in Moller CDF table " + path.string() + " at line "
                + std::to_string(line_number));
        }
        amrex::Real const primary =
            parse_number<amrex::Real>(row[primary_col], "primary_energy_eV");
        amrex::Real const cdf = parse_number<amrex::Real>(row[cdf_col], "cdf_u");
        amrex::Real const secondary =
            parse_number<amrex::Real>(row[secondary_col], "secondary_energy_eV");
        if (primary <= amrex::Real(0.0) || secondary <= amrex::Real(0.0)) {
            throw std::runtime_error("Moller CDF energies must be positive: " + path.string());
        }
        if (secondary >= primary) {
            throw std::runtime_error(
                "Moller CDF secondary energy must be lower than primary energy in "
                + path.string() + " at line " + std::to_string(line_number));
        }
        if (cdf < amrex::Real(0.0) || cdf > amrex::Real(1.0)) {
            throw std::runtime_error("Moller CDF values must be in [0,1]: " + path.string());
        }
        if (groups.empty() || groups.back().primary_energy_eV != primary) {
            if (!groups.empty() && primary <= groups.back().primary_energy_eV) {
                throw std::runtime_error(
                    "Moller CDF primary-energy groups must be strictly increasing: "
                    + path.string());
            }
            groups.push_back(GourbinMollerCdfGroup{});
            groups.back().primary_energy_eV = primary;
        }
        auto& group = groups.back();
        if (!group.cdf_u.empty() && cdf <= group.cdf_u.back()) {
            throw std::runtime_error(
                "Moller CDF grid must be strictly increasing within a primary group: "
                + path.string());
        }
        group.cdf_u.push_back(cdf);
        group.secondary_energy_eV.push_back(secondary);
    }
    if (groups.size() < 2) {
        throw std::runtime_error("Moller CDF table needs at least two primary-energy groups");
    }
    for (auto const& group : groups) {
        if (group.cdf_u.size() < 2 || group.cdf_u.front() < amrex::Real(0.0)
            || group.cdf_u.back() > amrex::Real(1.0)) {
            throw std::runtime_error(
                "Moller CDF group must stay inside [0,1]: " + path.string());
        }
    }
    return groups;
}

amrex::Vector<GourbinConditionalCdfGroup> load_conditional_cdf(
    std::filesystem::path const& manifest_dir,
    std::string const& object,
    std::string const& primary_column,
    std::string const& value_column)
{
    std::string const table_name = json_string(object, "name");
    std::filesystem::path const path = manifest_dir / json_string(object, "path");
    std::string const expected_sha = json_string(object, "sha256");
    std::string const actual_sha = GourbinSha256File(path.string());
    if (actual_sha != expected_sha) {
        throw std::runtime_error(
            "Interaction table SHA256 mismatch for " + table_name
            + ": expected " + expected_sha + " got " + actual_sha);
    }

    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error("Could not open conditional CDF table: " + path.string());
    }
    std::string header_line;
    if (!std::getline(input, header_line)) {
        throw std::runtime_error("Empty conditional CDF table: " + path.string());
    }
    auto const headers = split_csv_line(header_line);
    auto const primary_it = std::find(headers.begin(), headers.end(), primary_column);
    auto const cdf_it = std::find(headers.begin(), headers.end(), "cdf_u");
    auto const value_it = std::find(headers.begin(), headers.end(), value_column);
    if (primary_it == headers.end() || cdf_it == headers.end() || value_it == headers.end()) {
        throw std::runtime_error(
            "Conditional CDF table requires " + primary_column + ",cdf_u,"
            + value_column + " columns: " + path.string());
    }
    int const primary_col = static_cast<int>(std::distance(headers.begin(), primary_it));
    int const cdf_col = static_cast<int>(std::distance(headers.begin(), cdf_it));
    int const value_col = static_cast<int>(std::distance(headers.begin(), value_it));

    amrex::Vector<GourbinConditionalCdfGroup> groups;
    std::string line;
    int line_number = 1;
    while (std::getline(input, line)) {
        ++line_number;
        if (trim(line).empty() || trim(line).front() == '#') {
            continue;
        }
        auto const row = split_csv_line(line);
        if (static_cast<int>(row.size()) <= std::max({primary_col, cdf_col, value_col})) {
            throw std::runtime_error(
                "Short row in conditional CDF table " + path.string() + " at line "
                + std::to_string(line_number));
        }
        amrex::Real const primary =
            parse_number<amrex::Real>(row[primary_col], primary_column);
        amrex::Real const cdf = parse_number<amrex::Real>(row[cdf_col], "cdf_u");
        amrex::Real const value = parse_number<amrex::Real>(row[value_col], value_column);
        if (primary <= amrex::Real(0.0)) {
            throw std::runtime_error("Conditional CDF primary energies must be positive");
        }
        if (cdf < amrex::Real(0.0) || cdf > amrex::Real(1.0)) {
            throw std::runtime_error("Conditional CDF values must be in [0,1]");
        }
        if (groups.empty() || groups.back().primary_energy_eV != primary) {
            if (!groups.empty() && primary <= groups.back().primary_energy_eV) {
                throw std::runtime_error(
                    "Conditional CDF primary-energy groups must be strictly increasing: "
                    + path.string());
            }
            groups.push_back(GourbinConditionalCdfGroup{});
            groups.back().primary_energy_eV = primary;
        }
        auto& group = groups.back();
        if (!group.cdf_u.empty() && cdf <= group.cdf_u.back()) {
            throw std::runtime_error(
                "Conditional CDF grid must be strictly increasing within a primary group: "
                + path.string());
        }
        group.cdf_u.push_back(cdf);
        group.values.push_back(value);
    }
    if (groups.size() < 2) {
        throw std::runtime_error("Conditional CDF table needs at least two primary-energy groups");
    }
    for (auto const& group : groups) {
        if (group.cdf_u.size() < 2 || group.cdf_u.front() < amrex::Real(0.0)
            || group.cdf_u.back() > amrex::Real(1.0)) {
            throw std::runtime_error(
                "Conditional CDF group must stay inside [0,1]: " + path.string());
        }
    }
    return groups;
}

GourbinPhotonChannelProbabilities load_photon_channel_probabilities(
    std::filesystem::path const& manifest_dir,
    std::string const& object)
{
    std::string const table_name = json_string(object, "name");
    std::filesystem::path const path = manifest_dir / json_string(object, "path");
    std::string const expected_sha = json_string(object, "sha256");
    std::string const actual_sha = GourbinSha256File(path.string());
    if (actual_sha != expected_sha) {
        throw std::runtime_error(
            "Interaction table SHA256 mismatch for " + table_name
            + ": expected " + expected_sha + " got " + actual_sha);
    }

    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error("Could not open photon channel table: " + path.string());
    }
    std::string header_line;
    if (!std::getline(input, header_line)) {
        throw std::runtime_error("Empty photon channel table: " + path.string());
    }
    auto const headers = split_csv_line(header_line);
    auto const energy_it = std::find(headers.begin(), headers.end(), "energy_eV");
    if (energy_it == headers.end()) {
        throw std::runtime_error("Photon channel table requires energy_eV: " + path.string());
    }

    auto const c_it_v4 = std::find(headers.begin(), headers.end(), "p_compton_charged_feedback");
    bool const schema4_columns = c_it_v4 != headers.end();
    auto const c_it = schema4_columns ? c_it_v4 : std::find(headers.begin(), headers.end(), "p_compton");
    auto const pe_it = schema4_columns
        ? std::find(headers.begin(), headers.end(), "p_photoelectric_charged_feedback")
        : std::find(headers.begin(), headers.end(), "p_photoelectric");
    auto const pair_nuclear_it = schema4_columns
        ? std::find(headers.begin(), headers.end(), "p_pair_nuclear_charged_feedback")
        : headers.end();
    auto const pair_triplet_it = schema4_columns
        ? std::find(headers.begin(), headers.end(), "p_pair_triplet_charged_feedback")
        : headers.end();
    auto const pair_it = schema4_columns ? headers.end() : std::find(headers.begin(), headers.end(), "p_pair");
    if (c_it == headers.end() || pe_it == headers.end()
        || (schema4_columns && (pair_nuclear_it == headers.end() || pair_triplet_it == headers.end()))
        || (!schema4_columns && pair_it == headers.end())) {
        throw std::runtime_error(
            schema4_columns
            ? "Schema-4 photon channel table requires energy_eV,p_compton_charged_feedback,p_photoelectric_charged_feedback,p_pair_nuclear_charged_feedback,p_pair_triplet_charged_feedback: "
                + path.string()
            : "Photon channel table requires energy_eV,p_compton,p_photoelectric,p_pair: "
                + path.string());
    }
    int const energy_col = static_cast<int>(std::distance(headers.begin(), energy_it));
    int const c_col = static_cast<int>(std::distance(headers.begin(), c_it));
    int const pe_col = static_cast<int>(std::distance(headers.begin(), pe_it));
    int const pair_col = schema4_columns ? -1 : static_cast<int>(std::distance(headers.begin(), pair_it));
    int const pair_nuclear_col = schema4_columns
        ? static_cast<int>(std::distance(headers.begin(), pair_nuclear_it))
        : -1;
    int const pair_triplet_col = schema4_columns
        ? static_cast<int>(std::distance(headers.begin(), pair_triplet_it))
        : -1;

    GourbinPhotonChannelProbabilities channels;
    channels.charged_feedback_split_pair_channels = schema4_columns;
    std::string line;
    int line_number = 1;
    while (std::getline(input, line)) {
        ++line_number;
        if (trim(line).empty() || trim(line).front() == '#') {
            continue;
        }
        auto const row = split_csv_line(line);
        int const max_col = schema4_columns
            ? std::max({energy_col, c_col, pe_col, pair_nuclear_col, pair_triplet_col})
            : std::max({energy_col, c_col, pe_col, pair_col});
        if (static_cast<int>(row.size()) <= max_col) {
            throw std::runtime_error(
                "Short row in photon channel table " + path.string() + " at line "
                + std::to_string(line_number));
        }
        amrex::Real const energy = parse_number<amrex::Real>(row[energy_col], "energy_eV");
        amrex::Real const p_compton = parse_number<amrex::Real>(row[c_col], "p_compton");
        amrex::Real const p_photo = parse_number<amrex::Real>(row[pe_col], "p_photoelectric");
        amrex::Real const p_pair_nuclear = schema4_columns
            ? parse_number<amrex::Real>(row[pair_nuclear_col], "p_pair_nuclear_charged_feedback")
            : parse_number<amrex::Real>(row[pair_col], "p_pair");
        amrex::Real const p_pair_triplet = schema4_columns
            ? parse_number<amrex::Real>(row[pair_triplet_col], "p_pair_triplet_charged_feedback")
            : amrex::Real(0.0);
        amrex::Real const p_pair = p_pair_nuclear + p_pair_triplet;
        if (energy <= amrex::Real(0.0)
            || p_compton < amrex::Real(0.0)
            || p_photo < amrex::Real(0.0)
            || p_pair_nuclear < amrex::Real(0.0)
            || p_pair_triplet < amrex::Real(0.0)) {
            throw std::runtime_error("Photon channel probabilities must be nonnegative");
        }
        if (!channels.energy_eV.empty()) {
            bool const nondecreasing = energy >= channels.energy_eV.back();
            bool const strictly_increasing = energy > channels.energy_eV.back();
            if (!nondecreasing || (!strictly_increasing && !schema4_columns)) {
                throw std::runtime_error(
                    schema4_columns
                    ? "Schema-4 photon channel energy grid must be nondecreasing"
                    : "Photon channel energy grid must be strictly increasing");
            }
        }
        amrex::Real const sum = p_compton + p_photo + p_pair;
        if (std::abs(sum - amrex::Real(1.0)) > amrex::Real(1.0e-6)) {
            throw std::runtime_error("Photon charged-feedback channel probabilities must sum to one");
        }
        if (energy < kPairNuclearThresholdEv && p_pair_nuclear != amrex::Real(0.0)) {
            throw std::runtime_error("Nuclear pair probability must be zero below 2*m_e*c^2");
        }
        if (energy < kPairTripletThresholdEv && p_pair_triplet != amrex::Real(0.0)) {
            throw std::runtime_error("Triplet pair probability must be zero below 4*m_e*c^2");
        }
        channels.energy_eV.push_back(energy);
        channels.p_compton.push_back(p_compton);
        channels.p_photoelectric.push_back(p_photo);
        channels.p_pair.push_back(p_pair);
        channels.p_pair_nuclear.push_back(p_pair_nuclear);
        channels.p_pair_triplet.push_back(p_pair_triplet);
    }
    if (channels.energy_eV.size() < 2) {
        throw std::runtime_error("Photon channel table needs at least two rows");
    }
    return channels;
}

amrex::Vector<GourbinPhotoelectricSubshellCdfGroup> load_photoelectric_subshell_cdf(
    std::filesystem::path const& manifest_dir,
    std::string const& object)
{
    std::string const table_name = json_string(object, "name");
    std::filesystem::path const path = manifest_dir / json_string(object, "path");
    std::string const expected_sha = json_string(object, "sha256");
    std::string const actual_sha = GourbinSha256File(path.string());
    if (actual_sha != expected_sha) {
        throw std::runtime_error(
            "Interaction table SHA256 mismatch for " + table_name
            + ": expected " + expected_sha + " got " + actual_sha);
    }

    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error("Could not open photoelectric subshell CDF table: " + path.string());
    }
    std::string header_line;
    if (!std::getline(input, header_line)) {
        throw std::runtime_error("Empty photoelectric subshell CDF table: " + path.string());
    }
    auto const headers = split_csv_line(header_line);
    auto const primary_it = std::find(headers.begin(), headers.end(), "primary_energy_eV");
    auto const cdf_it = std::find(headers.begin(), headers.end(), "cdf_u");
    auto const prob_it = std::find(headers.begin(), headers.end(), "subshell_probability");
    auto const z_it = std::find(headers.begin(), headers.end(), "element_Z");
    auto const symbol_it = std::find(headers.begin(), headers.end(), "element_symbol");
    auto const shell_it = std::find(headers.begin(), headers.end(), "shell_id");
    auto const binding_it = std::find(headers.begin(), headers.end(), "binding_energy_eV");
    auto const relaxation_it = std::find(headers.begin(), headers.end(), "relaxation_energy_eV");
    if (primary_it == headers.end() || cdf_it == headers.end() || prob_it == headers.end()
        || z_it == headers.end() || symbol_it == headers.end() || shell_it == headers.end()
        || binding_it == headers.end() || relaxation_it == headers.end()) {
        throw std::runtime_error(
            "Photoelectric subshell CDF table requires primary_energy_eV,cdf_u,"
            "subshell_probability,element_Z,element_symbol,shell_id,binding_energy_eV,"
            "relaxation_energy_eV columns: " + path.string());
    }
    int const primary_col = static_cast<int>(std::distance(headers.begin(), primary_it));
    int const cdf_col = static_cast<int>(std::distance(headers.begin(), cdf_it));
    int const prob_col = static_cast<int>(std::distance(headers.begin(), prob_it));
    int const z_col = static_cast<int>(std::distance(headers.begin(), z_it));
    int const symbol_col = static_cast<int>(std::distance(headers.begin(), symbol_it));
    int const shell_col = static_cast<int>(std::distance(headers.begin(), shell_it));
    int const binding_col = static_cast<int>(std::distance(headers.begin(), binding_it));
    int const relaxation_col = static_cast<int>(std::distance(headers.begin(), relaxation_it));
    int const max_col = std::max({
        primary_col,
        cdf_col,
        prob_col,
        z_col,
        symbol_col,
        shell_col,
        binding_col,
        relaxation_col});

    amrex::Vector<GourbinPhotoelectricSubshellCdfGroup> groups;
    std::string line;
    int line_number = 1;
    while (std::getline(input, line)) {
        ++line_number;
        if (trim(line).empty() || trim(line).front() == '#') {
            continue;
        }
        auto const row = split_csv_line(line);
        if (static_cast<int>(row.size()) <= max_col) {
            throw std::runtime_error(
                "Short row in photoelectric subshell CDF table " + path.string()
                + " at line " + std::to_string(line_number));
        }
        amrex::Real const primary = parse_number<amrex::Real>(row[primary_col], "primary_energy_eV");
        GourbinPhotoelectricSubshellCdfRow entry;
        entry.cdf_u = parse_number<amrex::Real>(row[cdf_col], "cdf_u");
        entry.subshell_probability = parse_number<amrex::Real>(row[prob_col], "subshell_probability");
        entry.element_Z = parse_number<int>(row[z_col], "element_Z");
        entry.element_symbol = row[symbol_col];
        entry.shell_id = row[shell_col];
        entry.binding_energy_eV = parse_number<amrex::Real>(row[binding_col], "binding_energy_eV");
        entry.relaxation_energy_eV = parse_number<amrex::Real>(row[relaxation_col], "relaxation_energy_eV");
        if (primary <= amrex::Real(0.0) || entry.element_Z <= 0
            || entry.binding_energy_eV < amrex::Real(0.0)
            || entry.relaxation_energy_eV < amrex::Real(0.0)
            || entry.binding_energy_eV > primary
            || entry.cdf_u < amrex::Real(0.0) || entry.cdf_u > amrex::Real(1.0)
            || entry.subshell_probability < amrex::Real(0.0)) {
            throw std::runtime_error(
                "Invalid photoelectric subshell CDF row in " + path.string()
                + " at line " + std::to_string(line_number));
        }
        bool const cdf_reset = !groups.empty()
            && groups.back().primary_energy_eV == primary
            && !groups.back().rows.empty()
            && entry.cdf_u <= groups.back().rows.back().cdf_u;
        if (groups.empty() || groups.back().primary_energy_eV != primary || cdf_reset) {
            if (!groups.empty() && primary < groups.back().primary_energy_eV) {
                throw std::runtime_error(
                    "Photoelectric subshell primary-energy groups must be nondecreasing: "
                    + path.string());
            }
            groups.push_back(GourbinPhotoelectricSubshellCdfGroup{});
            groups.back().primary_energy_eV = primary;
        }
        auto& group = groups.back();
        if (!group.rows.empty() && entry.cdf_u <= group.rows.back().cdf_u) {
            throw std::runtime_error(
                "Photoelectric subshell CDF grid must be strictly increasing within a group: "
                + path.string());
        }
        group.rows.push_back(std::move(entry));
    }
    if (groups.size() < 2) {
        throw std::runtime_error("Photoelectric subshell CDF table needs at least two primary-energy groups");
    }
    for (auto const& group : groups) {
        if (group.rows.empty() || std::abs(group.rows.back().cdf_u - amrex::Real(1.0)) > amrex::Real(1.0e-12)) {
            throw std::runtime_error(
                "Photoelectric subshell CDF group must end at cdf_u=1: " + path.string());
        }
        amrex::Real prob_sum = amrex::Real(0.0);
        amrex::Real previous_cdf = amrex::Real(0.0);
        for (auto const& row : group.rows) {
            prob_sum += row.subshell_probability;
            if (row.cdf_u < previous_cdf) {
                throw std::runtime_error("Photoelectric subshell CDF is not monotone: " + path.string());
            }
            previous_cdf = row.cdf_u;
        }
        if (std::abs(prob_sum - amrex::Real(1.0)) > amrex::Real(1.0e-10)) {
            throw std::runtime_error("Photoelectric subshell probabilities must sum to one: " + path.string());
        }
    }
    return groups;
}

amrex::Real interpolate_positive_table(
    amrex::Vector<amrex::Real> const& x,
    amrex::Vector<amrex::Real> const& y,
    amrex::Real query)
{
    if (x.empty() || y.empty() || x.size() != y.size()) {
        amrex::Abort("Malformed Gourbin interpolation vectors");
    }
    if (query < x.front() || query > x.back()) {
        amrex::Abort("Gourbin interpolation query out of range");
    }
    auto const upper = std::lower_bound(x.begin(), x.end(), query);
    if (upper == x.begin()) {
        return y.front();
    }
    if (upper == x.end()) {
        return y.back();
    }
    std::size_t const hi = static_cast<std::size_t>(std::distance(x.begin(), upper));
    std::size_t const lo = hi - 1U;
    if (x[hi] == query) {
        return y[hi];
    }
    amrex::Real const t =
        (std::log(query) - std::log(x[lo])) / (std::log(x[hi]) - std::log(x[lo]));
    return y[lo] + t * (y[hi] - y[lo]);
}

amrex::Real sample_conditional_cdf(
    amrex::Vector<GourbinConditionalCdfGroup> const& groups,
    amrex::Real primary_energy_eV,
    amrex::Real cdf_u,
    bool log_interp)
{
    if (groups.empty()) {
        amrex::Abort("Gourbin conditional CDF table is not loaded");
    }
    cdf_u = std::max(amrex::Real(0.0), std::min(amrex::Real(1.0), cdf_u));

    auto const sample_group = [cdf_u](GourbinConditionalCdfGroup const& group) {
        auto const upper = std::lower_bound(group.cdf_u.begin(), group.cdf_u.end(), cdf_u);
        if (upper == group.cdf_u.begin()) {
            return group.values.front();
        }
        if (upper == group.cdf_u.end()) {
            return group.values.back();
        }
        std::size_t const hi =
            static_cast<std::size_t>(std::distance(group.cdf_u.begin(), upper));
        std::size_t const lo = hi - 1U;
        amrex::Real const denom = group.cdf_u[hi] - group.cdf_u[lo];
        amrex::Real const t = denom > amrex::Real(0.0)
            ? (cdf_u - group.cdf_u[lo]) / denom
            : amrex::Real(0.0);
        return group.values[lo] + t * (group.values[hi] - group.values[lo]);
    };

    if (primary_energy_eV <= groups.front().primary_energy_eV) {
        return sample_group(groups.front());
    }
    if (primary_energy_eV >= groups.back().primary_energy_eV) {
        return sample_group(groups.back());
    }

    auto const upper = std::lower_bound(
        groups.begin(),
        groups.end(),
        primary_energy_eV,
        [](GourbinConditionalCdfGroup const& group, amrex::Real energy) {
            return group.primary_energy_eV < energy;
        });
    if (upper == groups.begin()) {
        return sample_group(*upper);
    }
    if (upper == groups.end()) {
        return sample_group(groups.back());
    }
    std::size_t const hi = static_cast<std::size_t>(std::distance(groups.begin(), upper));
    std::size_t const lo = hi - 1U;
    if (groups[hi].primary_energy_eV == primary_energy_eV) {
        return sample_group(groups[hi]);
    }
    amrex::Real const y0 = sample_group(groups[lo]);
    amrex::Real const y1 = sample_group(groups[hi]);
    amrex::Real const t =
        (std::log(primary_energy_eV) - std::log(groups[lo].primary_energy_eV))
        / (std::log(groups[hi].primary_energy_eV) - std::log(groups[lo].primary_energy_eV));
    if (log_interp && y0 > amrex::Real(0.0) && y1 > amrex::Real(0.0)) {
        return std::exp(std::log(y0) + t * (std::log(y1) - std::log(y0)));
    }
    return y0 + t * (y1 - y0);
}

}  // namespace

std::string GourbinSha256File(std::string const& path)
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

    std::string data = file_text(path);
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

amrex::Real GourbinInteractionTable::Interpolate(amrex::Real energy_eV_query) const
{
    if (energy_eV.empty() || values.empty() || energy_eV.size() != values.size()) {
        amrex::Abort("Gourbin interaction table is empty or malformed: " + name);
    }
    if (energy_eV_query < energy_eV.front() || energy_eV_query > energy_eV.back()) {
        amrex::Abort("Gourbin interaction table energy out of range for " + name);
    }
    auto const upper = std::lower_bound(energy_eV.begin(), energy_eV.end(), energy_eV_query);
    if (upper == energy_eV.begin()) {
        return values.front();
    }
    if (upper == energy_eV.end()) {
        return values.back();
    }
    std::size_t const hi = static_cast<std::size_t>(std::distance(energy_eV.begin(), upper));
    std::size_t const lo = hi - 1U;
    if (energy_eV[hi] == energy_eV_query) {
        return values[hi];
    }
    if (interpolation != "loglog_linear") {
        amrex::Abort("Unsupported Gourbin interaction interpolation: " + interpolation);
    }
    amrex::Real const x0 = std::log(energy_eV[lo]);
    amrex::Real const x1 = std::log(energy_eV[hi]);
    amrex::Real const y0 = std::log(values[lo]);
    amrex::Real const y1 = std::log(values[hi]);
    amrex::Real const t = (std::log(energy_eV_query) - x0) / (x1 - x0);
    return std::exp(y0 + t * (y1 - y0));
}

void GourbinInteractionTables::Load(std::string const& manifest_path)
{
    if (manifest_path.empty()) {
        throw std::runtime_error("gourbin.interaction_table_manifest is required");
    }
    std::filesystem::path const manifest_fs(manifest_path);
    std::filesystem::path const manifest_dir = manifest_fs.parent_path();
    std::string const text = file_text(manifest_path);
    std::string const schema = json_string_or_number(text, "schema_version");
    if (schema != "1" && schema != "2" && schema != "3" && schema != "4") {
        throw std::runtime_error("Unsupported interaction manifest schema_version: " + schema);
    }
    if (schema == "4") {
        for (char const* forbidden : kSchema4ForbiddenProxyFiles) {
            if (file_exists(manifest_dir / "mc_tables" / forbidden)) {
                throw std::runtime_error(
                    std::string("Schema-4 manifest refuses old proxy table: ") + forbidden);
            }
        }
    }

    std::map<std::string, GourbinInteractionTable> tables;
    std::map<std::string, std::string> table_sha256s;
    amrex::Vector<GourbinMollerCdfGroup> moller_cdf;
    std::map<std::string, amrex::Vector<GourbinConditionalCdfGroup>> conditional_cdfs;
    GourbinPhotonChannelProbabilities photon_channels;
    amrex::Vector<GourbinPhotoelectricSubshellCdfGroup> photoelectric_subshell_cdf;
    for (auto const& object : table_objects(text)) {
        std::string const table_name = json_string(object, "name");
        if (schema == "2" && table_name == "electron_moller_secondary_cdf_air") {
            moller_cdf = load_moller_cdf(manifest_dir, object);
            table_sha256s.emplace(table_name, json_string(object, "sha256"));
            continue;
        }
        if (schema == "3" || schema == "4") {
            std::string const table_kind = json_string_or_empty(object, "table_kind");
            if (table_kind == "conditional_cdf") {
                std::string value_column = json_string_or_empty(object, "value_column");
                if (value_column.empty()) {
                    value_column = json_string(object, "primary_value_column");
                }
                auto groups = load_conditional_cdf(
                    manifest_dir,
                    object,
                    "primary_energy_eV",
                    value_column);
                conditional_cdfs.emplace(table_name, std::move(groups));
                table_sha256s.emplace(table_name, json_string(object, "sha256"));
                if (table_name == "electron_moller_secondary_cdf_air") {
                    // Keep the v2 sampler contract alive for shared electron-side code.
                    auto const& generic = conditional_cdfs.at(table_name);
                    for (auto const& group : generic) {
                        GourbinMollerCdfGroup converted;
                        converted.primary_energy_eV = group.primary_energy_eV;
                        converted.cdf_u = group.cdf_u;
                        converted.secondary_energy_eV = group.values;
                        moller_cdf.push_back(std::move(converted));
                    }
                }
                continue;
            }
            if (table_kind == "channel_probabilities") {
                photon_channels = load_photon_channel_probabilities(manifest_dir, object);
                table_sha256s.emplace(table_name, json_string(object, "sha256"));
                continue;
            }
            if (table_kind == "photoelectric_subshell_cdf") {
                photoelectric_subshell_cdf = load_photoelectric_subshell_cdf(manifest_dir, object);
                table_sha256s.emplace(table_name, json_string(object, "sha256"));
                continue;
            }
        }
        std::string x_column = "energy_eV";
        if ((schema == "2" || schema == "3") && table_name == "electron_runaway_threshold_air") {
            x_column = "density_ratio";
        }
        auto table = load_table(manifest_dir, object, x_column);
        auto const [_, inserted] = tables.emplace(table.name, table);
        if (!inserted) {
            throw std::runtime_error("Duplicate interaction table name: " + table.name);
        }
        table_sha256s.emplace(table.name, table.sha256);
    }

    if (schema == "1") {
        for (auto const& required : {
                 "electron_loss_air",
                 "positron_loss_air",
                 "electron_ionization_air",
                 "bremsstrahlung_air",
                 "photon_interactions_air",
             }) {
            if (tables.find(required) == tables.end()) {
                throw std::runtime_error(std::string("Missing required interaction table: ") + required);
            }
        }
    } else if (schema == "2") {
        for (auto const& required : {
                 "electron_collision_loss_air",
                 "electron_effective_drag_air",
                 "electron_ion_pair_mfp_air",
                 "electron_hard_moller_mfp_air",
                 "electron_elastic_transport_mfp_air",
                 "electron_multiple_scattering_air",
                 "electron_runaway_threshold_air",
             }) {
            if (tables.find(required) == tables.end()) {
                throw std::runtime_error(std::string("Missing required RREA MC/PIC v2 table: ") + required);
            }
        }
        if (moller_cdf.empty()) {
            throw std::runtime_error("Missing required RREA MC/PIC v2 table: electron_moller_secondary_cdf_air");
        }
    } else if (schema == "3") {
        for (auto const& required : {
                 "electron_collision_loss_air",
                 "electron_radiative_loss_air",
                 "electron_effective_drag_air",
                 "electron_ion_pair_mfp_air",
                 "electron_hard_moller_mfp_air",
                 "electron_elastic_transport_mfp_air",
                 "electron_multiple_scattering_air",
                 "electron_runaway_threshold_air",
                 "bremsstrahlung_mfp_air",
                 "photon_interaction_mfp_air",
                 "photoelectric_electron_energy_air",
                 "positron_collision_loss_air",
                 "positron_effective_drag_air",
                 "positron_elastic_transport_mfp_air",
                 "positron_multiple_scattering_air",
             }) {
            if (tables.find(required) == tables.end()) {
                throw std::runtime_error(std::string("Missing required RREA MC/PIC v3 table: ") + required);
            }
        }
        for (auto const& required : {
                 "electron_moller_secondary_cdf_air",
                 "brems_photon_energy_cdf_air",
                 "brems_photon_angle_cdf_air",
                 "compton_recoil_energy_cdf_air",
                 "compton_scatter_angle_cdf_air",
                 "pair_energy_share_cdf_air",
                 "pair_angle_cdf_air",
             }) {
            if (conditional_cdfs.find(required) == conditional_cdfs.end()) {
                throw std::runtime_error(std::string("Missing required RREA MC/PIC v3 CDF table: ") + required);
            }
        }
        if (photon_channels.energy_eV.empty()) {
            throw std::runtime_error("Missing required RREA MC/PIC v3 table: photon_channel_probabilities_air");
        }
        if (json_string_or_empty(text, "photon_feedback") != "enabled") {
            throw std::runtime_error("RREA MC/PIC v3 manifest must enable photon_feedback");
        }
        if (json_string_or_empty(text, "positron_transport") != "enabled") {
            throw std::runtime_error("RREA MC/PIC v3 manifest must enable positron_transport");
        }
    } else if (schema == "4") {
        for (auto const& required : {
                 "electron_collision_loss_air",
                 "electron_radiative_loss_air",
                 "electron_effective_drag_air",
                 "electron_ion_pair_mfp_air",
                 "electron_hard_moller_mfp_air",
                 "electron_hard_moller_energy_loss_air",
                 "electron_multiple_scattering_air",
                 "electron_transport_mfp_air",
                 "electron_wentzel_large_angle_mfp_air",
                 "bremsstrahlung_mfp_air",
                 "photon_interaction_mfp_air",
                 "positron_collision_loss_air",
                 "positron_radiative_loss_air",
                 "positron_effective_drag_air",
                 "positron_hard_bhabha_mfp_air",
                 "positron_hard_bhabha_energy_loss_air",
                 "positron_bremsstrahlung_mfp_air",
                 "positron_annihilation_mfp_air",
                 "positron_multiple_scattering_air",
                 "positron_transport_mfp_air",
                 "positron_wentzel_large_angle_mfp_air",
                 "positron_total_effective_drag_air",
             }) {
            if (tables.find(required) == tables.end()) {
                throw std::runtime_error(std::string("Missing required RREA MC/PIC v4 table: ") + required);
            }
        }
        for (auto const& required : {
                 "electron_moller_secondary_cdf_air",
                 "brems_photon_energy_cdf_air",
                 "positron_hard_bhabha_secondary_cdf_air",
             }) {
            if (conditional_cdfs.find(required) == conditional_cdfs.end()) {
                throw std::runtime_error(std::string("Missing required RREA MC/PIC v4 CDF table: ") + required);
            }
        }
        if (photon_channels.energy_eV.empty()) {
            throw std::runtime_error("Missing required RREA MC/PIC v4 table: photon_channel_probabilities_air");
        }
        if (photoelectric_subshell_cdf.empty()) {
            throw std::runtime_error("Missing required RREA MC/PIC v4 table: photoelectric_subshell_cdf_air");
        }
        if (json_string_or_empty(text, "photon_feedback") != "enabled") {
            throw std::runtime_error("RREA MC/PIC v4 manifest must enable photon_feedback");
        }
        if (json_string_or_empty(text, "positron_transport") != "enabled") {
            throw std::runtime_error("RREA MC/PIC v4 manifest must enable positron_transport");
        }
        if (!json_bool_or_default(text, "hard_moller_loss_supplied", false)) {
            throw std::runtime_error("RREA MC/PIC v4 manifest requires hard_moller_loss_supplied=true");
        }
    }

    m_schema_version = parse_number<int>(schema, "schema_version");
    m_table_class = json_string_or_empty(text, "table_class");
    m_transport_model = json_string_or_empty(text, "transport_model");
    m_physics_validation_status = json_string_or_empty(text, "physics_validation_status");
    m_photon_feedback_enabled = json_string_or_empty(text, "photon_feedback") == "enabled";
    m_positron_transport_enabled = json_string_or_empty(text, "positron_transport") == "enabled";
    m_w_air_eV_per_ion_pair =
        json_number_or_default(text, "w_air_eV_per_ion_pair", amrex::Real(33.97));
    m_hard_moller_secondary_threshold_eV =
        json_number_or_default(text, "hard_moller_secondary_threshold_eV", amrex::Real(0.0));
    m_hard_moller_mfp_scale =
        json_number_or_default(text, "hard_moller_mfp_scale", amrex::Real(1.0));
    if (!std::isfinite(static_cast<double>(m_hard_moller_mfp_scale))
        || m_hard_moller_mfp_scale <= amrex::Real(0.0)) {
        throw std::runtime_error("manifest hard_moller_mfp_scale must be finite and positive");
    }
    m_electron_collision_loss_scale =
        json_number_or_default(text, "electron_collision_loss_scale", amrex::Real(1.0));
    if (!std::isfinite(static_cast<double>(m_electron_collision_loss_scale))
        || m_electron_collision_loss_scale <= amrex::Real(0.0)) {
        throw std::runtime_error("manifest electron_collision_loss_scale must be finite and positive");
    }
    m_v4_final_production_ready =
        m_schema_version == 4
        && json_bool_or_default(text, "final_production_ready", false);
    m_v4_has_incomplete_final_physics =
        m_schema_version == 4 && !m_v4_final_production_ready;
    m_manifest_path = manifest_path;
    m_manifest_sha256 = GourbinSha256File(manifest_path);
    m_tables = std::move(tables);
    m_table_sha256s = std::move(table_sha256s);
    m_moller_cdf = std::move(moller_cdf);
    m_conditional_cdfs = std::move(conditional_cdfs);
    m_photon_channels = std::move(photon_channels);
    m_photoelectric_subshell_cdf = std::move(photoelectric_subshell_cdf);
    m_loaded = true;
}

GourbinInteractionTable const& GourbinInteractionTables::Require(std::string const& name) const
{
    auto const it = m_tables.find(name);
    if (it == m_tables.end()) {
        amrex::Abort("Gourbin interaction table not loaded: " + name);
    }
    return it->second;
}

bool GourbinInteractionTables::HasTable(std::string const& name) const noexcept
{
    return m_tables.find(name) != m_tables.end();
}

amrex::Real GourbinInteractionTables::ElectronStoppingPower(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    if (IsRreaMcPicV2() || IsRreaMcPicV3PhotonFeedback() || IsRreaMcPicV4FullTransport()) {
        return ElectronCollisionLoss(energy_eV, density_ratio);
    }
    return Require("electron_loss_air").Interpolate(energy_eV) * density_ratio;
}

amrex::Real GourbinInteractionTables::PositronStoppingPower(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    if (IsRreaMcPicV2()) {
        return ElectronCollisionLoss(energy_eV, density_ratio);
    }
    if (IsRreaMcPicV3PhotonFeedback()) {
        return PositronCollisionLoss(energy_eV, density_ratio);
    }
    if (IsRreaMcPicV4FullTransport()) {
        return PositronCollisionLoss(energy_eV, density_ratio);
    }
    return Require("positron_loss_air").Interpolate(energy_eV) * density_ratio;
}

amrex::Real GourbinInteractionTables::ElectronIonizationMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    if (IsRreaMcPicV2() || IsRreaMcPicV3PhotonFeedback() || IsRreaMcPicV4FullTransport()) {
        return ElectronHardMollerMeanFreePath(energy_eV, density_ratio);
    }
    return Require("electron_ionization_air").Interpolate(energy_eV) / density_ratio;
}

amrex::Real GourbinInteractionTables::BremsstrahlungMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    if (IsRreaMcPicV2()) {
        return amrex::Real(1.0e30);
    }
    if (IsRreaMcPicV3PhotonFeedback() || IsRreaMcPicV4FullTransport()) {
        return ElectronBremsstrahlungMeanFreePath(energy_eV, density_ratio);
    }
    return Require("bremsstrahlung_air").Interpolate(energy_eV) / density_ratio;
}

amrex::Real GourbinInteractionTables::PhotonInteractionMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    if (IsRreaMcPicV2()) {
        return amrex::Real(1.0e30);
    }
    if (IsRreaMcPicV3PhotonFeedback() || IsRreaMcPicV4FullTransport()) {
        return PhotonFeedbackMeanFreePath(energy_eV, density_ratio);
    }
    return Require("photon_interactions_air").Interpolate(energy_eV) / density_ratio;
}

amrex::Real GourbinInteractionTables::ElectronCollisionLoss(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    amrex::Real const loss_stp_eV_per_m = IsRreaMcPicV4FullTransport()
        ? interpolate_clamped_energy(Require("electron_collision_loss_air"), energy_eV)
        : Require("electron_collision_loss_air").Interpolate(energy_eV);
    return loss_stp_eV_per_m
        * density_ratio
        * m_electron_collision_loss_scale
        * DebugSensitivityScale(
            DebugTransportSensitivityOptions().electron_collision_loss);
}

amrex::Real GourbinInteractionTables::ElectronEffectiveDrag(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    amrex::Real const drag_stp_eV_per_m = IsRreaMcPicV4FullTransport()
        ? interpolate_clamped_energy(Require("electron_effective_drag_air"), energy_eV)
        : Require("electron_effective_drag_air").Interpolate(energy_eV);
    return drag_stp_eV_per_m * density_ratio;
}

amrex::Real GourbinInteractionTables::ElectronIonPairMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    amrex::Real const mfp_stp_m = IsRreaMcPicV4FullTransport()
        ? interpolate_clamped_energy(Require("electron_ion_pair_mfp_air"), energy_eV)
        : Require("electron_ion_pair_mfp_air").Interpolate(energy_eV);
    return mfp_stp_m / density_ratio;
}

amrex::Real GourbinInteractionTables::ElectronHardMollerMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    // The tiny margin above 2*Tcut avoids sampling degenerate exactly-threshold
    // Moller events where both outgoing electrons would sit exactly at Tcut.
    if (m_hard_moller_secondary_threshold_eV > amrex::Real(0.0)
        && energy_eV <= amrex::Real(2.000001) * m_hard_moller_secondary_threshold_eV) {
        return amrex::Real(1.0e99);
    }
    amrex::Real const mfp_stp_m = IsRreaMcPicV4FullTransport()
        ? interpolate_clamped_energy(Require("electron_hard_moller_mfp_air"), energy_eV)
        : Require("electron_hard_moller_mfp_air").Interpolate(energy_eV);
    return mfp_stp_m
        * m_hard_moller_mfp_scale
        / density_ratio
        * DebugSensitivityScale(DebugTransportSensitivityOptions().hard_moller_mfp);
}

amrex::Real GourbinInteractionTables::ElectronHardMollerEnergyLoss(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    if (!HasTable("electron_hard_moller_energy_loss_air")) {
        return amrex::Real(0.0);
    }
    // Keep this guard matched to ElectronHardMollerMeanFreePath so continuous
    // hard-Moller energy transfer is disabled for the same degenerate edge.
    if (m_hard_moller_secondary_threshold_eV > amrex::Real(0.0)
        && energy_eV <= amrex::Real(2.000001) * m_hard_moller_secondary_threshold_eV) {
        return amrex::Real(0.0);
    }
    amrex::Real const loss_stp_eV_per_m = IsRreaMcPicV4FullTransport()
        ? interpolate_clamped_energy(Require("electron_hard_moller_energy_loss_air"), energy_eV)
        : Require("electron_hard_moller_energy_loss_air").Interpolate(energy_eV);
    return loss_stp_eV_per_m
        * density_ratio
        * DebugSensitivityScale(
            DebugTransportSensitivityOptions().hard_moller_energy_loss);
}

amrex::Real GourbinInteractionTables::ElectronElasticTransportMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    if (IsRreaMcPicV4FullTransport()) {
        return interpolate_clamped_energy(Require("electron_transport_mfp_air"), energy_eV) / density_ratio;
    }
    return Require("electron_elastic_transport_mfp_air").Interpolate(energy_eV) / density_ratio;
}

amrex::Real GourbinInteractionTables::ElectronMultipleScatteringThetaRms(
    amrex::Real energy_eV,
    amrex::Real ds_m,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0) || ds_m < amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive and ds_m nonnegative");
    }
    if (IsRreaMcPicV4FullTransport()) {
        amrex::Real const lambda1_m_stp = interpolate_clamped_energy(Require("electron_transport_mfp_air"), energy_eV);
        return moliere_core_theta_rms_from_transport_mfp(
            energy_eV, ds_m, density_ratio, lambda1_m_stp)
            * DebugSensitivityScale(
                DebugTransportSensitivityOptions().electron_scattering_theta);
    }
    amrex::Real const coefficient =
        Require("electron_multiple_scattering_air").Interpolate(energy_eV);
    return coefficient * std::sqrt(ds_m * density_ratio)
        * DebugSensitivityScale(
            DebugTransportSensitivityOptions().electron_scattering_theta);
}

amrex::Real GourbinInteractionTables::ElectronWentzelLargeAngleMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    if (!IsRreaMcPicV4FullTransport()) {
        return amrex::Real(1.0e99);
    }
    return interpolate_clamped_energy(Require("electron_wentzel_large_angle_mfp_air"), energy_eV)
        / density_ratio
        * DebugSensitivityScale(DebugTransportSensitivityOptions().electron_wentzel_mfp);
}

amrex::Real GourbinInteractionTables::RunawayThresholdField(amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    if (m_tables.find("electron_runaway_threshold_air") == m_tables.end()) {
        return amrex::Real(284000.0) * density_ratio;
    }
    return Require("electron_runaway_threshold_air").Interpolate(density_ratio);
}

amrex::Real GourbinInteractionTables::SampleMollerSecondaryEnergy(
    amrex::Real primary_energy_eV,
    amrex::Real cdf_u) const
{
    if (m_moller_cdf.empty()) {
        amrex::Abort("Moller CDF table is not loaded");
    }
    if (primary_energy_eV < m_moller_cdf.front().primary_energy_eV
        || primary_energy_eV > m_moller_cdf.back().primary_energy_eV) {
        amrex::Abort("Moller CDF primary energy out of range");
    }
    cdf_u = std::max(amrex::Real(0.0), std::min(amrex::Real(1.0), cdf_u));

    auto const sample_group = [cdf_u](GourbinMollerCdfGroup const& group) {
        auto const upper = std::lower_bound(group.cdf_u.begin(), group.cdf_u.end(), cdf_u);
        if (upper == group.cdf_u.begin()) {
            return group.secondary_energy_eV.front();
        }
        if (upper == group.cdf_u.end()) {
            return group.secondary_energy_eV.back();
        }
        std::size_t const hi =
            static_cast<std::size_t>(std::distance(group.cdf_u.begin(), upper));
        std::size_t const lo = hi - 1U;
        amrex::Real const denom = group.cdf_u[hi] - group.cdf_u[lo];
        amrex::Real const t = denom > amrex::Real(0.0)
            ? (cdf_u - group.cdf_u[lo]) / denom
            : amrex::Real(0.0);
        return group.secondary_energy_eV[lo]
            + t * (group.secondary_energy_eV[hi] - group.secondary_energy_eV[lo]);
    };

    auto const upper = std::lower_bound(
        m_moller_cdf.begin(),
        m_moller_cdf.end(),
        primary_energy_eV,
        [](GourbinMollerCdfGroup const& group, amrex::Real energy) {
            return group.primary_energy_eV < energy;
        });
    if (upper == m_moller_cdf.begin()) {
        return sample_group(*upper);
    }
    if (upper == m_moller_cdf.end()) {
        return sample_group(m_moller_cdf.back());
    }
    std::size_t const hi =
        static_cast<std::size_t>(std::distance(m_moller_cdf.begin(), upper));
    std::size_t const lo = hi - 1U;
    if (m_moller_cdf[hi].primary_energy_eV == primary_energy_eV) {
        return sample_group(m_moller_cdf[hi]);
    }
    amrex::Real const y0 = sample_group(m_moller_cdf[lo]);
    amrex::Real const y1 = sample_group(m_moller_cdf[hi]);
    amrex::Real const x0 = std::log(m_moller_cdf[lo].primary_energy_eV);
    amrex::Real const x1 = std::log(m_moller_cdf[hi].primary_energy_eV);
    amrex::Real const t = (std::log(primary_energy_eV) - x0) / (x1 - x0);
    return std::exp(std::log(y0) + t * (std::log(y1) - std::log(y0)));
}

amrex::Real GourbinInteractionTables::ElectronRadiativeLoss(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return Require("electron_radiative_loss_air").Interpolate(energy_eV) * density_ratio;
}

amrex::Real GourbinInteractionTables::ElectronBremsstrahlungMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return Require("bremsstrahlung_mfp_air").Interpolate(energy_eV) / density_ratio;
}

amrex::Real GourbinInteractionTables::SampleBremsstrahlungPhotonEnergy(
    amrex::Real primary_energy_eV,
    amrex::Real cdf_u) const
{
    auto const it = m_conditional_cdfs.find("brems_photon_energy_cdf_air");
    if (it == m_conditional_cdfs.end()) {
        amrex::Abort("brems_photon_energy_cdf_air is not loaded");
    }
    return sample_conditional_cdf(it->second, primary_energy_eV, cdf_u, true);
}

amrex::Real GourbinInteractionTables::SampleBremsstrahlungCosTheta(
    amrex::Real primary_energy_eV,
    amrex::Real cdf_u) const
{
    if (IsRreaMcPicV4FullTransport()) {
        // Runtime Geant4/Tsai-style small-angle contract.  The current C++
        // interface does not yet pass the sampled photon fraction, so this is
        // an energy-only conservative angular sampler used only when schema-4
        // runtime contracts are explicitly enabled.
        cdf_u = std::max(amrex::Real(0.0), std::min(amrex::Real(1.0), cdf_u));
        amrex::Real const gamma = amrex::Real(1.0)
            + std::max(primary_energy_eV, amrex::Real(0.0)) / kElectronRestEnergyEv;
        amrex::Real const theta0 = amrex::Real(1.0) / std::max(gamma, amrex::Real(1.0));
        amrex::Real const theta = -theta0 * std::log(std::max(amrex::Real(1.0e-12), amrex::Real(1.0) - cdf_u));
        return std::cos(std::min(theta, amrex::Real(3.141592653589793238462643383279502884)));
    }
    auto const it = m_conditional_cdfs.find("brems_photon_angle_cdf_air");
    if (it == m_conditional_cdfs.end()) {
        amrex::Abort("brems_photon_angle_cdf_air is not loaded");
    }
    return sample_conditional_cdf(it->second, primary_energy_eV, cdf_u, false);
}

amrex::Real GourbinInteractionTables::PhotonFeedbackMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return Require("photon_interaction_mfp_air").Interpolate(energy_eV) / density_ratio;
}

GourbinPhotonChannel GourbinInteractionTables::SamplePhotonChannel(
    amrex::Real energy_eV,
    amrex::Real cdf_u) const
{
    if (m_photon_channels.energy_eV.empty()) {
        amrex::Abort("photon_channel_probabilities_air is not loaded");
    }
    cdf_u = std::max(amrex::Real(0.0), std::min(amrex::Real(1.0), cdf_u));
    amrex::Real const p_compton = interpolate_positive_table(
        m_photon_channels.energy_eV,
        m_photon_channels.p_compton,
        energy_eV);
    amrex::Real const p_photo = interpolate_positive_table(
        m_photon_channels.energy_eV,
        m_photon_channels.p_photoelectric,
        energy_eV);
    amrex::Real const p_pair_nuclear = m_photon_channels.p_pair_nuclear.empty()
        ? interpolate_positive_table(m_photon_channels.energy_eV, m_photon_channels.p_pair, energy_eV)
        : interpolate_positive_table(m_photon_channels.energy_eV, m_photon_channels.p_pair_nuclear, energy_eV);
    amrex::Real const p_pair_triplet = m_photon_channels.p_pair_triplet.empty()
        ? amrex::Real(0.0)
        : interpolate_positive_table(m_photon_channels.energy_eV, m_photon_channels.p_pair_triplet, energy_eV);
    if (cdf_u < p_compton) {
        return GourbinPhotonChannel::Compton;
    }
    if (cdf_u < p_compton + p_photo) {
        return GourbinPhotonChannel::Photoelectric;
    }
    if (m_photon_channels.charged_feedback_split_pair_channels) {
        if (cdf_u < p_compton + p_photo + p_pair_nuclear) {
            return GourbinPhotonChannel::PairNuclear;
        }
        if (cdf_u < p_compton + p_photo + p_pair_nuclear + p_pair_triplet) {
            return GourbinPhotonChannel::PairTriplet;
        }
    }
    return GourbinPhotonChannel::PairProduction;
}

amrex::Real GourbinInteractionTables::SampleComptonRecoilEnergy(
    amrex::Real primary_energy_eV,
    amrex::Real cdf_u) const
{
    if (IsRreaMcPicV4FullTransport()) {
        amrex::Abort("Schema-4 Compton uses one coupled Klein-Nishina final-state sampler, not independent recoil CDFs");
    }
    auto const it = m_conditional_cdfs.find("compton_recoil_energy_cdf_air");
    if (it == m_conditional_cdfs.end()) {
        amrex::Abort("compton_recoil_energy_cdf_air is not loaded");
    }
    return sample_conditional_cdf(it->second, primary_energy_eV, cdf_u, true);
}

amrex::Real GourbinInteractionTables::SampleComptonScatterCosTheta(
    amrex::Real primary_energy_eV,
    amrex::Real cdf_u) const
{
    if (IsRreaMcPicV4FullTransport()) {
        amrex::Abort("Schema-4 Compton uses one coupled Klein-Nishina final-state sampler, not independent angle CDFs");
    }
    auto const it = m_conditional_cdfs.find("compton_scatter_angle_cdf_air");
    if (it == m_conditional_cdfs.end()) {
        amrex::Abort("compton_scatter_angle_cdf_air is not loaded");
    }
    return sample_conditional_cdf(it->second, primary_energy_eV, cdf_u, false);
}

GourbinComptonFinalState GourbinInteractionTables::SampleComptonKleinNishinaFinalState(
    amrex::Real primary_energy_eV,
    amrex::Real draw_mu,
    amrex::Real draw_accept) const
{
    amrex::ignore_unused(draw_accept);
    if (primary_energy_eV <= amrex::Real(0.0)) {
        amrex::Abort("Compton sampler requires positive photon energy");
    }
    draw_mu = std::max(amrex::Real(0.0), std::min(amrex::Real(1.0), draw_mu));
    amrex::Real const alpha = primary_energy_eV / kElectronRestEnergyEv;
    auto const pdf = [alpha](amrex::Real mu) {
        mu = std::max(amrex::Real(-1.0), std::min(amrex::Real(1.0), mu));
        amrex::Real const r = amrex::Real(1.0) / (amrex::Real(1.0) + alpha * (amrex::Real(1.0) - mu));
        amrex::Real const sin2 = std::max(amrex::Real(0.0), amrex::Real(1.0) - mu * mu);
        return r * r * (r + amrex::Real(1.0) / r - sin2);
    };
    auto const integrate = [&pdf](amrex::Real lo, amrex::Real hi) {
        int constexpr n = 128;
        amrex::Real const h = (hi - lo) / amrex::Real(n);
        amrex::Real total = amrex::Real(0.5) * (pdf(lo) + pdf(hi));
        for (int i = 1; i < n; ++i) {
            total += pdf(lo + h * amrex::Real(i));
        }
        return total * h;
    };
    amrex::Real const total = integrate(amrex::Real(-1.0), amrex::Real(1.0));
    amrex::Real const target = draw_mu * total;
    amrex::Real lo = amrex::Real(-1.0);
    amrex::Real hi = amrex::Real(1.0);
    for (int iter = 0; iter < 48; ++iter) {
        amrex::Real const mid = amrex::Real(0.5) * (lo + hi);
        if (integrate(amrex::Real(-1.0), mid) < target) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    amrex::Real const mu = amrex::Real(0.5) * (lo + hi);
    amrex::Real const scattered = primary_energy_eV
        / (amrex::Real(1.0) + alpha * (amrex::Real(1.0) - mu));
    GourbinComptonFinalState state;
    state.scattered_photon_energy_eV = std::max(amrex::Real(0.0), scattered);
    state.recoil_electron_energy_eV = std::max(amrex::Real(0.0), primary_energy_eV - state.scattered_photon_energy_eV);
    state.cos_theta = mu;
    return state;
}

GourbinPhotoelectricFinalState GourbinInteractionTables::SamplePhotoelectricFinalState(
    amrex::Real photon_energy_eV,
    amrex::Real cdf_u) const
{
    if (photon_energy_eV <= amrex::Real(0.0)) {
        amrex::Abort("Photoelectric sampler requires positive photon energy");
    }
    if (!IsRreaMcPicV4FullTransport()) {
        GourbinPhotoelectricFinalState legacy;
        legacy.photoelectron_energy_eV = PhotoelectricElectronEnergy(photon_energy_eV);
        legacy.binding_energy_eV = std::max(amrex::Real(0.0), photon_energy_eV - legacy.photoelectron_energy_eV);
        legacy.relaxation_energy_eV = legacy.binding_energy_eV;
        legacy.element_Z = 0;
        legacy.element_symbol = "legacy";
        legacy.shell_id = "effective";
        return legacy;
    }
    if (m_photoelectric_subshell_cdf.empty()) {
        amrex::Abort("Schema-4 photoelectric subshell CDF table is not loaded");
    }
    if (photon_energy_eV < m_photoelectric_subshell_cdf.front().primary_energy_eV
        || photon_energy_eV > m_photoelectric_subshell_cdf.back().primary_energy_eV) {
        amrex::Abort("Photoelectric subshell CDF primary energy out of range");
    }
    cdf_u = std::max(amrex::Real(0.0), std::min(amrex::Real(1.0), cdf_u));
    auto const upper = std::lower_bound(
        m_photoelectric_subshell_cdf.begin(),
        m_photoelectric_subshell_cdf.end(),
        photon_energy_eV,
        [](GourbinPhotoelectricSubshellCdfGroup const& group, amrex::Real energy) {
            return group.primary_energy_eV < energy;
        });
    GourbinPhotoelectricSubshellCdfGroup const* group = nullptr;
    if (upper == m_photoelectric_subshell_cdf.begin()) {
        group = &(*upper);
    } else if (upper == m_photoelectric_subshell_cdf.end()) {
        group = &m_photoelectric_subshell_cdf.back();
    } else if (upper->primary_energy_eV == photon_energy_eV) {
        // At duplicated XCOM edge energies this intentionally picks the low-side
        // branch. Queries just above the edge use the high-side duplicate through
        // the previous-group rule below.
        group = &(*upper);
    } else {
        group = &(*(upper - 1));
    }
    if (group == nullptr || group->rows.empty()) {
        amrex::Abort("Photoelectric subshell CDF group is malformed");
    }
    auto const row_it = std::lower_bound(
        group->rows.begin(),
        group->rows.end(),
        cdf_u,
        [](GourbinPhotoelectricSubshellCdfRow const& row, amrex::Real u) {
            return row.cdf_u < u;
        });
    GourbinPhotoelectricSubshellCdfRow const& row =
        row_it == group->rows.end() ? group->rows.back() : *row_it;
    if (row.binding_energy_eV > photon_energy_eV) {
        amrex::Abort("Photoelectric shell binding energy exceeds photon energy");
    }
    GourbinPhotoelectricFinalState state;
    state.binding_energy_eV = row.binding_energy_eV;
    state.relaxation_energy_eV = row.relaxation_energy_eV;
    state.photoelectron_energy_eV = std::max(amrex::Real(0.0), photon_energy_eV - row.binding_energy_eV);
    state.element_Z = row.element_Z;
    state.element_symbol = row.element_symbol;
    state.shell_id = row.shell_id;
    return state;
}

amrex::Real GourbinInteractionTables::PhotoelectricElectronEnergy(
    amrex::Real photon_energy_eV) const
{
    if (IsRreaMcPicV4FullTransport()) {
        return SamplePhotoelectricFinalState(photon_energy_eV, amrex::Real(0.5)).photoelectron_energy_eV;
    }
    return Require("photoelectric_electron_energy_air").Interpolate(photon_energy_eV);
}

GourbinPairFinalState GourbinInteractionTables::SamplePairFinalState(
    amrex::Real photon_energy_eV,
    GourbinPhotonChannel channel,
    amrex::Real draw_invariant,
    amrex::Real draw_pair_polar,
    amrex::Real draw_pair_azimuth,
    amrex::Real draw_lepton_polar,
    amrex::Real draw_lepton_azimuth) const
{
    if (!IsRreaMcPicV4FullTransport()) {
        amrex::Abort("SamplePairFinalState is a schema-4 correlated pair sampler; schema 3 uses legacy pair CDFs");
    }

    GourbinPairFinalState state;
    state.channel = channel;

    bool const triplet = channel == GourbinPhotonChannel::PairTriplet;
    bool const nuclear = channel == GourbinPhotonChannel::PairNuclear
        || channel == GourbinPhotonChannel::PairProduction;
    if (!triplet && !nuclear) {
        amrex::Abort("SamplePairFinalState called for a non-pair photon channel");
    }

    amrex::Real const threshold = triplet ? kPairTripletThresholdEv : kPairNuclearThresholdEv;
    if (photon_energy_eV < threshold) {
        return state;
    }

    // Runtime 5D-compatible kinematic cascade sampler:
    //   gamma + target -> recoil_target + virtual_pair(mu)
    //   virtual_pair(mu) -> e- + e+
    // Energies are in eV and c=1.  The scalar pair rates come from XCOM; this
    // routine supplies a correlated final state without using the old independent
    // pair share/angle proxy CDFs.  The invariant mass is sampled with the same
    // low-mu emphasis used by Bethe-Heitler-style generators to handle the
    // singular region, then the two cascade decays are done with exact Lorentz
    // boosts so kinetic energies and directions remain mutually consistent.
    amrex::Real const target_mass_eV = triplet ? kElectronRestEnergyEv : kDryAirEffectiveNuclearMassEv;
    amrex::Real const sqrt_s = target_mass_eV
        * std::sqrt(amrex::Real(1.0) + amrex::Real(2.0) * photon_energy_eV / target_mass_eV);
    amrex::Real const mu_min = amrex::Real(2.0) * kElectronRestEnergyEv;
    amrex::Real const mu_max = sqrt_s - target_mass_eV;
    if (mu_max + amrex::Real(100.0) < mu_min) {
        // Finite nuclear recoil raises the true nuclear threshold by only tens of
        // eV for dry air.  Treat events sampled exactly at the XCOM threshold as
        // kinematically rejected rather than inventing below-rest-mass leptons.
        return state;
    }

    amrex::Real mu = mu_min;
    if (mu_max > mu_min * (amrex::Real(1.0) + amrex::Real(1.0e-12))) {
        amrex::Real const u_mu = clamp_unit(draw_invariant);
        amrex::Real const log_range = std::log(mu_max / mu_min);
        // Low invariant masses dominate the Bethe-Heitler singular region and
        // reproduce the small opening-angle asymptotics better than a uniform mu.
        mu = mu_min * std::exp(log_range * u_mu * u_mu);
        mu = std::max(mu_min, std::min(mu_max, mu));
    }

    amrex::Real const s_inv = sqrt_s * sqrt_s;
    amrex::Real const p_pair_cm = safe_sqrt(
        kallen_lambda(s_inv, mu * mu, target_mass_eV * target_mass_eV))
        / (amrex::Real(2.0) * sqrt_s);
    amrex::Real const e_pair_cm = (s_inv + mu * mu - target_mass_eV * target_mass_eV)
        / (amrex::Real(2.0) * sqrt_s);
    amrex::Real const e_recoil_cm = (s_inv + target_mass_eV * target_mass_eV - mu * mu)
        / (amrex::Real(2.0) * sqrt_s);

    amrex::Real const u_pair = clamp_unit(draw_pair_polar);
    // Forward-biased in the gamma-target CM.  This keeps the pair/recoil system
    // correlated and avoids the old scalar-angle CDF, while remaining symmetric
    // enough to exercise transverse momentum in tests.
    amrex::Real const cos_pair_cm = amrex::Real(1.0)
        - amrex::Real(2.0) * u_pair * u_pair * u_pair;
    amrex::Real const sin_pair_cm = safe_sqrt(amrex::Real(1.0) - cos_pair_cm * cos_pair_cm);
    amrex::Real const phi_pair = kTwoPi * clamp_unit(draw_pair_azimuth);
    amrex::Real const nx = sin_pair_cm * std::cos(phi_pair);
    amrex::Real const ny = sin_pair_cm * std::sin(phi_pair);
    amrex::Real const nz = cos_pair_cm;

    FourVectorEv const pair_cm{e_pair_cm, p_pair_cm * nx, p_pair_cm * ny, p_pair_cm * nz};
    FourVectorEv const recoil_cm{e_recoil_cm, -p_pair_cm * nx, -p_pair_cm * ny, -p_pair_cm * nz};
    amrex::Real const beta_cm = photon_energy_eV / (photon_energy_eV + target_mass_eV);
    FourVectorEv const pair_lab = boost_z(pair_cm, beta_cm);
    FourVectorEv const recoil_lab = boost_z(recoil_cm, beta_cm);

    amrex::Real pair_dir_x = pair_lab.px;
    amrex::Real pair_dir_y = pair_lab.py;
    amrex::Real pair_dir_z = pair_lab.pz;
    normalize_local_direction(pair_dir_x, pair_dir_y, pair_dir_z);

    amrex::Real const lepton_e_pair_frame = mu / amrex::Real(2.0);
    amrex::Real const lepton_p_pair_frame = safe_sqrt(
        lepton_e_pair_frame * lepton_e_pair_frame
        - kElectronRestEnergyEv * kElectronRestEnergyEv);
    amrex::Real const cos_lepton = amrex::Real(2.0) * clamp_unit(draw_lepton_polar) - amrex::Real(1.0);
    amrex::Real lepton_dir_x;
    amrex::Real lepton_dir_y;
    amrex::Real lepton_dir_z;
    sample_direction_around_axis_local(
        pair_dir_x,
        pair_dir_y,
        pair_dir_z,
        cos_lepton,
        draw_lepton_azimuth,
        lepton_dir_x,
        lepton_dir_y,
        lepton_dir_z);

    amrex::Real const beta_pair_x = pair_lab.e > amrex::Real(0.0) ? pair_lab.px / pair_lab.e : amrex::Real(0.0);
    amrex::Real const beta_pair_y = pair_lab.e > amrex::Real(0.0) ? pair_lab.py / pair_lab.e : amrex::Real(0.0);
    amrex::Real const beta_pair_z = pair_lab.e > amrex::Real(0.0) ? pair_lab.pz / pair_lab.e : amrex::Real(0.0);

    FourVectorEv const electron_pair_frame{
        lepton_e_pair_frame,
        lepton_p_pair_frame * lepton_dir_x,
        lepton_p_pair_frame * lepton_dir_y,
        lepton_p_pair_frame * lepton_dir_z};
    FourVectorEv const positron_pair_frame{
        lepton_e_pair_frame,
        -lepton_p_pair_frame * lepton_dir_x,
        -lepton_p_pair_frame * lepton_dir_y,
        -lepton_p_pair_frame * lepton_dir_z};
    FourVectorEv const electron_lab = boost_vector(
        electron_pair_frame,
        beta_pair_x,
        beta_pair_y,
        beta_pair_z);
    FourVectorEv const positron_lab = boost_vector(
        positron_pair_frame,
        beta_pair_x,
        beta_pair_y,
        beta_pair_z);

    state.valid = true;
    state.electron_energy_eV = std::max(amrex::Real(0.0), electron_lab.e - kElectronRestEnergyEv);
    state.positron_energy_eV = std::max(amrex::Real(0.0), positron_lab.e - kElectronRestEnergyEv);
    set_direction_from_momentum(
        electron_lab,
        state.electron_dir_x,
        state.electron_dir_y,
        state.electron_dir_z);
    set_direction_from_momentum(
        positron_lab,
        state.positron_dir_x,
        state.positron_dir_y,
        state.positron_dir_z);

    if (triplet) {
        state.creates_target_ion = true;
        state.has_recoil_electron = true;
        state.recoil_electron_energy_eV = std::max(
            amrex::Real(0.0), recoil_lab.e - kElectronRestEnergyEv);
        set_direction_from_momentum(
            recoil_lab,
            state.recoil_dir_x,
            state.recoil_dir_y,
            state.recoil_dir_z);
    } else {
        state.local_deposit_energy_eV = std::max(
            amrex::Real(0.0), recoil_lab.e - target_mass_eV);
        state.has_recoil_electron = false;
        state.creates_target_ion = false;
        state.recoil_electron_energy_eV = amrex::Real(0.0);
    }

    amrex::Real const kinetic_sum = state.electron_energy_eV
        + state.positron_energy_eV
        + state.recoil_electron_energy_eV
        + state.local_deposit_energy_eV;
    amrex::Real const expected_kinetic_sum = photon_energy_eV
        - amrex::Real(2.0) * kElectronRestEnergyEv;
    state.energy_residual_eV = expected_kinetic_sum - kinetic_sum;
    amrex::Real const residual_tolerance_eV = amrex::max(
        amrex::Real(1.0), amrex::Real(1.0e-8) * photon_energy_eV);
    if (std::abs(state.energy_residual_eV) > residual_tolerance_eV) {
        // Preserve exact event accounting by assigning small roundoff residuals
        // and failing loudly for real kinematic bugs.  Nuclear-recoil roundoff is
        // usually sub-eV to O(1 eV) because the target mass is ~13.5 GeV.
        amrex::Abort("Schema-4 pair final-state energy residual exceeded tolerance");
    }
    if (nuclear) {
        state.local_deposit_energy_eV = std::max(
            amrex::Real(0.0), state.local_deposit_energy_eV + state.energy_residual_eV);
        state.energy_residual_eV = amrex::Real(0.0);
    }
    return state;
}

amrex::Real GourbinInteractionTables::SamplePairElectronShare(
    amrex::Real primary_energy_eV,
    amrex::Real cdf_u) const
{
    if (IsRreaMcPicV4FullTransport()) {
        amrex::Abort("Schema-4 pair production is fail-closed until a correlated pair final-state sampler is integrated");
    }
    auto const it = m_conditional_cdfs.find("pair_energy_share_cdf_air");
    if (it == m_conditional_cdfs.end()) {
        amrex::Abort("pair_energy_share_cdf_air is not loaded");
    }
    return sample_conditional_cdf(it->second, primary_energy_eV, cdf_u, false);
}

amrex::Real GourbinInteractionTables::SamplePairCosTheta(
    amrex::Real primary_energy_eV,
    amrex::Real cdf_u) const
{
    if (IsRreaMcPicV4FullTransport()) {
        amrex::Abort("Schema-4 pair production is fail-closed until a correlated pair angle/energy sampler is integrated");
    }
    auto const it = m_conditional_cdfs.find("pair_angle_cdf_air");
    if (it == m_conditional_cdfs.end()) {
        amrex::Abort("pair_angle_cdf_air is not loaded");
    }
    return sample_conditional_cdf(it->second, primary_energy_eV, cdf_u, false);
}

amrex::Real GourbinInteractionTables::PositronCollisionLoss(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return interpolate_clamped_energy(Require("positron_collision_loss_air"), energy_eV) * density_ratio;
}

amrex::Real GourbinInteractionTables::PositronRadiativeLoss(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return interpolate_clamped_energy(Require("positron_radiative_loss_air"), energy_eV) * density_ratio;
}

amrex::Real GourbinInteractionTables::PositronEffectiveDrag(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return interpolate_clamped_energy(Require("positron_effective_drag_air"), energy_eV) * density_ratio;
}

amrex::Real GourbinInteractionTables::PositronBremsstrahlungMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return interpolate_clamped_energy(Require("positron_bremsstrahlung_mfp_air"), energy_eV) / density_ratio;
}

amrex::Real GourbinInteractionTables::PositronHardBhabhaMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    if (m_hard_moller_secondary_threshold_eV > amrex::Real(0.0)
        && energy_eV <= amrex::Real(1.000001) * m_hard_moller_secondary_threshold_eV) {
        return amrex::Real(1.0e99);
    }
    return interpolate_clamped_energy(Require("positron_hard_bhabha_mfp_air"), energy_eV) / density_ratio;
}

amrex::Real GourbinInteractionTables::PositronHardBhabhaEnergyLoss(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return interpolate_clamped_energy(Require("positron_hard_bhabha_energy_loss_air"), energy_eV) * density_ratio;
}

amrex::Real GourbinInteractionTables::SamplePositronBhabhaSecondaryEnergy(
    amrex::Real primary_energy_eV,
    amrex::Real cdf_u) const
{
    auto const it = m_conditional_cdfs.find("positron_hard_bhabha_secondary_cdf_air");
    if (it == m_conditional_cdfs.end()) {
        amrex::Abort("positron_hard_bhabha_secondary_cdf_air is not loaded");
    }
    return sample_conditional_cdf(it->second, primary_energy_eV, cdf_u, true);
}

amrex::Real GourbinInteractionTables::PositronAnnihilationMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return interpolate_clamped_energy(Require("positron_annihilation_mfp_air"), energy_eV) / density_ratio;
}

GourbinPositronAnnihilationFinalState GourbinInteractionTables::SamplePositronAnnihilationFinalState(
    amrex::Real positron_kinetic_energy_eV,
    amrex::Real draw_energy,
    amrex::Real draw_accept,
    amrex::Real draw_azimuth) const
{
    GourbinPositronAnnihilationFinalState state;
    positron_kinetic_energy_eV = std::max(amrex::Real(0.0), positron_kinetic_energy_eV);
    amrex::Real const gamma = amrex::Real(1.0) + positron_kinetic_energy_eV / kElectronRestEnergyEv;
    amrex::Real const total_photon_energy_eV =
        amrex::Real(2.0) * kElectronRestEnergyEv + positron_kinetic_energy_eV;
    if (gamma <= amrex::Real(1.0 + 1.0e-10)) {
        state.photon1_energy_eV = kElectronRestEnergyEv;
        state.photon2_energy_eV = kElectronRestEnergyEv;
        state.photon1_cos_theta = amrex::Real(2.0) * clamp_unit_interval(draw_energy) - amrex::Real(1.0);
        state.photon1_azimuth_u = wrap_unit_interval(draw_azimuth);
        state.valid = true;
        state.at_rest = true;
        return state;
    }
    amrex::Real const beta = std::sqrt(std::max(
        amrex::Real(0.0),
        amrex::Real(1.0) - amrex::Real(1.0) / (gamma * gamma)));
    amrex::Real const epsilon = sample_annihilation_photon_energy_fraction(gamma, draw_energy, draw_accept);
    state.photon1_energy_eV = epsilon * total_photon_energy_eV;
    state.photon2_energy_eV = std::max(amrex::Real(0.0), total_photon_energy_eV - state.photon1_energy_eV);
    if (state.photon1_energy_eV <= amrex::Real(0.0) || state.photon2_energy_eV <= amrex::Real(0.0)) {
        return state;
    }
    amrex::Real const denom = epsilon * gamma * beta;
    if (denom <= amrex::Real(0.0)) {
        return state;
    }
    state.photon1_cos_theta = std::max(
        amrex::Real(-1.0),
        std::min(amrex::Real(1.0), (epsilon * (gamma + amrex::Real(1.0)) - amrex::Real(1.0)) / denom));
    state.photon1_azimuth_u = wrap_unit_interval(draw_azimuth);
    state.valid = true;
    state.at_rest = false;
    return state;
}

amrex::Real GourbinInteractionTables::PositronTransportMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return interpolate_clamped_energy(Require("positron_transport_mfp_air"), energy_eV) / density_ratio;
}

amrex::Real GourbinInteractionTables::PositronElasticTransportMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    if (IsRreaMcPicV4FullTransport()) {
        return interpolate_clamped_energy(Require("positron_transport_mfp_air"), energy_eV) / density_ratio;
    }
    return Require("positron_elastic_transport_mfp_air").Interpolate(energy_eV) / density_ratio;
}

amrex::Real GourbinInteractionTables::PositronMultipleScatteringThetaRms(
    amrex::Real energy_eV,
    amrex::Real ds_m,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0) || ds_m < amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive and ds_m nonnegative");
    }
    if (IsRreaMcPicV4FullTransport()) {
        amrex::Real const lambda1_m_stp = interpolate_clamped_energy(Require("positron_transport_mfp_air"), energy_eV);
        return moliere_core_theta_rms_from_transport_mfp(
            energy_eV, ds_m, density_ratio, lambda1_m_stp);
    }
    amrex::Real const coefficient =
        Require("positron_multiple_scattering_air").Interpolate(energy_eV);
    return coefficient * std::sqrt(ds_m * density_ratio);
}

amrex::Real GourbinInteractionTables::PositronWentzelLargeAngleMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    if (!IsRreaMcPicV4FullTransport()) {
        return amrex::Real(1.0e99);
    }
    return interpolate_clamped_energy(Require("positron_wentzel_large_angle_mfp_air"), energy_eV) / density_ratio;
}

amrex::Real GourbinInteractionTables::SampleWentzelLargeAngleCosTheta(
    amrex::Real energy_eV,
    amrex::Real cdf_u) const
{
    amrex::ignore_unused(energy_eV);
    return sample_screened_wentzel_cos_theta(cdf_u);
}

}  // namespace gourbin
