#include "rrea/RreaInteractionTables.H"
#include "rrea/RreaConstants.H"
#include "rrea/RreaUniformStream.H"
#include "rrea/RreaDebugOptions.H"

#include <AMReX.H>
#include <AMReX_BLassert.H>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>
#include <filesystem>

namespace rrea {

std::string rrea_sha256_bytes(std::string data);

namespace {

constexpr amrex::Real kElectronRestEnergyEv = amrex::Real(rrea::me_c2_eV);
constexpr amrex::Real kPairNuclearThresholdEv = amrex::Real(2.0) * kElectronRestEnergyEv;
constexpr amrex::Real kPairTripletThresholdEv = amrex::Real(4.0) * kElectronRestEnergyEv;
constexpr amrex::Real kTwoPi = amrex::Real(6.283185307179586476925286766559);
constexpr amrex::Real kOption4GsWentzelTransitionEv = amrex::Real(1.0e8);
constexpr amrex::Real kGsFewCollisionThresholdN = amrex::Real(10.0);
constexpr amrex::Real kGsIsotropicAboveN = amrex::Real(1.0e5);
constexpr char kOption4GsBranch[] = "goudsmit_saunderson_option4";
constexpr char kOption4GsModel[] = "G4GoudsmitSaundersonMscModel";
constexpr char kOption4WentzelBranch[] = "wentzel_vi_option4";
constexpr char kOption4WentzelModel[] = "G4WentzelVIModel";
constexpr char kOption4TransitionPolicy[] =
    "goudsmit_saunderson_at_or_below_transition_wentzel_vi_above";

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
    // 2026-07 scattering-review fix (annihilation_heitler_sampler_fix, audit
    // F11).  The previous version had two defects: (a) the support used the
    // LAB beta instead of the CM beta, so half of the draws were
    // kinematically impossible and were clamped downstream (breaking
    // momentum conservation), and (b) the rejection kernel collapsed
    // algebraically to the constant 1+2*gamma (1/(e(1-e)) == 1/e + 1/(1-e)),
    // so the acceptance test never fired and the sampled spectrum was a pure
    // 1/eps distribution instead of Heitler.
    //
    // This version samples the exact Heitler spectrum
    //   f(eps) ~ (1/eps) * g(eps),  g(eps) = 1 + 2g/(g+1)^2 - eps
    //                                        - 1/((g+1)^2 eps)
    // over the physical support eps in [.5(1-b_cm), .5(1+b_cm)],
    // b_cm = sqrt((g-1)/(g+1)), by deterministic bisection on the analytic
    // antiderivative F(eps) = a ln eps - eps + 1/((g+1)^2 eps),
    // a = 1 + 2g/(g+1)^2.  Only draw_energy is consumed; draw_accept is
    // retained for RNG-stream layout compatibility.
    amrex::ignore_unused(draw_accept);
    if (gamma <= amrex::Real(1.0 + 1.0e-12)) {
        return amrex::Real(0.5);
    }
    amrex::Real const beta_cm = std::sqrt(std::max(
        amrex::Real(0.0),
        (gamma - amrex::Real(1.0)) / (gamma + amrex::Real(1.0))));
    amrex::Real const eps_min = amrex::Real(0.5) * (amrex::Real(1.0) - beta_cm);
    amrex::Real const eps_max = amrex::Real(0.5) * (amrex::Real(1.0) + beta_cm);
    amrex::Real const u = clamp_unit_interval(draw_energy);
    amrex::Real const gp1 = gamma + amrex::Real(1.0);
    amrex::Real const a = amrex::Real(1.0) + amrex::Real(2.0) * gamma / (gp1 * gp1);
    auto antiderivative = [a, gp1](amrex::Real e) {
        return a * std::log(e) - e + amrex::Real(1.0) / (gp1 * gp1 * e);
    };
    amrex::Real const f_lo = antiderivative(eps_min);
    amrex::Real const f_hi = antiderivative(eps_max);
    amrex::Real const span = f_hi - f_lo;
    if (!(span > amrex::Real(0.0))) {
        return amrex::Real(0.5);
    }
    amrex::Real const target = f_lo + u * span;
    amrex::Real lo = eps_min;
    amrex::Real hi = eps_max;
    for (int iter = 0; iter < 64; ++iter) {
        amrex::Real const mid = amrex::Real(0.5) * (lo + hi);
        if (antiderivative(mid) < target) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return std::max(eps_min, std::min(eps_max, amrex::Real(0.5) * (lo + hi)));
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
    if (ds_m <= amrex::Real(0.0)
        || density_ratio <= amrex::Real(0.0)
        || transport_mfp_m_stp <= amrex::Real(0.0)) {
        return amrex::Real(0.0);
    }
    amrex::Real const x_over_lambda = ds_m * density_ratio / transport_mfp_m_stp;
    if (x_over_lambda <= amrex::Real(0.0)) {
        return amrex::Real(0.0);
    }
    // 2026-07 scattering-review fix (highland_log_argument_fix, audit F10):
    // sqrt(x/lambda1) is exactly the projected Highland theta0
    // (13.6 MeV/(beta p c)) sqrt(x_eff/X0), but the Lynch-Dahl log correction
    // must be evaluated at x_eff/(X0 beta^2), NOT at x/lambda1.  Since
    // lambda1 = (beta p c / 13.6 MeV)^2 X0, the correct argument is
    //   x_eff/(X0 beta^2) = (x/lambda1) * (p c / 13.6 MeV)^2.
    // The wrong argument made angular diffusion 25-40 percent too strong at
    // 0.3-1 MeV and ~14 percent too weak at 100 MeV (validated against
    // GEANT4 Goudsmit-Saunderson slab benchmarks, harness stage B4).
    auto const beta_pc = beta_pc_MeV_local(kinetic_energy_eV);
    amrex::Real const pc_mev = beta_pc.second;
    amrex::Real const log_arg = x_over_lambda
        * (pc_mev / amrex::Real(13.6)) * (pc_mev / amrex::Real(13.6));
    amrex::Real const log_correction = amrex::max(
        amrex::Real(0.25),
        amrex::Real(1.0)
            + amrex::Real(0.038)
                * std::log(std::max(log_arg, amrex::Real(1.0e-30))));
    // Gaussian small-angle multiple scattering is invalid once the step rms
    // approaches a radian (e.g. ~100 keV electrons over production substeps);
    // cap at 1 rad as an isotropization guard.
    return std::min(std::sqrt(x_over_lambda) * log_correction, amrex::Real(1.0));
}

amrex::Real mean_free_path_from_inverse_length(amrex::Real inverse_length_per_m)
{
    if (!std::isfinite(static_cast<double>(inverse_length_per_m))
        || inverse_length_per_m < amrex::Real(0.0)) {
        amrex::Abort("RREA process inverse length must be finite and nonnegative");
    }
    return inverse_length_per_m > amrex::Real(0.0)
        ? amrex::Real(1.0) / inverse_length_per_m
        : amrex::Real(1.0e99);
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

std::array<char const*, 9> const kForbiddenRuntimeProxyFiles = {
    "compton_recoil_energy_cdf_air.csv",
    "compton_scatter_angle_cdf_air.csv",
    "pair_energy_share_cdf_air.csv",
    "pair_angle_cdf_air.csv",
    "photoelectric_electron_energy_air.csv",
    "electron_elastic_transport_mfp_air.csv",
    "positron_elastic_transport_mfp_air.csv",
    "electron_wentzel_large_angle_mfp_air.csv",
    "positron_wentzel_large_angle_mfp_air.csv",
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

std::array<amrex::Real, 2> json_number_pair(
    std::string const& object,
    std::string const& key)
{
    std::string const quoted_key = "\"" + key + "\"";
    std::size_t pos = object.find(quoted_key);
    if (pos == std::string::npos) {
        throw std::runtime_error("Missing manifest numeric-pair key: " + key);
    }
    pos = object.find(':', pos + quoted_key.size());
    if (pos == std::string::npos) {
        throw std::runtime_error("Malformed manifest numeric-pair key: " + key);
    }
    std::size_t const begin = object.find('[', pos);
    std::size_t const end = begin == std::string::npos
        ? std::string::npos
        : object.find(']', begin + 1);
    if (begin == std::string::npos || end == std::string::npos) {
        throw std::runtime_error("Malformed manifest numeric-pair value: " + key);
    }
    auto const cells = split_csv_line(object.substr(begin + 1, end - begin - 1));
    if (cells.size() != 2U) {
        throw std::runtime_error("Manifest numeric-pair must have exactly two values: " + key);
    }
    std::array<amrex::Real, 2> result{
        parse_number<amrex::Real>(cells[0], key),
        parse_number<amrex::Real>(cells[1], key)};
    if (!std::isfinite(static_cast<double>(result[0]))
        || !std::isfinite(static_cast<double>(result[1]))
        || !(result[0] > amrex::Real(0.0))
        || !(result[1] > result[0])) {
        throw std::runtime_error(
            "Manifest numeric-pair must be finite, positive, and increasing: " + key);
    }
    return result;
}

amrex::Vector<amrex::Real> json_number_array(
    std::string const& object,
    std::string const& key)
{
    std::string const quoted_key = "\"" + key + "\"";
    std::size_t pos = object.find(quoted_key);
    if (pos == std::string::npos) {
        throw std::runtime_error("Missing manifest numeric-array key: " + key);
    }
    pos = object.find(':', pos + quoted_key.size());
    std::size_t const begin = pos == std::string::npos
        ? std::string::npos : object.find('[', pos);
    std::size_t const end = begin == std::string::npos
        ? std::string::npos : object.find(']', begin + 1);
    if (begin == std::string::npos || end == std::string::npos) {
        throw std::runtime_error("Malformed manifest numeric-array value: " + key);
    }
    auto const cells = split_csv_line(object.substr(begin + 1, end - begin - 1));
    if (cells.empty() || (cells.size() == 1U && cells.front().empty())) {
        throw std::runtime_error("Manifest numeric array is empty: " + key);
    }
    amrex::Vector<amrex::Real> result;
    result.reserve(cells.size());
    for (std::string const& cell : cells) {
        amrex::Real const value = parse_number<amrex::Real>(cell, key);
        if (!std::isfinite(static_cast<double>(value))) {
            throw std::runtime_error("Manifest numeric array is non-finite: " + key);
        }
        result.push_back(value);
    }
    return result;
}

std::string json_object_or_empty(std::string const& object, std::string const& key)
{
    std::string const quoted_key = "\"" + key + "\"";
    std::size_t pos = object.find(quoted_key);
    if (pos == std::string::npos) {
        return {};
    }
    pos = object.find(':', pos + quoted_key.size());
    if (pos == std::string::npos) {
        throw std::runtime_error("Malformed manifest object key: " + key);
    }
    pos = object.find('{', pos);
    if (pos == std::string::npos) {
        throw std::runtime_error("Malformed manifest object value: " + key);
    }

    int depth = 0;
    bool in_quotes = false;
    bool escaped = false;
    for (std::size_t i = pos; i < object.size(); ++i) {
        char const c = object[i];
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
            ++depth;
        } else if (c == '}') {
            --depth;
            if (depth == 0) {
                return object.substr(pos, i - pos + 1);
            }
        }
        if (depth < 0) {
            throw std::runtime_error("Malformed manifest object braces: " + key);
        }
    }
    throw std::runtime_error("Unterminated manifest object value: " + key);
}

amrex::Vector<std::string> json_array_objects(
    std::string const& text, std::string const& key, bool require_nonempty = true)
{
    auto const tables_pos = text.find("\"" + key + "\"");
    if (tables_pos == std::string::npos) {
        throw std::runtime_error("JSON object missing " + key + " array");
    }
    auto const array_begin = text.find('[', tables_pos);
    if (array_begin == std::string::npos) {
        throw std::runtime_error("JSON object has malformed " + key + " array");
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
        throw std::runtime_error("JSON object has malformed " + key + " array");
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
            throw std::runtime_error("JSON object has malformed " + key + " object braces");
        }
    }
    if (depth != 0 || (require_nonempty && objects.empty())) {
        throw std::runtime_error("JSON object has no complete " + key + " objects");
    }
    return objects;
}

amrex::Vector<std::string> table_objects(std::string const& text)
{
    return json_array_objects(text, "tables");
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

RreaInteractionTable load_table(
    std::filesystem::path const& manifest_dir,
    std::string const& object,
    std::string const& x_column = "energy_eV")
{
    std::string actual_x_column = json_string_or_empty(object, "x_column");
    if (actual_x_column.empty()) {
        actual_x_column = x_column;
    }
    RreaInteractionTable table;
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
    if (table.extrapolation != "forbidden") {
        throw std::runtime_error(
            "Interaction table extrapolation must be 'forbidden': " + table.name);
    }
    if (table.interpolation != "loglog_linear"
        && table.interpolation != "loglog_positive_with_zero_threshold"
        && table.interpolation != "logx_linear"
        && table.interpolation != "linear") {
        throw std::runtime_error(
            "Unsupported interaction-table interpolation '" + table.interpolation
            + "' for " + table.name);
    }
    bool const allow_duplicate_energy =
        table.name == "photon_interaction_mfp_air"
        || json_bool_or_default(object, "allow_duplicate_x", false);
    if (json_bool_or_default(object, "allow_duplicate_x", false)
        && json_string_or_empty(object, "duplicate_x_exact_policy")
            != "low_side_at_exact_edge_high_side_immediately_above") {
        throw std::runtime_error(
            "Duplicate-edge table must declare the exact-query one-sided policy: "
            + table.name);
    }

    std::string const actual_sha = RreaSha256File(table.path);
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
        if (!std::isfinite(static_cast<double>(table.energy_eV[i]))
            || !std::isfinite(static_cast<double>(table.values[i]))
            || table.energy_eV[i] <= amrex::Real(0.0)
            || table.values[i] < amrex::Real(0.0)
            || (table.interpolation == "loglog_linear"
                && table.values[i] <= amrex::Real(0.0))) {
            throw std::runtime_error(
                "Interaction table energies must be positive and values finite/nonnegative "
                "(strictly positive for loglog_linear): " + table.path);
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

amrex::Vector<RreaConditionalCdfGroup> load_conditional_cdf(
    std::filesystem::path const& manifest_dir,
    std::string const& object,
    std::string const& primary_column,
    std::string const& value_column)
{
    std::string const table_name = json_string(object, "name");
    std::filesystem::path const path = manifest_dir / json_string(object, "path");
    std::string const expected_sha = json_string(object, "sha256");
    std::string const actual_sha = RreaSha256File(path.string());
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

    amrex::Vector<RreaConditionalCdfGroup> groups;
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
        if (!std::isfinite(static_cast<double>(primary))
            || !(primary > amrex::Real(0.0))) {
            throw std::runtime_error(
                "Conditional CDF primary energies must be finite and positive: "
                + path.string());
        }
        if (!std::isfinite(static_cast<double>(cdf))
            || cdf < amrex::Real(0.0) || cdf > amrex::Real(1.0)) {
            throw std::runtime_error(
                "Conditional CDF probability nodes must be finite and in [0,1]: "
                + path.string());
        }
        if (!std::isfinite(static_cast<double>(value))
            || value < amrex::Real(0.0)) {
            throw std::runtime_error(
                "Conditional inverse-CDF sampled values must be finite and nonnegative: "
                + path.string());
        }
        if (groups.empty() || groups.back().primary_energy_eV != primary) {
            if (!groups.empty() && primary <= groups.back().primary_energy_eV) {
                throw std::runtime_error(
                    "Conditional CDF primary-energy groups must be strictly increasing: "
                    + path.string());
            }
            groups.push_back(RreaConditionalCdfGroup{});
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
    ValidateRreaConditionalCdfGroups(groups, path.string());
    return groups;
}

// --- GS / Wentzel elastic table loaders and samplers -------------------------

// Strict semi-log-x interpolation for the elastic MFP tables.
// (The former name "loglog" was a misnomer -- y is linear, only x is logarithmic;
// numerics unchanged.)
amrex::Real interp_semilogx_strict(
    amrex::Vector<amrex::Real> const& x,
    amrex::Vector<amrex::Real> const& y,
    amrex::Real q)
{
    if (x.size() < 2) {
        return y.empty() ? amrex::Real(0.0) : y.front();
    }
    if (!std::isfinite(static_cast<double>(q)) || q < x.front() || q > x.back()) {
        amrex::Abort("RREA elastic-table query is outside its inclusive energy range");
    }
    if (q == x.front()) return y.front();
    if (q == x.back()) return y.back();
    auto const upper = std::lower_bound(x.begin(), x.end(), q);
    std::size_t const hi = static_cast<std::size_t>(std::distance(x.begin(), upper));
    std::size_t const lo = hi - 1U;
    // Node-exact fast path (every other interpolator here has one).  Without
    // it a query at the nextafter side of a sub-ulp anchor pair (the exact
    // 1e8 GS/Wentzel transition rows in the elastic tables) divides by a
    // ZERO log-segment width -- log(1e8) and log(nextafter(1e8)) are the
    // same double -- and returned -nan (v10 bundles 1553068/69).
    if (x[hi] == q) return y[hi];
    amrex::Real const t = (std::log(q) - std::log(x[lo])) / (std::log(x[hi]) - std::log(x[lo]));
    return y[lo] + t * (y[hi] - y[lo]);
}

RreaElasticMfpTable load_elastic_mfp_table(
    std::filesystem::path const& manifest_dir, std::string const& object)
{
    std::string const table_name = json_string(object, "name");
    std::filesystem::path const path = manifest_dir / json_string(object, "path");
    std::string const expected_sha = json_string(object, "sha256");
    std::string const actual_sha = RreaSha256File(path.string());
    if (actual_sha != expected_sha) {
        throw std::runtime_error("Interaction table SHA256 mismatch for " + table_name
            + ": expected " + expected_sha + " got " + actual_sha);
    }
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Could not open elastic MFP table: " + path.string());
    std::string header_line;
    if (!std::getline(input, header_line)) {
        throw std::runtime_error("Empty elastic MFP table: " + path.string());
    }
    auto const headers = split_csv_line(header_line);
    auto col = [&](char const* name) {
        auto it = std::find(headers.begin(), headers.end(), name);
        if (it == headers.end()) {
            throw std::runtime_error(std::string("Elastic MFP table missing column ") + name
                + ": " + path.string());
        }
        return static_cast<int>(std::distance(headers.begin(), it));
    };
    int const e_col = col("primary_energy_eV");
    int const l_col = col("elastic_mfp_m_stp");
    int const eta_col = col("screening_eta");
    int const t_col = col("transport_mfp_m_stp");
    RreaElasticMfpTable tab;
    std::string line;
    while (std::getline(input, line)) {
        if (trim(line).empty() || trim(line).front() == '#') continue;
        auto const row = split_csv_line(line);
        if (static_cast<int>(row.size()) <= std::max({e_col, l_col, eta_col, t_col})) continue;
        tab.energy_eV.push_back(parse_number<amrex::Real>(row[e_col], "primary_energy_eV"));
        tab.elastic_mfp_m_stp.push_back(parse_number<amrex::Real>(row[l_col], "elastic_mfp_m_stp"));
        tab.screening_eta.push_back(parse_number<amrex::Real>(row[eta_col], "screening_eta"));
        tab.transport_mfp_m_stp.push_back(parse_number<amrex::Real>(row[t_col], "transport_mfp_m_stp"));
    }
    if (tab.energy_eV.size() < 2) {
        throw std::runtime_error("Elastic MFP table needs at least two rows: " + path.string());
    }
    for (std::size_t i = 0; i < tab.energy_eV.size(); ++i) {
        if (!std::isfinite(static_cast<double>(tab.energy_eV[i]))
            || !std::isfinite(static_cast<double>(tab.elastic_mfp_m_stp[i]))
            || !std::isfinite(static_cast<double>(tab.screening_eta[i]))
            || !std::isfinite(static_cast<double>(tab.transport_mfp_m_stp[i]))
            || !(tab.energy_eV[i] > amrex::Real(0.0))
            || !(tab.elastic_mfp_m_stp[i] > amrex::Real(0.0))
            || !(tab.screening_eta[i] > amrex::Real(0.0))
            || !(tab.transport_mfp_m_stp[i] > amrex::Real(0.0))
            || (i > 0 && !(tab.energy_eV[i] > tab.energy_eV[i - 1]))) {
            throw std::runtime_error(
                "Elastic parameter table values must be finite/positive with "
                "strictly increasing energy: " + path.string());
        }
    }
    return tab;
}

RreaGsAngleTable load_gs_angle_table(
    std::filesystem::path const& manifest_dir, std::string const& object)
{
    std::string const table_name = json_string(object, "name");
    std::filesystem::path const path = manifest_dir / json_string(object, "path");
    std::string const expected_sha = json_string(object, "sha256");
    std::string const actual_sha = RreaSha256File(path.string());
    if (actual_sha != expected_sha) {
        throw std::runtime_error("Interaction table SHA256 mismatch for " + table_name
            + ": expected " + expected_sha + " got " + actual_sha);
    }
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Could not open elastic angle CDF table: " + path.string());
    std::string header_line;
    if (!std::getline(input, header_line)) {
        throw std::runtime_error("Empty elastic angle CDF table: " + path.string());
    }
    auto const headers = split_csv_line(header_line);
    auto col = [&](char const* name) {
        auto it = std::find(headers.begin(), headers.end(), name);
        if (it == headers.end()) {
            throw std::runtime_error(std::string("Elastic angle CDF table missing column ") + name
                + ": " + path.string());
        }
        return static_cast<int>(std::distance(headers.begin(), it));
    };
    int const e_col = col("primary_energy_eV");
    int const p_col = col("path_over_elastic_mfp");
    int const u_col = col("cdf");
    int const x_col = col("one_minus_cos_theta");
    // energy -> path -> ordered (u, one_minus_cos)
    std::map<amrex::Real, std::map<amrex::Real, std::vector<std::pair<amrex::Real, amrex::Real>>>> by_ep;
    std::string line;
    while (std::getline(input, line)) {
        if (trim(line).empty() || trim(line).front() == '#') continue;
        auto const row = split_csv_line(line);
        if (static_cast<int>(row.size()) <= std::max({e_col, p_col, u_col, x_col})) continue;
        amrex::Real const e = parse_number<amrex::Real>(row[e_col], "primary_energy_eV");
        amrex::Real const p = parse_number<amrex::Real>(row[p_col], "path_over_elastic_mfp");
        amrex::Real const u = parse_number<amrex::Real>(row[u_col], "cdf");
        amrex::Real const x = parse_number<amrex::Real>(row[x_col], "one_minus_cos_theta");
        by_ep[e][p].emplace_back(u, x);
    }
    if (by_ep.size() < 2) {
        throw std::runtime_error("Elastic angle CDF needs >= 2 energy groups: " + path.string());
    }
    RreaGsAngleTable tab;
    for (auto const& ep : by_ep) tab.energy_eV.push_back(ep.first);
    for (auto const& pp : by_ep.begin()->second) tab.path_n.push_back(pp.first);
    for (auto const& up : by_ep.begin()->second.begin()->second) tab.cdf_u.push_back(up.first);
    int const ne = static_cast<int>(tab.energy_eV.size());
    int const np = static_cast<int>(tab.path_n.size());
    int const nu = static_cast<int>(tab.cdf_u.size());
    if (np < 2 || nu < 2) {
        throw std::runtime_error("Elastic angle CDF needs >= 2 path and u nodes: " + path.string());
    }
    // The sampler indexes one_minus_cos positionally across u-nodes, so every
    // (E,n) group MUST share the same, strictly-increasing u grid (F8); a group
    // with the right COUNT but different u-values would silently mis-map.
    for (int iu = 1; iu < nu; ++iu) {
        if (!(tab.cdf_u[iu] > tab.cdf_u[iu - 1])) {
            throw std::runtime_error("Elastic angle CDF u-nodes not strictly increasing: " + path.string());
        }
    }
    tab.one_minus_cos.resize(static_cast<std::size_t>(ne) * np * nu, amrex::Real(1.0));
    for (int ie = 0; ie < ne; ++ie) {
        auto const& pm = by_ep.at(tab.energy_eV[ie]);
        if (static_cast<int>(pm.size()) != np) {
            throw std::runtime_error("Elastic angle CDF path count varies across energy: " + path.string());
        }
        for (int ip = 0; ip < np; ++ip) {
            auto const& v = pm.at(tab.path_n[ip]);
            if (static_cast<int>(v.size()) != nu) {
                throw std::runtime_error("Elastic angle CDF node count varies across group: " + path.string());
            }
            std::size_t const base = (static_cast<std::size_t>(ie) * np + ip) * nu;
            for (int iu = 0; iu < nu; ++iu) {
                if (v[iu].first != tab.cdf_u[iu]) {
                    throw std::runtime_error("Elastic angle CDF u-nodes differ across (E,n) groups: "
                        + path.string());
                }
                amrex::Real const x = v[iu].second;
                if (!std::isfinite(static_cast<double>(x))
                    || !(x > amrex::Real(0.0))
                    || x > amrex::Real(2.0)) {
                    throw std::runtime_error(
                        "Elastic angle CDF one_minus_cos_theta must be finite in (0,2]: "
                        + path.string());
                }
                if (iu > 0 && x > v[iu - 1].second) {
                    throw std::runtime_error(
                        "Elastic angle inverse CDF is not monotone in cdf: "
                        + path.string());
                }
                tab.one_minus_cos[base + iu] = x;
            }
        }
    }
    if (!(tab.energy_eV.front() > amrex::Real(0.0))
        || !(tab.path_n.front() > amrex::Real(0.0))
        || tab.cdf_u.front() < amrex::Real(0.0)
        || tab.cdf_u.back() > amrex::Real(1.0)) {
        throw std::runtime_error(
            "Elastic angle CDF grids must use positive energy/path and cdf in [0,1]: "
            + path.string());
    }
    return tab;
}

void require_scattering_table_contract(
    std::string const& object,
    char const* expected_branch,
    char const* expected_model,
    amrex::Real expected_min_eV,
    amrex::Real expected_max_eV)
{
    std::string const name = json_string(object, "name");
    if (json_string_or_empty(object, "scattering_branch") != expected_branch) {
        throw std::runtime_error(
            "schema-6 elastic angle table has wrong or missing scattering_branch: " + name);
    }
    if (json_string_or_empty(object, "model") != expected_model) {
        throw std::runtime_error(
            "schema-6 elastic angle table has wrong or missing model: " + name);
    }
    if (json_string_or_empty(object, "interpolation")
        != "log_energy_log_path_log_one_minus_cos_bilinear_then_cdf_linear_v1") {
        throw std::runtime_error(
            "schema-6 elastic angle table has wrong or missing interpolation: " + name);
    }
    if (json_string_or_empty(object, "extrapolation") != "forbidden") {
        throw std::runtime_error(
            "schema-6 elastic angle table must forbid extrapolation: " + name);
    }
    auto const range = json_number_pair(object, "active_energy_range_eV");
    if (range[0] != expected_min_eV || range[1] != expected_max_eV) {
        throw std::runtime_error(
            "schema-6 elastic angle table has an invalid active_energy_range_eV: " + name);
    }
}

// Bracket q in a sorted grid; returns lower index and log-fraction to next node.
void log_bracket(amrex::Vector<amrex::Real> const& g, amrex::Real q, int& i, amrex::Real& frac)
{
    int const last = static_cast<int>(g.size()) - 1;
    if (!std::isfinite(static_cast<double>(q)) || q < g[0] || q > g[last]) {
        amrex::Abort("RREA elastic-angle query is outside its inclusive tabulated range");
    }
    if (q == g[0]) { i = 0; frac = amrex::Real(0.0); return; }
    if (q == g[last]) { i = last - 1; frac = amrex::Real(1.0); return; }
    int lo = 0, hi = last;
    while (hi - lo > 1) { int const m = (lo + hi) / 2; if (g[m] <= q) lo = m; else hi = m; }
    i = lo;
    amrex::Real const log_lo = std::log(g[lo]);
    amrex::Real const log_hi = std::log(g[hi]);
    if (log_hi == log_lo) {
        // Sub-ulp bracket (duplicated-edge/nextafter anchor rows): the only
        // representable queries inside it are its endpoints.
        frac = (q == g[lo]) ? amrex::Real(0.0) : amrex::Real(1.0);
        return;
    }
    frac = (std::log(q) - log_lo) / (log_hi - log_lo);
}

// Sample cos(theta) from the 2D GS inverse CDF: bilinear in (log E, log n) of
// log(one_minus_cos) at fixed u-nodes, then linear in cos(theta) across u.
amrex::Real sample_gs_angle_cos(
    RreaGsAngleTable const& t, amrex::Real energy_eV, amrex::Real path_n, amrex::Real u)
{
    int const np = static_cast<int>(t.path_n.size());
    int const nu = static_cast<int>(t.cdf_u.size());
    int ie = 0, ip = 0;
    amrex::Real te = 0.0, tn = 0.0;
    log_bracket(t.energy_eV, energy_eV, ie, te);
    log_bracket(t.path_n, path_n, ip, tn);
    auto cos_at_node = [&](int iu) -> amrex::Real {
        auto val = [&](int e_i, int p_i) -> amrex::Real {
            return t.one_minus_cos[(static_cast<std::size_t>(e_i) * np + p_i) * nu + iu];
        };
        amrex::Real const la = std::log(val(ie, ip));
        amrex::Real const lb = std::log(val(ie + 1, ip));
        amrex::Real const lc = std::log(val(ie, ip + 1));
        amrex::Real const ld = std::log(val(ie + 1, ip + 1));
        amrex::Real const lx = (1 - te) * (1 - tn) * la + te * (1 - tn) * lb
                             + (1 - te) * tn * lc + te * tn * ld;
        return amrex::Real(1.0) - std::exp(lx);
    };
    // gs_tail_interpolation_2026_07_24: u nodes 0 and nu-1 are hard bounds, not
    // samples -- every one of the table's (E, n) groups stores exactly
    // one_minus_cos = 2.0 at u = 0 and 1e-15 at u = 1.  Interpolating linearly
    // in cos(theta) from the u = 0 bound smeared a full backward hemisphere
    // across the whole first bin (width 1/256), and because that bound is 2.0
    // at every path length the resulting deflection did not scale with n: it
    // was ~99 percent of the mean deflection at 7.5 MeV and identical for a
    // long chord and a short one.  Splitting one interval into k pieces then
    // multiplied the scattering by ~k, so halving the timestep roughly doubled
    // the elastic deflection and collapsed the avalanche multiplication.
    //
    // The interior nodes are well behaved (mean deflection scales as n^1.05 to
    // n^1.14, i.e. diffusive) and the resolved tail follows one_minus_cos ~ 1/u,
    // so interpolate log(one_minus_cos) against log(u) over interior nodes only
    // -- matching the log treatment this function already uses on the E and n
    // axes -- and continue that power law below the first interior node instead
    // of reaching for the 2.0 bound.  The bound is still enforced as a clamp.
    auto one_minus_cos_at = [&](int iu) -> amrex::Real {
        return std::max(amrex::Real(1.0) - cos_at_node(iu),
                        std::numeric_limits<amrex::Real>::min());
    };
    int const first = 1;          // first interior node
    int const last = nu - 2;      // last interior node
    amrex::Real one_minus_cos;
    if (last <= first) {
        one_minus_cos = one_minus_cos_at(first);
    } else if (u <= t.cdf_u[first]) {
        // Extreme tail: continue the resolved power law rather than the bound.
        amrex::Real const d1 = one_minus_cos_at(first);
        amrex::Real const d2 = one_minus_cos_at(first + 1);
        amrex::Real const u1 = t.cdf_u[first];
        amrex::Real const u2 = t.cdf_u[first + 1];
        amrex::Real const slope = std::log(d2 / d1) / std::log(u2 / u1);
        amrex::Real const u_eff = std::max(u, u1 * amrex::Real(1.0e-6));
        one_minus_cos = d1 * std::exp(slope * std::log(u_eff / u1));
    } else if (u >= t.cdf_u[last]) {
        one_minus_cos = one_minus_cos_at(last);
    } else {
        int lo = first, hi = last;
        while (hi - lo > 1) { int const m = (lo + hi) / 2; if (t.cdf_u[m] <= u) lo = m; else hi = m; }
        amrex::Real const d0 = one_minus_cos_at(lo);
        amrex::Real const d1 = one_minus_cos_at(hi);
        amrex::Real const fu =
            std::log(u / t.cdf_u[lo]) / std::log(t.cdf_u[hi] / t.cdf_u[lo]);
        one_minus_cos = d0 * std::exp(fu * std::log(d1 / d0));
    }
    amrex::Real const cos_val = amrex::Real(1.0)
        - std::min(amrex::Real(2.0), one_minus_cos);
    return std::min(amrex::Real(1.0), std::max(amrex::Real(-1.0), cos_val));
}

amrex::Vector<RreaPhotoelectricSubshellCdfGroup> load_photoelectric_subshell_cdf(
    std::filesystem::path const& manifest_dir,
    std::string const& object)
{
    std::string const table_name = json_string(object, "name");
    std::filesystem::path const path = manifest_dir / json_string(object, "path");
    std::string const expected_sha = json_string(object, "sha256");
    std::string const actual_sha = RreaSha256File(path.string());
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

    amrex::Vector<RreaPhotoelectricSubshellCdfGroup> groups;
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
        RreaPhotoelectricSubshellCdfRow entry;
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
            || entry.relaxation_energy_eV
                   > entry.binding_energy_eV * (amrex::Real(1.0) + amrex::Real(1.0e-9))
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
            groups.push_back(RreaPhotoelectricSubshellCdfGroup{});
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

amrex::Real sample_conditional_cdf(
    amrex::Vector<RreaConditionalCdfGroup> const& groups,
    amrex::Real primary_energy_eV,
    amrex::Real cdf_u,
    bool log_interp)
{
    if (groups.empty()) {
        amrex::Abort("RREA conditional CDF table is not loaded");
    }
    cdf_u = std::max(amrex::Real(0.0), std::min(amrex::Real(1.0), cdf_u));

    auto const sample_group = [cdf_u](RreaConditionalCdfGroup const& group) {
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

    if (!std::isfinite(static_cast<double>(primary_energy_eV))
        || primary_energy_eV < groups.front().primary_energy_eV
        || primary_energy_eV > groups.back().primary_energy_eV) {
        std::ostringstream message;
        message << "RREA conditional-CDF primary energy " << std::setprecision(17)
                << primary_energy_eV << " eV is outside the inclusive range ["
                << groups.front().primary_energy_eV << ", "
                << groups.back().primary_energy_eV
                << "] eV; endpoint clamping is forbidden";
        amrex::Abort(message.str());
    }
    if (primary_energy_eV == groups.front().primary_energy_eV) {
        return sample_group(groups.front());
    }
    if (primary_energy_eV == groups.back().primary_energy_eV) {
        return sample_group(groups.back());
    }

    auto const upper = std::lower_bound(
        groups.begin(),
        groups.end(),
        primary_energy_eV,
        [](RreaConditionalCdfGroup const& group, amrex::Real energy) {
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

std::uint16_t read_u16_le(std::string const& bytes, std::size_t offset)
{
    if (offset + 2U > bytes.size()) {
        throw std::runtime_error("pair final-state binary is truncated (u16)");
    }
    return static_cast<std::uint16_t>(
        static_cast<unsigned char>(bytes[offset])
        | (static_cast<std::uint16_t>(static_cast<unsigned char>(bytes[offset + 1U])) << 8U));
}

std::uint32_t read_u32_le(std::string const& bytes, std::size_t offset)
{
    if (offset + 4U > bytes.size()) {
        throw std::runtime_error("pair final-state binary is truncated (u32)");
    }
    std::uint32_t value = 0;
    for (unsigned i = 0; i < 4U; ++i) {
        value |= static_cast<std::uint32_t>(
            static_cast<unsigned char>(bytes[offset + i])) << (8U * i);
    }
    return value;
}

std::uint64_t read_u64_le(std::string const& bytes, std::size_t offset)
{
    if (offset + 8U > bytes.size()) {
        throw std::runtime_error("pair final-state binary is truncated (u64)");
    }
    std::uint64_t value = 0;
    for (unsigned i = 0; i < 8U; ++i) {
        value |= static_cast<std::uint64_t>(
            static_cast<unsigned char>(bytes[offset + i])) << (8U * i);
    }
    return value;
}

double read_f64_le(std::string const& bytes, std::size_t offset)
{
    std::uint64_t const bits = read_u64_le(bytes, offset);
    double value = 0.0;
    static_assert(sizeof(value) == sizeof(bits));
    std::memcpy(&value, &bits, sizeof(value));
    if (!std::isfinite(value)) {
        throw std::runtime_error("pair final-state binary contains non-finite f64");
    }
    return value;
}

std::string bytes_to_hex(std::string const& bytes)
{
    static constexpr char digits[] = "0123456789abcdef";
    std::string result;
    result.reserve(bytes.size() * 2U);
    for (unsigned char value : bytes) {
        result.push_back(digits[value >> 4U]);
        result.push_back(digits[value & 0x0fU]);
    }
    return result;
}

RreaPhotonChannel parse_pair_channel(std::string const& value)
{
    if (value == "nuclear") {
        return RreaPhotonChannel::PairNuclear;
    }
    if (value == "triplet") {
        return RreaPhotonChannel::PairTriplet;
    }
    throw std::runtime_error("unknown pair final-state index channel: " + value);
}

// The threshold entries are the system-wide canonical decimal literals
// (source_contract.json threshold_eV 1021997.9/2043995.8, the table
// builder's PAIR_*_NODES_MEV, and the campaign postprocess all pin these
// exact doubles).  They MUST NOT be derived as kPair*ThresholdEv/1e6: that
// division rounds one ulp HIGH (1.0219979000000001) and the certified-grid
// identity check then rejects the real campaign index (v8 bundle 1550728).
// In eV no such issue exists -- 2.0*510998.95 IS exactly the double
// 1021997.9 -- so the physics thresholds above stay as they are.
constexpr std::array<amrex::Real, 19> kPairNuclearNodesMeV{{
    amrex::Real(1.0219979),
    amrex::Real(1.025), amrex::Real(1.03), amrex::Real(1.05),
    amrex::Real(1.1), amrex::Real(1.2), amrex::Real(1.5),
    amrex::Real(2.0), amrex::Real(3.0), amrex::Real(5.0),
    amrex::Real(10.0), amrex::Real(30.0), amrex::Real(100.0),
    amrex::Real(300.0), amrex::Real(1.0e3), amrex::Real(3.0e3),
    amrex::Real(1.0e4), amrex::Real(3.0e4), amrex::Real(1.0e5)}};

constexpr std::array<amrex::Real, 16> kPairTripletNodesMeV{{
    amrex::Real(2.0439958),
    amrex::Real(2.05), amrex::Real(2.1), amrex::Real(2.2),
    amrex::Real(2.5), amrex::Real(3.0), amrex::Real(5.0),
    amrex::Real(10.0), amrex::Real(30.0), amrex::Real(100.0),
    amrex::Real(300.0), amrex::Real(1.0e3), amrex::Real(3.0e3),
    amrex::Real(1.0e4), amrex::Real(3.0e4), amrex::Real(1.0e5)}};

bool is_lowercase_sha256(std::string const& value)
{
    return value.size() == 64U
        && std::all_of(
            value.begin(), value.end(),
            [](unsigned char c) {
                return (c >= static_cast<unsigned char>('0')
                        && c <= static_cast<unsigned char>('9'))
                    || (c >= static_cast<unsigned char>('a')
                        && c <= static_cast<unsigned char>('f'));
            });
}

template <std::size_t N>
void require_exact_pair_nodes(
    amrex::Vector<amrex::Real> const& actual,
    std::array<amrex::Real, N> const& expected,
    std::string const& key)
{
    if (actual.size() != expected.size()) {
        throw std::runtime_error(
            "pair final-state schema-2 " + key + " has the wrong node count");
    }
    for (std::size_t i = 0; i < expected.size(); ++i) {
        // The producer serializes the locked binary64 nodes with %.17g.  A
        // parsed value must therefore recover the exact source bit pattern;
        // accepting even a one-ULP grid mutation would weaken the manifest
        // identity and can change log-block selection at an edge.
        if (actual[i] != expected[i]) {
            throw std::runtime_error(
                "pair final-state schema-2 " + key + " does not match the certified grid");
        }
    }
}

void validate_pair_empirical_index_contract(
    std::string const& index_json,
    std::uint64_t binary_record_count,
    std::string const& binary_sha256,
    std::string const& payload_sha256)
{
    constexpr std::uint64_t records_per_split = 4096U;
    constexpr std::uint64_t active_node_count =
        (kPairNuclearNodesMeV.size() - 1U) + (kPairTripletNodesMeV.size() - 1U);
    constexpr std::uint64_t expected_record_count =
        active_node_count * 2U * records_per_split;

    if (json_string_or_number(index_json, "schema_version") != "2") {
        throw std::runtime_error(
            "pair final-state index schema_version must be 2 for production schema 6");
    }
    if (json_string(index_json, "binary_magic") != "RREAPAIR"
        || json_string_or_number(index_json, "binary_version") != "1"
        || json_string(index_json, "endian") != "little"
        || parse_number<std::uint64_t>(
               json_string_or_number(index_json, "endian_marker"), "endian_marker")
            != 0x01020304U
        || parse_number<std::uint64_t>(
               json_string_or_number(index_json, "header_bytes"), "header_bytes")
            != 64U
        || parse_number<std::uint64_t>(
               json_string_or_number(index_json, "record_bytes"), "record_bytes")
            != 144U) {
        throw std::runtime_error(
            "pair final-state index binary layout is not the schema-2 RREAPAIR v1 contract");
    }

    std::uint64_t const index_record_count = parse_number<std::uint64_t>(
        json_string_or_number(index_json, "record_count"), "record_count");
    if (binary_record_count != expected_record_count
        || index_record_count != binary_record_count) {
        throw std::runtime_error(
            "pair final-state schema-2 record count is not the complete certified matrix");
    }
    if (!is_lowercase_sha256(binary_sha256) || !is_lowercase_sha256(payload_sha256)
        || json_string(index_json, "binary_sha256") != binary_sha256
        || json_string(index_json, "payload_sha256") != payload_sha256) {
        throw std::runtime_error("pair final-state schema-2 binary/payload SHA256 mismatch");
    }
    if (parse_number<std::uint64_t>(
            json_string_or_number(index_json, "training_records_per_node"),
            "training_records_per_node") != records_per_split
        || parse_number<std::uint64_t>(
               json_string_or_number(index_json, "holdout_records_per_node"),
               "holdout_records_per_node") != records_per_split
        || json_string(index_json, "threshold_policy")
            != "analytic zero-phase-space endpoint; no empirical record"
        || json_string(index_json, "sampling_mode") != "pair_conditional"
        || !json_bool_or_default(index_json, "promotion_eligible", false)) {
        throw std::runtime_error(
            "pair final-state schema-2 statistics/threshold/promotion contract is invalid");
    }
    if (parse_number<std::uint64_t>(
            json_string_or_number(index_json, "target_z_resolved_records"),
            "target_z_resolved_records") != binary_record_count
        || parse_number<std::uint64_t>(
               json_string_or_number(index_json, "target_z_unresolved_records"),
               "target_z_unresolved_records") != 0U) {
        throw std::runtime_error(
            "pair final-state schema-2 index contains unresolved target elements");
    }

    require_exact_pair_nodes(
        json_number_array(index_json, "nuclear_nodes_MeV"),
        kPairNuclearNodesMeV, "nuclear_nodes_MeV");
    require_exact_pair_nodes(
        json_number_array(index_json, "triplet_nodes_MeV"),
        kPairTripletNodesMeV, "triplet_nodes_MeV");

    std::string const final_state_models =
        json_object_or_empty(index_json, "final_state_models");
    if (final_state_models.empty()
        || json_string(final_state_models, "nuclear")
            != "option4_G4BetheHeitler5DModel_conversion_type_1"
        || json_string(final_state_models, "triplet")
            != "option4_G4BetheHeitler5DModel_conversion_type_2_extension") {
        throw std::runtime_error(
            "pair final-state schema-2 Geant4 model identities are invalid");
    }

    std::string const rate_authorities =
        json_object_or_empty(index_json, "rate_authorities");
    if (rate_authorities.empty()
        || json_string(rate_authorities, "nuclear")
            != "canonical-air number density times option4 G4GammaConversion/"
               "G4BetheHeitler5DModel total per-atom cross section minus "
               "G4BoldyshevTripletModel per-atom cross section"
        || json_string(rate_authorities, "triplet")
            != "canonical-air number density times G4BoldyshevTripletModel per-atom "
               "cross section with G4EMLOW7.13 livermore/tripdata") {
        throw std::runtime_error(
            "pair final-state schema-2 rate authorities are invalid");
    }

    std::string const selector =
        json_object_or_empty(index_json, "target_selector_contract");
    if (selector.empty()
        || json_string_or_number(selector, "schema_version") != "1"
        || json_string(selector, "policy")
            != "channel_specific_external_target_z_v1"
        || json_string(selector, "probability_definition")
            != "normalize the four channel-specific C/N/O/Ar rate weights once per "
               "energy/topology task, then draw one target with G4UniformRand"
        || json_string(selector, "forced_target_validation")
            != "single_element_couple_then_GetCurrentElement_Z_match_v1"
        || json_string(selector, "rng")
            != "HepJamesRandom_seed_reset_target_draw_then_BH5D_v1"
        || json_string(selector, "statistics")
            != "per_task_abs_count_le_max_10_6sigma_0p5pct_v1"
        || json_string(selector, "statistics_tolerance_definition")
            != "for every task and Z, abs(observed - N*p) <= max(10, "
               "6*sqrt(N*p*(1-p)), 0.005*N)"
        || json_string(selector, "rejected_legacy_policy")
            != "drawing target Z from the unsplit option4 total-conversion rate for "
               "both conditional channels") {
        throw std::runtime_error(
            "pair final-state schema-2 target-selector contract is invalid");
    }
    amrex::Vector<amrex::Real> const selector_atomic_numbers =
        json_number_array(selector, "atomic_numbers_in_canonical_air_order");
    if (selector_atomic_numbers != amrex::Vector<amrex::Real>{
            amrex::Real(6.0), amrex::Real(7.0), amrex::Real(8.0), amrex::Real(18.0)}) {
        throw std::runtime_error(
            "pair final-state schema-2 target-selector elements are not C/N/O/Ar");
    }
    std::string const selector_authorities =
        json_object_or_empty(selector, "rate_authorities");
    if (selector_authorities.empty()
        || json_string(selector_authorities, "nuclear")
            != "canonical-air number density times max(option4 per-atom total conversion "
               "cross section - G4BoldyshevTripletModel per-atom cross section, 0)"
        || json_string(selector_authorities, "triplet")
            != "canonical-air number density times G4BoldyshevTripletModel per-atom "
               "cross section") {
        throw std::runtime_error(
            "pair final-state schema-2 target-selector rate authorities are invalid");
    }
    if (json_object_or_empty(index_json, "source_energy_contract").empty()
        || json_object_or_empty(index_json, "source_energy_audit").empty()) {
        throw std::runtime_error(
            "pair final-state schema-2 source-energy contract/audit is missing");
    }

    auto const source_inputs = json_array_objects(index_json, "source_inputs");
    auto const selector_audits =
        json_array_objects(index_json, "target_selector_audits");
    if (source_inputs.size() != selector_audits.size()) {
        throw std::runtime_error(
            "pair final-state schema-2 source/target-selector audit cardinality mismatch");
    }
    for (std::string const& audit : selector_audits) {
        if (!json_bool_or_default(audit, "passed", false)) {
            throw std::runtime_error(
                "pair final-state schema-2 target-selector audit did not pass");
        }
    }

    std::set<std::tuple<int, std::size_t, std::string>> seen_blocks;
    std::vector<std::pair<std::uint64_t, std::uint64_t>> ranges;
    auto const blocks = json_array_objects(index_json, "blocks");
    for (std::string const& block : blocks) {
        RreaPhotonChannel const channel =
            parse_pair_channel(json_string(block, "channel"));
        int const expected_code =
            channel == RreaPhotonChannel::PairNuclear ? 1 : 2;
        if (parse_number<int>(
                json_string_or_number(block, "channel_code"), "channel_code")
            != expected_code) {
            throw std::runtime_error(
                "pair final-state schema-2 block channel code is invalid");
        }
        std::string const split = json_string(block, "split");
        if (split != "training" && split != "holdout") {
            throw std::runtime_error(
                "pair final-state schema-2 block split is invalid");
        }
        std::uint64_t const count = parse_number<std::uint64_t>(
            json_string_or_number(block, "count"), "count");
        std::uint64_t const record_offset = parse_number<std::uint64_t>(
            json_string_or_number(block, "record_offset"), "record_offset");
        std::uint64_t const byte_offset = parse_number<std::uint64_t>(
            json_string_or_number(block, "byte_offset"), "byte_offset");
        if (count != records_per_split
            || record_offset > binary_record_count
            || count > binary_record_count - record_offset
            || byte_offset != 64U + record_offset * 144U) {
            throw std::runtime_error(
                "pair final-state schema-2 block offset/count is invalid");
        }

        amrex::Real const energy_eV =
            json_number_or_default(block, "primary_energy_eV", amrex::Real(-1.0));
        std::size_t node_index = std::numeric_limits<std::size_t>::max();
        auto const find_node = [&](auto const& nodes) {
            for (std::size_t i = 1U; i < nodes.size(); ++i) {
                amrex::Real const expected_eV = nodes[i] * amrex::Real(1.0e6);
                if (energy_eV == expected_eV) {
                    return i;
                }
            }
            return std::numeric_limits<std::size_t>::max();
        };
        node_index = channel == RreaPhotonChannel::PairNuclear
            ? find_node(kPairNuclearNodesMeV)
            : find_node(kPairTripletNodesMeV);
        if (node_index == std::numeric_limits<std::size_t>::max()
            || !seen_blocks.emplace(expected_code, node_index, split).second) {
            throw std::runtime_error(
                "pair final-state schema-2 block matrix has an unknown/duplicate node");
        }
        ranges.emplace_back(record_offset, record_offset + count);
    }
    if (seen_blocks.size() != active_node_count * 2U) {
        throw std::runtime_error(
            "pair final-state schema-2 block matrix is incomplete");
    }
    std::sort(ranges.begin(), ranges.end());
    std::uint64_t next_record = 0U;
    for (auto const& range : ranges) {
        if (range.first != next_record) {
            throw std::runtime_error(
                "pair final-state schema-2 blocks overlap or leave a record gap");
        }
        next_record = range.second;
    }
    if (next_record != binary_record_count) {
        throw std::runtime_error(
            "pair final-state schema-2 blocks do not cover the binary payload");
    }
}

void validate_pair_empirical_record_contract(
    RreaPairEmpiricalRecord const& record,
    RreaPhotonChannel expected_channel,
    amrex::Real expected_primary_energy_eV,
    std::uint32_t flags,
    std::array<std::uint32_t, 3> const& reserved_words)
{
    int const expected_count =
        expected_channel == RreaPhotonChannel::PairTriplet ? 3 : 2;
    if ((record.target_Z != 6 && record.target_Z != 7
         && record.target_Z != 8 && record.target_Z != 18)
        || (flags & 1U) == 0U || (flags & ~3U) != 0U
        || record.channel != expected_channel || record.lepton_count != expected_count
        || !std::isfinite(static_cast<double>(record.primary_energy_eV))
        || !std::isfinite(static_cast<double>(record.local_recoil_fraction))
        || std::abs(record.primary_energy_eV - expected_primary_energy_eV)
            > amrex::Real(1.0e-12) * expected_primary_energy_eV
        || record.local_recoil_fraction < amrex::Real(0.0)
        || record.local_recoil_fraction > amrex::Real(1.0)) {
        throw std::runtime_error("pair final-state record metadata is invalid");
    }

    amrex::Real fraction_sum = record.local_recoil_fraction;
    for (int slot = 0; slot < 3; ++slot) {
        auto const& particle = record.particles[slot];
        if (reserved_words[static_cast<std::size_t>(slot)] != 0U
            || !std::isfinite(static_cast<double>(particle.kinetic_fraction))
            || !std::isfinite(static_cast<double>(particle.dir_x))
            || !std::isfinite(static_cast<double>(particle.dir_y))
            || !std::isfinite(static_cast<double>(particle.dir_z))) {
            throw std::runtime_error("pair final-state particle reserved/numeric fields are invalid");
        }
        if (slot < expected_count) {
            amrex::Real const norm = std::sqrt(
                particle.dir_x * particle.dir_x
                + particle.dir_y * particle.dir_y
                + particle.dir_z * particle.dir_z);
            if (particle.kinetic_fraction < amrex::Real(0.0)
                || std::abs(norm - amrex::Real(1.0)) > amrex::Real(1.0e-8)) {
                throw std::runtime_error("pair final-state particle record is invalid");
            }
            fraction_sum += particle.kinetic_fraction;
        } else if (particle.pdg != 0
                   || particle.kinetic_fraction != amrex::Real(0.0)
                   || particle.dir_x != amrex::Real(0.0)
                   || particle.dir_y != amrex::Real(0.0)
                   || particle.dir_z != amrex::Real(0.0)) {
            throw std::runtime_error("pair final-state unused slot is not all-zero");
        }
    }
    int electron_count = 0;
    int positron_count = 0;
    for (int slot = 0; slot < expected_count; ++slot) {
        electron_count += record.particles[slot].pdg == 11 ? 1 : 0;
        positron_count += record.particles[slot].pdg == -11 ? 1 : 0;
    }
    amrex::Real const closure_tolerance = amrex::Real(64.0)
        * std::numeric_limits<amrex::Real>::epsilon();
    if (electron_count != (expected_count - 1) || positron_count != 1
        || std::abs(fraction_sum - amrex::Real(1.0)) > closure_tolerance) {
        throw std::runtime_error("pair final-state record topology/energy closure is invalid");
    }
}

amrex::Vector<RreaPairEmpiricalBlock> load_pair_empirical_blocks(
    std::filesystem::path const& binary_path,
    std::filesystem::path const& index_path)
{
    std::string const bytes = file_text(binary_path.string());
    if (bytes.size() < 64U || bytes.compare(0U, 8U, "RREAPAIR") != 0
        || read_u32_le(bytes, 8U) != 1U
        || read_u32_le(bytes, 12U) != 0x01020304U
        || read_u32_le(bytes, 16U) != 64U
        || read_u32_le(bytes, 20U) != 144U) {
        throw std::runtime_error(
            "pair final-state binary header is incompatible (requires RREAPAIR v1, "
            "little endian, 64-byte header, 144-byte records)");
    }
    std::uint64_t const record_count = read_u64_le(bytes, 24U);
    if (record_count > (std::numeric_limits<std::size_t>::max() - 64U) / 144U
        || bytes.size() != 64U + static_cast<std::size_t>(record_count) * 144U) {
        throw std::runtime_error("pair final-state binary record_count/size mismatch");
    }
    std::string const header_payload_hash = bytes_to_hex(bytes.substr(32U, 32U));
    std::string const actual_payload_hash = rrea_sha256_bytes(bytes.substr(64U));
    if (header_payload_hash != actual_payload_hash) {
        throw std::runtime_error("pair final-state binary payload SHA256 mismatch");
    }

    std::string const index_text = file_text(index_path.string());
    validate_pair_empirical_index_contract(
        index_text, record_count, RreaSha256File(binary_path.string()),
        actual_payload_hash);

    amrex::Vector<RreaPairEmpiricalBlock> blocks;
    std::vector<std::pair<std::uint64_t, std::uint64_t>> occupied_record_ranges;
    for (std::string const& object : json_array_objects(index_text, "blocks")) {
        std::string const split = json_string(object, "split");
        RreaPhotonChannel const channel = parse_pair_channel(json_string(object, "channel"));
        amrex::Real const primary_energy_eV =
            json_number_or_default(object, "primary_energy_eV", amrex::Real(-1.0));
        std::uint64_t const byte_offset = parse_number<std::uint64_t>(
            json_string_or_number(object, "byte_offset"), "byte_offset");
        std::uint64_t const record_offset = parse_number<std::uint64_t>(
            json_string_or_number(object, "record_offset"), "record_offset");
        std::uint64_t const count = parse_number<std::uint64_t>(
            json_string_or_number(object, "count"), "count");
        if (!(primary_energy_eV > amrex::Real(0.0))
            || record_offset > record_count || count > record_count - record_offset
            || record_offset > (std::numeric_limits<std::uint64_t>::max() - 64U) / 144U
            || byte_offset != 64U + record_offset * 144U) {
            throw std::runtime_error("pair final-state index block has invalid offset/count");
        }
        if (count > 0U) {
            std::uint64_t const range_end = record_offset + count;
            for (auto const& range : occupied_record_ranges) {
                if (record_offset < range.second && range.first < range_end) {
                    throw std::runtime_error("pair final-state index blocks overlap");
                }
            }
            occupied_record_ranges.emplace_back(record_offset, range_end);
        }
        if (split != "training") {
            if (split != "holdout") {
                throw std::runtime_error("pair final-state index split must be training or holdout");
            }
            continue;
        }
        if (count == 0U) {
            continue;  // analytic threshold node
        }
        if (count < 4096U) {
            throw std::runtime_error("pair final-state training block has fewer than 4096 records");
        }

        RreaPairEmpiricalBlock block;
        block.channel = channel;
        block.primary_energy_eV = primary_energy_eV;
        block.training_records.reserve(static_cast<std::size_t>(count));
        for (std::uint64_t i = 0; i < count; ++i) {
            std::size_t const base = 64U
                + static_cast<std::size_t>(record_offset + i) * 144U;
            RreaPairEmpiricalRecord record;
            record.target_Z = static_cast<int>(read_u16_le(bytes, base));
            std::uint8_t const channel_code =
                static_cast<std::uint8_t>(bytes[base + 2U]);
            record.lepton_count = static_cast<int>(
                static_cast<std::uint8_t>(bytes[base + 3U]));
            std::uint32_t const flags = read_u32_le(bytes, base + 4U);
            record.primary_energy_eV = read_f64_le(bytes, base + 8U);
            record.local_recoil_fraction = read_f64_le(bytes, base + 16U);
            if (channel_code != 1U && channel_code != 2U) {
                throw std::runtime_error("pair final-state record channel code is invalid");
            }
            record.channel = channel_code == 1U
                ? RreaPhotonChannel::PairNuclear
                : RreaPhotonChannel::PairTriplet;
            int const expected_count = channel == RreaPhotonChannel::PairTriplet ? 3 : 2;
            if (record.target_Z <= 0 || (flags & 1U) == 0U || (flags & ~3U) != 0U
                || record.channel != channel || record.lepton_count != expected_count
                || !std::isfinite(static_cast<double>(record.primary_energy_eV))
                || !std::isfinite(static_cast<double>(record.local_recoil_fraction))
                || std::abs(record.primary_energy_eV - primary_energy_eV)
                    > amrex::Real(1.0e-12) * primary_energy_eV
                || record.local_recoil_fraction < amrex::Real(0.0)
                || record.local_recoil_fraction > amrex::Real(1.0)) {
                throw std::runtime_error("pair final-state record metadata is invalid");
            }
            amrex::Real fraction_sum = record.local_recoil_fraction;
            std::array<std::uint32_t, 3> reserved_words{};
            for (int slot = 0; slot < 3; ++slot) {
                std::size_t const slot_base = base + 24U
                    + static_cast<std::size_t>(slot) * 40U;
                std::uint32_t const pdg_bits = read_u32_le(bytes, slot_base);
                std::int32_t pdg = 0;
                std::memcpy(&pdg, &pdg_bits, sizeof(pdg));
                record.particles[slot].pdg = static_cast<int>(pdg);
                reserved_words[static_cast<std::size_t>(slot)] =
                    read_u32_le(bytes, slot_base + 4U);
                record.particles[slot].kinetic_fraction =
                    read_f64_le(bytes, slot_base + 8U);
                record.particles[slot].dir_x = read_f64_le(bytes, slot_base + 16U);
                record.particles[slot].dir_y = read_f64_le(bytes, slot_base + 24U);
                record.particles[slot].dir_z = read_f64_le(bytes, slot_base + 32U);
                if (slot < expected_count) {
                    auto const& particle = record.particles[slot];
                    amrex::Real const norm = std::sqrt(
                        particle.dir_x * particle.dir_x
                        + particle.dir_y * particle.dir_y
                        + particle.dir_z * particle.dir_z);
                    if (particle.kinetic_fraction < amrex::Real(0.0)
                        || std::abs(norm - amrex::Real(1.0)) > amrex::Real(1.0e-8)) {
                        throw std::runtime_error("pair final-state particle record is invalid");
                    }
                    fraction_sum += particle.kinetic_fraction;
                } else if (record.particles[slot].pdg != 0
                           || record.particles[slot].kinetic_fraction != amrex::Real(0.0)
                           || record.particles[slot].dir_x != amrex::Real(0.0)
                           || record.particles[slot].dir_y != amrex::Real(0.0)
                           || record.particles[slot].dir_z != amrex::Real(0.0)) {
                    throw std::runtime_error("pair final-state unused slot is not zero");
                }
            }
            int electron_count = 0;
            int positron_count = 0;
            for (int slot = 0; slot < expected_count; ++slot) {
                electron_count += record.particles[slot].pdg == 11 ? 1 : 0;
                positron_count += record.particles[slot].pdg == -11 ? 1 : 0;
            }
            if (electron_count != (expected_count - 1) || positron_count != 1
                || std::abs(fraction_sum - amrex::Real(1.0))
                    > amrex::Real(64.0) * std::numeric_limits<amrex::Real>::epsilon()) {
                throw std::runtime_error("pair final-state record topology/energy closure is invalid");
            }
            validate_pair_empirical_record_contract(
                record, channel, primary_energy_eV, flags, reserved_words);
            block.training_records.push_back(record);
        }
        blocks.push_back(std::move(block));
    }
    std::sort(
        blocks.begin(), blocks.end(),
        [](RreaPairEmpiricalBlock const& lhs, RreaPairEmpiricalBlock const& rhs) {
            if (lhs.channel != rhs.channel) {
                return static_cast<int>(lhs.channel) < static_cast<int>(rhs.channel);
            }
            return lhs.primary_energy_eV < rhs.primary_energy_eV;
        });
    for (RreaPhotonChannel channel : {
             RreaPhotonChannel::PairNuclear, RreaPhotonChannel::PairTriplet}) {
        std::size_t count = 0;
        amrex::Real last_energy = amrex::Real(0.0);
        for (auto const& block : blocks) {
            if (block.channel != channel) {
                continue;
            }
            if (!(block.primary_energy_eV > last_energy)) {
                throw std::runtime_error("pair final-state training energies are not unique/increasing");
            }
            last_energy = block.primary_energy_eV;
            ++count;
        }
        if (count < 2U || last_energy < amrex::Real(1.0e11)) {
            throw std::runtime_error("pair final-state training blocks do not cover 100 GeV");
        }
    }
    return blocks;
}

}  // namespace

void ValidateRreaPhysicalTransportScales(std::string const& manifest_text)
{
    for (char const* name : {
             "hard_moller_mfp_scale",
             "electron_collision_loss_scale",
             "electron_scattering_theta_scale"}) {
        amrex::Real const value = json_number_or_default(
            manifest_text,
            name,
            std::numeric_limits<amrex::Real>::quiet_NaN());
        if (!std::isfinite(static_cast<double>(value))
            || value != amrex::Real(1.0)) {
            throw std::runtime_error(
                std::string("manifest ") + name
                + " is required and must be exactly 1.0");
        }
    }
}

void ValidateRreaPairEmpiricalRecordContract(
    RreaPairEmpiricalRecord const& record,
    RreaPhotonChannel expected_channel,
    amrex::Real expected_primary_energy_eV,
    std::uint32_t flags,
    std::array<std::uint32_t, 3> const& reserved_words)
{
    validate_pair_empirical_record_contract(
        record, expected_channel, expected_primary_energy_eV, flags, reserved_words);
}

void ValidateRreaPairEmpiricalIndexContract(
    std::string const& index_json,
    std::uint64_t binary_record_count,
    std::string const& binary_sha256,
    std::string const& payload_sha256)
{
    validate_pair_empirical_index_contract(
        index_json, binary_record_count, binary_sha256, payload_sha256);
}

bool RreaPairChannelHasPhaseSpace(
    amrex::Real photon_energy_eV,
    RreaPhotonChannel channel) noexcept
{
    amrex::Real const threshold = channel == RreaPhotonChannel::PairTriplet
        ? kPairTripletThresholdEv : kPairNuclearThresholdEv;
    return std::isfinite(static_cast<double>(photon_energy_eV))
        && photon_energy_eV > threshold;
}

RreaPairFinalState BuildRreaPairEmpiricalFinalState(
    RreaPairEmpiricalRecord const& record,
    amrex::Real photon_energy_eV,
    RreaPhotonChannel channel,
    amrex::Real draw_pair_azimuth)
{
    RreaPairFinalState state;
    state.channel = channel;
    bool const triplet = channel == RreaPhotonChannel::PairTriplet;
    bool const nuclear = channel == RreaPhotonChannel::PairNuclear;
    if ((!triplet && !nuclear) || record.channel != channel
        || !RreaPairChannelHasPhaseSpace(photon_energy_eV, channel)) {
        return state;
    }

    int electron_slot = -1;
    int positron_slot = -1;
    int recoil_slot = -1;
    for (int slot = 0; slot < record.lepton_count; ++slot) {
        if (record.particles[slot].pdg == -11) {
            positron_slot = slot;
        } else if (record.particles[slot].pdg == 11) {
            if (electron_slot < 0) {
                electron_slot = slot;
            } else {
                recoil_slot = slot;
            }
        }
    }
    if (electron_slot < 0 || positron_slot < 0 || (triplet && recoil_slot < 0)) {
        amrex::Abort("schema-6 selected pair record has invalid lepton topology");
    }

    amrex::Real const available_kinetic_eV =
        photon_energy_eV - amrex::Real(2.0) * kElectronRestEnergyEv;
    amrex::Real const rotation = kTwoPi * clamp_unit(draw_pair_azimuth);
    amrex::Real const cos_rotation = std::cos(rotation);
    amrex::Real const sin_rotation = std::sin(rotation);
    auto rotated_direction = [&] (
        RreaPairEmpiricalParticle const& particle,
        amrex::Real& x,
        amrex::Real& y,
        amrex::Real& z) {
        x = cos_rotation * particle.dir_x - sin_rotation * particle.dir_y;
        y = sin_rotation * particle.dir_x + cos_rotation * particle.dir_y;
        z = particle.dir_z;
        normalize_local_direction(x, y, z);
    };

    state.valid = true;
    state.electron_energy_eV = available_kinetic_eV
        * record.particles[electron_slot].kinetic_fraction;
    state.positron_energy_eV = available_kinetic_eV
        * record.particles[positron_slot].kinetic_fraction;
    rotated_direction(
        record.particles[electron_slot], state.electron_dir_x,
        state.electron_dir_y, state.electron_dir_z);
    rotated_direction(
        record.particles[positron_slot], state.positron_dir_x,
        state.positron_dir_y, state.positron_dir_z);
    if (triplet) {
        state.creates_target_ion = true;
        state.has_recoil_electron = true;
        state.recoil_electron_energy_eV = available_kinetic_eV
            * record.particles[recoil_slot].kinetic_fraction;
        rotated_direction(
            record.particles[recoil_slot], state.recoil_dir_x,
            state.recoil_dir_y, state.recoil_dir_z);
    }

    amrex::Real const tolerance = amrex::Real(64.0)
        * std::numeric_limits<amrex::Real>::epsilon()
        * std::max(amrex::Real(1.0), available_kinetic_eV);
    auto explicit_sum = [&]() {
        return state.electron_energy_eV + state.positron_energy_eV
            + state.recoil_electron_energy_eV;
    };
    amrex::Real explicit_kinetic_eV = explicit_sum();
    if (!std::isfinite(static_cast<double>(explicit_kinetic_eV))
        || state.electron_energy_eV < amrex::Real(0.0)
        || state.positron_energy_eV < amrex::Real(0.0)
        || state.recoil_electron_energy_eV < amrex::Real(0.0)) {
        amrex::Abort("schema-6 pair final-state record produced a negative/nonfinite energy");
    }
    if (explicit_kinetic_eV > available_kinetic_eV) {
        if (explicit_kinetic_eV - available_kinetic_eV > tolerance) {
            amrex::Abort("schema-6 pair final-state record failed energy closure");
        }
        amrex::Real const scale = available_kinetic_eV / explicit_kinetic_eV;
        state.electron_energy_eV *= scale;
        state.positron_energy_eV *= scale;
        state.recoil_electron_energy_eV *= scale;
        explicit_kinetic_eV = explicit_sum();
    }
    state.local_deposit_energy_eV = available_kinetic_eV - explicit_kinetic_eV;
    auto reduce_largest = [&] (amrex::Real correction) {
        std::array<amrex::Real*, 3> energies{{
            &state.electron_energy_eV,
            &state.positron_energy_eV,
            &state.recoil_electron_energy_eV,
        }};
        auto largest = std::max_element(
            energies.begin(), energies.end(),
            [](amrex::Real const* lhs, amrex::Real const* rhs) {
                return *lhs < *rhs;
            });
        if (largest == energies.end() || **largest < correction) {
            amrex::Abort("schema-6 pair final-state cannot close nonnegative remainder");
        }
        **largest -= correction;
    };
    if (state.local_deposit_energy_eV < amrex::Real(0.0)) {
        amrex::Real const correction = -state.local_deposit_energy_eV;
        if (correction > tolerance) {
            amrex::Abort("schema-6 pair final-state exact remainder is negative");
        }
        reduce_largest(correction);
        state.local_deposit_energy_eV = amrex::Real(0.0);
    }
    amrex::Real accounted = explicit_sum() + state.local_deposit_energy_eV;
    state.energy_residual_eV = available_kinetic_eV - accounted;
    if (std::abs(state.energy_residual_eV) > tolerance) {
        amrex::Abort("schema-6 pair final-state record failed energy closure");
    }
    if (state.energy_residual_eV >= amrex::Real(0.0)) {
        state.local_deposit_energy_eV += state.energy_residual_eV;
    } else if (state.local_deposit_energy_eV >= -state.energy_residual_eV) {
        state.local_deposit_energy_eV += state.energy_residual_eV;
    } else {
        reduce_largest(-state.energy_residual_eV);
    }
    accounted = explicit_sum() + state.local_deposit_energy_eV;
    if (state.electron_energy_eV < amrex::Real(0.0)
        || state.positron_energy_eV < amrex::Real(0.0)
        || state.recoil_electron_energy_eV < amrex::Real(0.0)
        || state.local_deposit_energy_eV < amrex::Real(0.0)
        || std::abs(available_kinetic_eV - accounted) > tolerance) {
        amrex::Abort("schema-6 pair final-state nonnegative closure correction failed");
    }
    state.energy_residual_eV = amrex::Real(0.0);
    return state;
}

void ValidateRreaConditionalCdfGroups(
    amrex::Vector<RreaConditionalCdfGroup> const& groups,
    std::string const& source_label)
{
    if (groups.size() < 2U) {
        throw std::runtime_error(
            "Conditional CDF table needs at least two primary-energy groups: "
            + source_label);
    }
    amrex::Real previous_primary = amrex::Real(0.0);
    for (std::size_t group_index = 0; group_index < groups.size(); ++group_index) {
        auto const& group = groups[group_index];
        if (!std::isfinite(static_cast<double>(group.primary_energy_eV))
            || !(group.primary_energy_eV > amrex::Real(0.0))
            || (group_index > 0U
                && !(group.primary_energy_eV > previous_primary))) {
            throw std::runtime_error(
                "Conditional CDF primary-energy groups must be finite, positive, "
                "and strictly increasing: " + source_label);
        }
        previous_primary = group.primary_energy_eV;
        if (group.cdf_u.size() < 2U
            || group.cdf_u.size() != group.values.size()) {
            throw std::runtime_error(
                "Conditional CDF group has an invalid node count: " + source_label);
        }
        if (group.cdf_u.front() != amrex::Real(0.0)
            || group.cdf_u.back() != amrex::Real(1.0)) {
            throw std::runtime_error(
                "Conditional CDF group must have exact cdf_u endpoints 0 and 1: "
                + source_label);
        }
        for (std::size_t node = 0; node < group.cdf_u.size(); ++node) {
            amrex::Real const cdf = group.cdf_u[node];
            amrex::Real const value = group.values[node];
            if (!std::isfinite(static_cast<double>(cdf))
                || cdf < amrex::Real(0.0) || cdf > amrex::Real(1.0)
                || (node > 0U && !(cdf > group.cdf_u[node - 1U]))) {
                throw std::runtime_error(
                    "Conditional CDF probability nodes must be finite and strictly "
                    "increasing from 0 to 1: " + source_label);
            }
            if (!std::isfinite(static_cast<double>(value))
                || value < amrex::Real(0.0)
                || (node > 0U && value < group.values[node - 1U])) {
                throw std::runtime_error(
                    "Conditional inverse-CDF sampled values must be finite, "
                    "nonnegative, and nondecreasing: " + source_label);
            }
        }
    }
}

std::string rrea_sha256_bytes(std::string data)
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

std::string RreaSha256File(std::string const& path)
{
    return rrea_sha256_bytes(file_text(path));
}

amrex::Real RreaInteractionTable::Interpolate(amrex::Real energy_eV_query) const
{
    if (energy_eV.empty() || values.empty() || energy_eV.size() != values.size()) {
        amrex::Abort("RREA interaction table is empty or malformed: " + name);
    }
    if (!std::isfinite(static_cast<double>(energy_eV_query))
        || energy_eV_query < energy_eV.front() || energy_eV_query > energy_eV.back()) {
        std::ostringstream message;
        message << "RREA interaction table '" << name << "' query "
                << std::setprecision(17) << energy_eV_query
                << " eV is outside the certified inclusive range ["
                << energy_eV.front() << ", " << energy_eV.back()
                << "] eV; extrapolation/clamping is forbidden";
        amrex::Abort(message.str());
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
    amrex::Real t = amrex::Real(0.0);
    if (interpolation == "loglog_linear"
        || interpolation == "loglog_positive_with_zero_threshold"
        || interpolation == "logx_linear") {
        t = (std::log(energy_eV_query) - std::log(energy_eV[lo]))
            / (std::log(energy_eV[hi]) - std::log(energy_eV[lo]));
    } else if (interpolation == "linear") {
        t = (energy_eV_query - energy_eV[lo])
            / (energy_eV[hi] - energy_eV[lo]);
    } else {
        amrex::Abort(
            "Unsupported RREA interaction interpolation '" + interpolation
            + "' for table '" + name + "'");
    }
    if (interpolation == "loglog_linear"
        || (interpolation == "loglog_positive_with_zero_threshold"
            && values[lo] > amrex::Real(0.0)
            && values[hi] > amrex::Real(0.0))) {
        if (!(values[lo] > amrex::Real(0.0)) || !(values[hi] > amrex::Real(0.0))) {
            amrex::Abort(
                "loglog_linear requires positive bracketing values in table '"
                + name + "'");
        }
        return std::exp(std::log(values[lo])
            + t * (std::log(values[hi]) - std::log(values[lo])));
    }
    return values[lo] + t * (values[hi] - values[lo]);
}

void RreaInteractionTables::Load(std::string const& manifest_path)
{
    if (manifest_path.empty()) {
        throw std::runtime_error("rrea.interaction_table_manifest is required");
    }
    std::filesystem::path const manifest_fs(manifest_path);
    std::filesystem::path const manifest_dir = manifest_fs.parent_path();
    std::string const text = file_text(manifest_path);
    std::string const schema = json_string_or_number(text, "schema_version");
    if (schema != "6") {
        throw std::runtime_error(
            "Unsupported interaction manifest schema_version: " + schema
            + " (only production schema 6 is supported)");
    }
    amrex::Real gs_wentzel_transition_energy_eV = amrex::Real(0.0);
    amrex::Real schema6_gs_few_collision_threshold = amrex::Real(0.0);
    amrex::Real schema6_gs_isotropic_above_n = amrex::Real(0.0);
    std::string gs_low_energy_model;
    std::string wentzel_high_energy_model;
    std::string const scattering =
        json_object_or_empty(text, "elastic_scattering_model");
    if (scattering.empty()) {
        throw std::runtime_error(
            "schema-6 manifest is missing elastic_scattering_model");
    }
    gs_wentzel_transition_energy_eV = json_number_or_default(
        scattering, "transition_energy_eV", amrex::Real(-1.0));
    schema6_gs_few_collision_threshold = json_number_or_default(
        scattering, "few_collision_threshold_n", amrex::Real(-1.0));
    schema6_gs_isotropic_above_n = json_number_or_default(
        scattering, "isotropic_above_path_n", amrex::Real(-1.0));
    std::string const transition_policy =
        json_string_or_empty(scattering, "transition_policy");
    std::string const low_branch =
        json_string_or_empty(scattering, "low_energy_branch");
    std::string const high_branch =
        json_string_or_empty(scattering, "high_energy_branch");
    gs_low_energy_model = json_string_or_empty(scattering, "low_energy_model");
    wentzel_high_energy_model =
        json_string_or_empty(scattering, "high_energy_model");
    if (gs_wentzel_transition_energy_eV != kOption4GsWentzelTransitionEv
        || transition_policy != kOption4TransitionPolicy
        || low_branch != kOption4GsBranch
        || high_branch != kOption4WentzelBranch
        || gs_low_energy_model != kOption4GsModel
        || wentzel_high_energy_model != kOption4WentzelModel
        || schema6_gs_few_collision_threshold != kGsFewCollisionThresholdN
        || schema6_gs_isotropic_above_n != kGsIsotropicAboveN) {
        throw std::runtime_error(
            "schema-6 elastic_scattering_model does not match the pinned "
            "option4 GS<=100 MeV / WentzelVI>100 MeV contract");
    }
    for (char const* forbidden : kForbiddenRuntimeProxyFiles) {
        if (file_exists(manifest_dir / "mc_tables" / forbidden)) {
            throw std::runtime_error(
                std::string("schema-6 manifest refuses obsolete proxy table: ")
                + forbidden);
        }
    }

    std::map<std::string, RreaInteractionTable> tables;
    std::map<std::string, std::string> table_sha256s;
    amrex::Vector<RreaMollerCdfGroup> moller_cdf;
    std::map<std::string, amrex::Vector<RreaConditionalCdfGroup>> conditional_cdfs;
    std::map<std::string, std::string> conditional_active_rate_tables;
    amrex::Vector<RreaPhotoelectricSubshellCdfGroup> photoelectric_subshell_cdf;
    RreaElasticMfpTable electron_elastic_mfp;
    RreaElasticMfpTable positron_elastic_mfp;
    RreaGsAngleTable electron_gs_angle;
    RreaGsAngleTable positron_gs_angle;
    RreaGsAngleTable electron_wentzel_angle;
    RreaGsAngleTable positron_wentzel_angle;
    amrex::Vector<RreaPairEmpiricalBlock> pair_empirical_blocks;
    std::set<std::string> declared_table_names;
    for (auto const& object : table_objects(text)) {
        std::string const table_name = json_string(object, "name");
        if (!declared_table_names.emplace(table_name).second) {
            throw std::runtime_error(
                "Duplicate interaction table name in manifest: " + table_name);
        }
        std::string const table_kind = json_string_or_empty(object, "table_kind");
        if (table_kind == "gs_angle_cdf_2d"
            || table_kind == "wentzel_vi_angle_cdf_2d") {
            auto angle = load_gs_angle_table(manifest_dir, object);
            if (table_name == "electron_gs_angle_cdf_air") {
                if (table_kind != "gs_angle_cdf_2d") {
                    throw std::runtime_error(
                        "electron GS angle table has the wrong table_kind");
                }
                require_scattering_table_contract(
                    object, kOption4GsBranch, kOption4GsModel,
                    amrex::Real(1.0e3), gs_wentzel_transition_energy_eV);
                electron_gs_angle = std::move(angle);
            } else if (table_name == "positron_gs_angle_cdf_air") {
                if (table_kind != "gs_angle_cdf_2d") {
                    throw std::runtime_error(
                        "positron GS angle table has the wrong table_kind");
                }
                require_scattering_table_contract(
                    object, kOption4GsBranch, kOption4GsModel,
                    amrex::Real(1.0e3), gs_wentzel_transition_energy_eV);
                positron_gs_angle = std::move(angle);
            } else if (table_name == "electron_wentzel_vi_angle_cdf_air") {
                if (table_kind != "wentzel_vi_angle_cdf_2d") {
                    throw std::runtime_error(
                        "WentzelVI angle tables are valid only for production schema 6");
                }
                require_scattering_table_contract(
                    object, kOption4WentzelBranch, kOption4WentzelModel,
                    gs_wentzel_transition_energy_eV, amrex::Real(1.0e10));
                electron_wentzel_angle = std::move(angle);
            } else if (table_name == "positron_wentzel_vi_angle_cdf_air") {
                if (table_kind != "wentzel_vi_angle_cdf_2d") {
                    throw std::runtime_error(
                        "WentzelVI angle tables are valid only for production schema 6");
                }
                require_scattering_table_contract(
                    object, kOption4WentzelBranch, kOption4WentzelModel,
                    gs_wentzel_transition_energy_eV, amrex::Real(1.0e10));
                positron_wentzel_angle = std::move(angle);
            } else {
                throw std::runtime_error(
                    "Unexpected elastic angle CDF table: " + table_name);
            }
            table_sha256s.emplace(table_name, json_string(object, "sha256"));
            continue;
        }
        if (table_name == "electron_elastic_mfp_air" || table_name == "positron_elastic_mfp_air") {
            auto em = load_elastic_mfp_table(manifest_dir, object);
            if (table_name == "electron_elastic_mfp_air") {
                electron_elastic_mfp = std::move(em);
            } else {
                positron_elastic_mfp = std::move(em);
            }
            table_sha256s.emplace(table_name, json_string(object, "sha256"));
            continue;
        }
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
            std::string const active_rate_table =
                json_string_or_empty(object, "active_rate_table");
            if (!active_rate_table.empty()) {
                conditional_active_rate_tables.emplace(table_name, active_rate_table);
            }
            table_sha256s.emplace(table_name, json_string(object, "sha256"));
            if (table_name == "electron_moller_secondary_cdf_air") {
                // Keep the v2 sampler contract alive for shared electron-side code.
                auto const& generic = conditional_cdfs.at(table_name);
                for (auto const& group : generic) {
                    RreaMollerCdfGroup converted;
                    converted.primary_energy_eV = group.primary_energy_eV;
                    converted.cdf_u = group.cdf_u;
                    converted.secondary_energy_eV = group.values;
                    moller_cdf.push_back(std::move(converted));
                }
            }
            continue;
        }
        if (table_kind == "photoelectric_subshell_cdf") {
            if (!json_bool_or_default(object, "allow_duplicate_x", false)
                || json_string_or_empty(object, "duplicate_x_exact_policy")
                    != "low_side_at_exact_edge_high_side_immediately_above") {
                throw std::runtime_error(
                    "schema-6 photoelectric subshell CDF must declare the exact "
                    "low-side/high-side duplicate shell-edge policy");
            }
            photoelectric_subshell_cdf = load_photoelectric_subshell_cdf(manifest_dir, object);
            table_sha256s.emplace(table_name, json_string(object, "sha256"));
            continue;
        }
        std::string x_column = "energy_eV";
        auto table = load_table(manifest_dir, object, x_column);
        auto const [_, inserted] = tables.emplace(table.name, table);
        if (!inserted) {
            throw std::runtime_error("Duplicate interaction table name: " + table.name);
        }
        table_sha256s.emplace(table.name, table.sha256);
    }

    for (auto const& required : {
             "photon_compton_inverse_length_air",
             "photon_photoelectric_inverse_length_air",
             "photon_pair_nuclear_inverse_length_air",
             "photon_pair_triplet_inverse_length_air",
             "electron_collision_stopping_air",
             "electron_soft_radiative_stopping_air",
             "electron_hard_moller_inverse_length_air",
             "electron_tracked_brems_inverse_length_air",
             "electron_elastic_transport_inverse_length_air",
             "positron_collision_stopping_air",
             "positron_soft_radiative_stopping_air",
             "positron_hard_bhabha_inverse_length_air",
             "positron_tracked_brems_inverse_length_air",
             "positron_elastic_transport_inverse_length_air",
             "positron_annihilation_inverse_length_air",
         }) {
        if (tables.find(required) == tables.end()) {
            throw std::runtime_error(
                std::string("Missing required production schema-6 process column: ")
                + required);
        }
    }
    std::map<std::string, std::string> const expected_active_rates{
        {"electron_moller_secondary_cdf_air",
         "electron_hard_moller_inverse_length_air"},
        {"brems_photon_energy_cdf_air",
         "electron_tracked_brems_inverse_length_air"},
        {"positron_hard_bhabha_secondary_cdf_air",
         "positron_hard_bhabha_inverse_length_air"},
        {"positron_brems_photon_energy_cdf_air",
         "positron_tracked_brems_inverse_length_air"},
    };
    if (conditional_active_rate_tables != expected_active_rates) {
        throw std::runtime_error(
            "schema-6 conditional CDF active_rate_table mapping is missing or invalid");
    }
    // Both pinned option4 branches are mandatory.
    if (electron_elastic_mfp.energy_eV.empty() || positron_elastic_mfp.energy_eV.empty()) {
        throw std::runtime_error(
            "Missing required RREA elastic parameter table: "
            "{electron,positron}_elastic_mfp_air");
    }
    if (electron_gs_angle.energy_eV.empty() || positron_gs_angle.energy_eV.empty()) {
        throw std::runtime_error(
            "Missing required RREA GS angle table: "
            "{electron,positron}_gs_angle_cdf_air");
    }
    if (electron_wentzel_angle.energy_eV.empty()
        || positron_wentzel_angle.energy_eV.empty()) {
        throw std::runtime_error(
            "Missing required schema-6 WentzelVI angle table: "
            "{electron,positron}_wentzel_vi_angle_cdf_air");
    }
    for (auto const& required : {
             "electron_moller_secondary_cdf_air",
             "brems_photon_energy_cdf_air",
             "positron_hard_bhabha_secondary_cdf_air",
         }) {
        if (conditional_cdfs.find(required) == conditional_cdfs.end()) {
            throw std::runtime_error(
                std::string("Missing required schema-6 conditional CDF table: ")
                + required);
        }
    }
    std::map<std::string, std::string> artifact_hashes;
    for (std::string const& object :
         json_array_objects(text, "final_state_artifacts")) {
        std::string const path = json_string(object, "path");
        std::string const hash = json_string(object, "sha256");
        artifact_hashes.emplace(path, hash);
    }
    for (char const* relative : {
             "final_state/pair_final_state_samples_air.bin",
             "final_state/pair_final_state_samples_air.index.json"}) {
        auto const it = artifact_hashes.find(relative);
        if (it == artifact_hashes.end()) {
            throw std::runtime_error(
                std::string("schema-6 manifest is missing final-state artifact: ")
                + relative);
        }
        std::filesystem::path const path = manifest_dir / relative;
        if (RreaSha256File(path.string()) != it->second) {
            throw std::runtime_error(
                std::string("schema-6 final-state artifact SHA256 mismatch: ")
                + relative);
        }
    }
    pair_empirical_blocks = load_pair_empirical_blocks(
        manifest_dir / "final_state/pair_final_state_samples_air.bin",
        manifest_dir / "final_state/pair_final_state_samples_air.index.json");
    // positron_brems_spectrum_fix: Geant4-measured positron photon-energy CDF.
    if (conditional_cdfs.find("positron_brems_photon_energy_cdf_air") == conditional_cdfs.end()) {
        throw std::runtime_error(
            "Missing required schema-6 CDF table: "
            "positron_brems_photon_energy_cdf_air");
    }
    if (photoelectric_subshell_cdf.empty()) {
        throw std::runtime_error(
            "Missing required schema-6 table: photoelectric_subshell_cdf_air");
    }

    m_table_class = json_string_or_empty(text, "table_class");
    m_transport_model = json_string_or_empty(text, "transport_model");
    if (m_transport_model != "rrea_mc_pic_v6_geant4_10_7_4p04") {
        throw std::runtime_error(
            "schema-6 transport_model must be "
            "rrea_mc_pic_v6_geant4_10_7_4p04, got '" + m_transport_model + "'");
    }
    if (
            !json_bool_or_default(
                text, "manifest_path_and_sha_required_before_state_mutation", false)
            || !json_bool_or_default(
                text, "physics_off_only_with_explicit_sensitivity", false)
            || !json_bool_or_default(
                text,
                "hard_moller_secondary_suppression_only_with_explicit_sensitivity",
                false)
            || json_number_or_default(
                text, "live_probe_evidence_schema_version", amrex::Real(0.0))
                != amrex::Real(2.0)
            || json_string_or_empty(text, "production_model")
                != "rrea_mc_pic_v6_geant4_10_7_4p04"
            || json_string_or_empty(text, "validation_model")
                != "rrea_schema6_validation_debug"
            || json_string_or_empty(text, "transport_test_mode_policy")
                != (
                    "only_none_production_or_three_validation_only_correlated_ceiling_"
                    "fixtures_v1")) {
        throw std::runtime_error(
            "schema-6 manifest runtime production policy is missing or stale");
    }
    if (!json_bool_or_default(text, "photon_feedback_enabled", false)
        || !json_bool_or_default(text, "positron_transport_enabled", false)) {
        throw std::runtime_error(
            "schema-6 manifest must explicitly enable photon feedback and positron transport");
    }
    m_photon_feedback_enabled =
        json_bool_or_default(text, "photon_feedback_enabled", false);
    m_positron_transport_enabled =
        json_bool_or_default(text, "positron_transport_enabled", false);
    m_w_air_eV_per_ion_pair =
        json_number_or_default(text, "w_air_eV_per_ion_pair", amrex::Real(33.97));
    m_hard_moller_secondary_threshold_eV =
        json_number_or_default(text, "hard_moller_secondary_threshold_eV", amrex::Real(0.0));
    m_brems_photon_cutoff_fraction =
        json_number_or_default(text, "brems_photon_cutoff_fraction", amrex::Real(0.0));
    m_brems_absolute_cutoff_eV =
        json_number_or_default(text, "brems_absolute_cutoff_eV", amrex::Real(0.0));
    // Required, not defaulted: every rate below is linear in density_ratio, so
    // a missing reference density would silently rescale all of transport.  The
    // NaN default makes "absent" and "malformed" fail the same way.
    m_reference_density_kg_m3 = json_number_or_default(
        text,
        "reference_density_kg_m3",
        std::numeric_limits<amrex::Real>::quiet_NaN());
    if (!std::isfinite(static_cast<double>(m_reference_density_kg_m3))
        || !(m_reference_density_kg_m3 > amrex::Real(0.0))) {
        throw std::runtime_error(
            "schema-6 manifest must declare a finite positive "
            "reference_density_kg_m3");
    }
    if (!(m_hard_moller_secondary_threshold_eV > amrex::Real(0.0))
        || !std::isfinite(static_cast<double>(m_hard_moller_secondary_threshold_eV))) {
        throw std::runtime_error(
            "schema-6 hard_moller_secondary_threshold_eV must be finite and positive");
    }
    if (m_brems_photon_cutoff_fraction != amrex::Real(0.05)
        || m_brems_absolute_cutoff_eV != amrex::Real(1000.0)) {
        throw std::runtime_error(
            "schema-6 brems production contract requires cutoff fraction 0.05 "
            "and absolute cutoff 1000 eV");
    }
    ValidateRreaPhysicalTransportScales(text);
    m_manifest_sha256 = RreaSha256File(manifest_path);
    m_tables = std::move(tables);
    m_table_sha256s = std::move(table_sha256s);
    m_moller_cdf = std::move(moller_cdf);
    m_conditional_cdfs = std::move(conditional_cdfs);
    m_photoelectric_subshell_cdf = std::move(photoelectric_subshell_cdf);
    m_electron_elastic_mfp = std::move(electron_elastic_mfp);
    m_positron_elastic_mfp = std::move(positron_elastic_mfp);
    m_electron_gs_angle = std::move(electron_gs_angle);
    m_positron_gs_angle = std::move(positron_gs_angle);
    m_electron_wentzel_angle = std::move(electron_wentzel_angle);
    m_positron_wentzel_angle = std::move(positron_wentzel_angle);
    m_pair_empirical_blocks = std::move(pair_empirical_blocks);
    m_gs_few_collision_threshold = schema6_gs_few_collision_threshold;
    m_gs_isotropic_above_n = schema6_gs_isotropic_above_n;
    m_gs_wentzel_transition_energy_eV = gs_wentzel_transition_energy_eV;
    if (!std::isfinite(static_cast<double>(m_gs_few_collision_threshold))
        || !std::isfinite(static_cast<double>(m_gs_isotropic_above_n))
        || !(m_gs_few_collision_threshold > amrex::Real(0.0))
        || !(m_gs_isotropic_above_n > m_gs_few_collision_threshold)) {
        throw std::runtime_error(
            "elastic scattering path thresholds must be finite, positive, and increasing");
    }
    auto const charged_range = json_number_pair(text, "charged_energy_range_eV");
        auto const photon_range = json_number_pair(text, "photon_energy_range_eV");
        auto const charged_child_range =
            json_number_pair(text, "charged_transport_range_eV");
        auto const photon_primary_range =
            json_number_pair(text, "photon_primary_transport_range_eV");
        if (charged_range[0] != amrex::Real(1.0e3)
            || charged_range[1] != amrex::Real(1.0e10)
            || photon_range[0] != amrex::Real(1.0e3)
            || photon_range[1] != amrex::Real(1.0e11)) {
            throw std::runtime_error(
                "schema-6 manifest certified ranges must be exactly 1 keV..10 GeV "
                "for charged particles and 1 keV..100 GeV for photons");
        }
        if (
            charged_child_range != charged_range
            || photon_primary_range != photon_range
            || !json_bool_or_default(text, "no_clamping_or_extrapolation", false)
            || json_string_or_empty(text, "atomic_precommit_policy")
                != (
                    "collective_abort_before_any_particle_source_ledger_or_rng_state_commit_"
                    "if_a_tracked_photon_generated_charged_product_is_nonfinite_negative_"
                    "or_above_10GeV")
            || json_string_or_empty(text, "cascade_continuation_claim")
                != (
                    "photon_process_rates_and_primary_transport_are_certified_through_100GeV;_"
                    "coupled_charged_cascade_continuation_is_not_certified_when_any_generated_"
                    "charged_product_exceeds_10GeV")
            || json_string_or_empty(text, "subfloor_electron_policy")
                != (
                    "demote_full_weight_to_low_energy_electron_fluid_and_deposit_only_"
                    "strictly_positive_kinetic_energy")) {
            throw std::runtime_error(
                "schema-6 manifest photon/charged-secondary range policy is missing or stale; "
                "charged products above 10 GeV must abort atomically without clamping");
        }
        m_electron_certified_range = {charged_range[0], charged_range[1]};
        m_positron_certified_range = m_electron_certified_range;
        m_photon_certified_range = {photon_range[0], photon_range[1]};
        auto require_coverage = [this](
            char const* table_name,
            RreaCertifiedEnergyRange const& range,
            char const* species) {
            auto const& table = Require(table_name);
            if (table.energy_eV.empty()
                || table.energy_eV.front() != range.min_eV
                || table.energy_eV.back() != range.max_eV) {
                std::ostringstream message;
                message << "schema-6 " << species << " table '" << table_name
                        << "' does not cover the certified inclusive range ["
                        << range.min_eV << ", " << range.max_eV << "] eV";
                throw std::runtime_error(message.str());
            }
        };
        for (char const* name : {
                 "electron_collision_stopping_air",
                 "electron_soft_radiative_stopping_air",
                 "electron_hard_moller_inverse_length_air",
                 "electron_tracked_brems_inverse_length_air",
                 "electron_elastic_transport_inverse_length_air"}) {
            require_coverage(name, m_electron_certified_range, "electron");
        }
        for (char const* name : {
                 "positron_collision_stopping_air",
                 "positron_soft_radiative_stopping_air",
                 "positron_hard_bhabha_inverse_length_air",
                 "positron_tracked_brems_inverse_length_air",
                 "positron_elastic_transport_inverse_length_air",
                 "positron_annihilation_inverse_length_air"}) {
            require_coverage(name, m_positron_certified_range, "positron");
        }
        for (char const* name : {
                 "photon_compton_inverse_length_air",
                 "photon_photoelectric_inverse_length_air",
                 "photon_pair_nuclear_inverse_length_air",
                 "photon_pair_triplet_inverse_length_air"}) {
            require_coverage(name, m_photon_certified_range, "photon");
        }
        auto require_group_coverage = [this, &conditional_active_rate_tables](
            char const* name, RreaCertifiedEnergyRange const& range) {
            auto const it = m_conditional_cdfs.find(name);
            auto const active_it = conditional_active_rate_tables.find(name);
            if (it == m_conditional_cdfs.end() || it->second.empty()
                || active_it == conditional_active_rate_tables.end()) {
                throw std::runtime_error(
                    std::string("schema-6 conditional table lacks its active-rate contract: ")
                    + name);
            }
            auto const& rate = Require(active_it->second);
            auto const first_positive = std::find_if(
                rate.values.begin(), rate.values.end(),
                [](amrex::Real value) { return value > amrex::Real(0.0); });
            if (first_positive == rate.values.end()) {
                throw std::runtime_error(
                    std::string("schema-6 conditional active-rate table has no positive node: ")
                    + active_it->second);
            }
            std::size_t const active_index = static_cast<std::size_t>(
                std::distance(rate.values.begin(), first_positive));
            // The rate is linearly opened from the final explicit zero node to
            // the first positive node.  A deterministic limiting CDF is stored
            // at that zero-rate node but is never queried at the node itself;
            // it supplies the mathematically required one-sided interpolation
            // immediately above threshold without inventing zero-statistics
            // Geant4 emissions.
            std::size_t const cdf_start_index = active_index > 0U
                ? active_index - 1U : active_index;
            amrex::Real const cdf_start = rate.energy_eV[cdf_start_index];
            if (rate.interpolation != "loglog_positive_with_zero_threshold"
                || it->second.front().primary_energy_eV != cdf_start
                || it->second.back().primary_energy_eV != range.max_eV) {
                throw std::runtime_error(
                    std::string("schema-6 conditional table does not exactly cover the ")
                    + "one-sided active-rate interpolation domain: " + name);
            }
        };
        for (char const* name : {
                 "electron_moller_secondary_cdf_air",
                 "brems_photon_energy_cdf_air",
                 "positron_hard_bhabha_secondary_cdf_air",
                 "positron_brems_photon_energy_cdf_air"}) {
            require_group_coverage(name, m_electron_certified_range);
        }
        auto require_elastic_coverage = [](RreaElasticMfpTable const& table) {
            return !table.energy_eV.empty()
                && table.energy_eV.front() == amrex::Real(1.0e3)
                && table.energy_eV.back() == amrex::Real(1.0e10);
        };
        auto require_angle_coverage = [this](
            RreaGsAngleTable const& table,
            amrex::Real min_eV,
            amrex::Real max_eV) {
            return !table.energy_eV.empty()
                && table.energy_eV.front() == min_eV
                && table.energy_eV.back() == max_eV
                && !table.path_n.empty()
                && table.path_n.front() <= m_gs_few_collision_threshold
                && table.path_n.back() >= m_gs_isotropic_above_n;
        };
        if (!require_elastic_coverage(m_electron_elastic_mfp)
            || !require_elastic_coverage(m_positron_elastic_mfp)) {
            throw std::runtime_error(
                "schema-6 elastic parameter tables must cover 1 keV through 10 GeV");
        }
        auto require_transport_anchor_consistency = [this](
            RreaElasticMfpTable const& parameters,
            char const* inverse_length_table) {
            auto const& inverse_length = Require(inverse_length_table);
            for (std::size_t i = 0; i < parameters.energy_eV.size(); ++i) {
                amrex::Real const inverse_m =
                    inverse_length.Interpolate(parameters.energy_eV[i]);
                amrex::Real const product =
                    inverse_m * parameters.transport_mfp_m_stp[i];
                if (!std::isfinite(static_cast<double>(product))
                    || std::abs(product - amrex::Real(1.0)) > amrex::Real(0.01)) {
                    std::ostringstream message;
                    message << "schema-6 elastic transport-rate authority disagrees "
                            << "with the GS/Wentzel G1 audit anchor by more than 1% at "
                            << std::setprecision(17) << parameters.energy_eV[i]
                            << " eV: " << inverse_length_table;
                    throw std::runtime_error(message.str());
                }
            }
        };
        require_transport_anchor_consistency(
            m_electron_elastic_mfp,
            "electron_elastic_transport_inverse_length_air");
        require_transport_anchor_consistency(
            m_positron_elastic_mfp,
            "positron_elastic_transport_inverse_length_air");
        if (!require_angle_coverage(
                m_electron_gs_angle,
                m_electron_certified_range.min_eV,
                m_gs_wentzel_transition_energy_eV)
            || !require_angle_coverage(
                m_positron_gs_angle,
                m_positron_certified_range.min_eV,
                m_gs_wentzel_transition_energy_eV)) {
            throw std::runtime_error(
                "schema-6 option4 GS angle tables must exactly cover 1 keV "
                "through the inclusive 100 MeV transition and the certified path range");
        }
        if (!require_angle_coverage(
                m_electron_wentzel_angle,
                m_gs_wentzel_transition_energy_eV,
                m_electron_certified_range.max_eV)
            || !require_angle_coverage(
                m_positron_wentzel_angle,
                m_gs_wentzel_transition_energy_eV,
                m_positron_certified_range.max_eV)) {
            throw std::runtime_error(
                "schema-6 option4 WentzelVI angle tables must exactly cover the "
                "100 MeV transition through 10 GeV and the certified path range");
        }
    if (m_photoelectric_subshell_cdf.empty()
        || m_photoelectric_subshell_cdf.front().primary_energy_eV
            != m_photon_certified_range.min_eV
        || m_photoelectric_subshell_cdf.back().primary_energy_eV
            != m_photon_certified_range.max_eV) {
        throw std::runtime_error(
            "schema-6 photoelectric subshell CDF must cover 1 keV through 100 GeV");
    }
    // Mean energy carried off per discrete hard-Moller event, tabulated once on
    // the hard-Moller rate grid.  ElectronHardMollerEnergyLoss turns it into a
    // drag; doing the quadrature here keeps that accessor allocation-free in
    // the per-particle path.
    {
        auto const& rate = Require("electron_hard_moller_inverse_length_air");
        m_hard_moller_mean_secondary_eV.assign(rate.energy_eV.size(), amrex::Real(0.0));
        amrex::Real const open_above_eV =
            amrex::Real(2.0) * m_hard_moller_secondary_threshold_eV;
        int const samples = 4096;
        for (std::size_t i = 0; i < rate.energy_eV.size(); ++i) {
            amrex::Real const energy_eV = rate.energy_eV[i];
            // Below twice the cut there is no phase space, and the CDF is not
            // defined outside its own tabulated primary range.
            if (!(energy_eV > open_above_eV) || m_moller_cdf.empty()
                || energy_eV < m_moller_cdf.front().primary_energy_eV
                || energy_eV > m_moller_cdf.back().primary_energy_eV) {
                continue;
            }
            double mean = 0.0;
            for (int s = 0; s < samples; ++s) {
                mean += static_cast<double>(SampleMollerSecondaryEnergy(
                    energy_eV,
                    amrex::Real((static_cast<double>(s) + 0.5) / samples)));
            }
            m_hard_moller_mean_secondary_eV[i] =
                amrex::Real(mean / static_cast<double>(samples));
        }
    }
    m_loaded = true;
}

void RreaInteractionTables::RequireProductionSchema6() const
{
    if (!m_loaded) {
        amrex::Abort("RREA production transport requires loaded interaction tables");
    }
}

RreaInteractionTable const& RreaInteractionTables::Require(std::string const& name) const
{
    auto const it = m_tables.find(name);
    if (it == m_tables.end()) {
        amrex::Abort("RREA interaction table not loaded: " + name);
    }
    return it->second;
}

void RreaInteractionTables::RequireSchema6SamplerEnergy(
    char const* sampler,
    char const* species,
    RreaCertifiedEnergyRange const& certified_range,
    amrex::Real energy_eV,
    bool allow_exact_zero) const
{
    if (allow_exact_zero && energy_eV == amrex::Real(0.0)) {
        return;
    }
    if (!std::isfinite(static_cast<double>(energy_eV))
        || !certified_range.Contains(energy_eV)) {
        std::ostringstream message;
        message << sampler << ": schema-6 " << species << " energy "
                << std::setprecision(17) << energy_eV
                << " eV is outside the certified inclusive range ["
                << certified_range.min_eV << ", " << certified_range.max_eV
                << "] eV; endpoint clamping and extrapolation are forbidden";
        if (allow_exact_zero) {
            message << " (exact zero is the only permitted physical exception)";
        }
        amrex::Abort(message.str());
    }
}

amrex::Real RreaInteractionTables::ProbeTableValue(
    std::string const& name, amrex::Real energy_eV) const
{
    return Require(name).Interpolate(energy_eV);
}

RreaPhotonProcessInverseLengths RreaInteractionTables::PhotonProcessInverseLengths(
    amrex::Real energy_eV, amrex::Real density_ratio) const
{
    if (!std::isfinite(static_cast<double>(density_ratio))
        || density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("PhotonProcessInverseLengths density_ratio must be finite and positive");
    }
    if (!m_photon_certified_range.Contains(energy_eV)) {
        std::ostringstream message;
        message << "schema-6 photon energy " << std::setprecision(17)
                << energy_eV << " eV is outside the certified inclusive range ["
                << m_photon_certified_range.min_eV << ", "
                << m_photon_certified_range.max_eV << "] eV";
        amrex::Abort(message.str());
    }
    return RreaPhotonProcessInverseLengths{
        Require("photon_compton_inverse_length_air").Interpolate(energy_eV)
            * density_ratio,
        Require("photon_photoelectric_inverse_length_air").Interpolate(energy_eV)
            * density_ratio,
        Require("photon_pair_nuclear_inverse_length_air").Interpolate(energy_eV)
            * density_ratio,
        Require("photon_pair_triplet_inverse_length_air").Interpolate(energy_eV)
            * density_ratio};
}

RreaElectronTransportCoefficients RreaInteractionTables::ElectronTransportCoefficients(
    amrex::Real energy_eV, amrex::Real density_ratio) const
{
    if (!std::isfinite(static_cast<double>(density_ratio))
        || density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("ElectronTransportCoefficients density_ratio must be finite and positive");
    }
    if (!m_electron_certified_range.Contains(energy_eV)) {
        std::ostringstream message;
        message << "schema-6 electron energy " << std::setprecision(17)
                << energy_eV << " eV is outside the certified inclusive range ["
                << m_electron_certified_range.min_eV << ", "
                << m_electron_certified_range.max_eV << "] eV";
        amrex::Abort(message.str());
    }
    return RreaElectronTransportCoefficients{
        Require("electron_collision_stopping_air").Interpolate(energy_eV)
            * density_ratio,
        Require("electron_soft_radiative_stopping_air").Interpolate(energy_eV)
            * density_ratio,
        Require("electron_hard_moller_inverse_length_air").Interpolate(energy_eV)
            * density_ratio,
        Require("electron_tracked_brems_inverse_length_air").Interpolate(energy_eV)
            * density_ratio,
        Require("electron_elastic_transport_inverse_length_air").Interpolate(energy_eV)
            * density_ratio};
}

RreaPositronTransportCoefficients RreaInteractionTables::PositronTransportCoefficients(
    amrex::Real energy_eV, amrex::Real density_ratio) const
{
    if (!std::isfinite(static_cast<double>(density_ratio))
        || density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("PositronTransportCoefficients density_ratio must be finite and positive");
    }
    if (!m_positron_certified_range.Contains(energy_eV)) {
        std::ostringstream message;
        message << "schema-6 positron energy " << std::setprecision(17)
                << energy_eV << " eV is outside the certified inclusive range ["
                << m_positron_certified_range.min_eV << ", "
                << m_positron_certified_range.max_eV << "] eV";
        amrex::Abort(message.str());
    }
    return RreaPositronTransportCoefficients{
        Require("positron_collision_stopping_air").Interpolate(energy_eV)
            * density_ratio,
        Require("positron_soft_radiative_stopping_air").Interpolate(energy_eV)
            * density_ratio,
        Require("positron_hard_bhabha_inverse_length_air").Interpolate(energy_eV)
            * density_ratio,
        Require("positron_tracked_brems_inverse_length_air").Interpolate(energy_eV)
            * density_ratio,
        Require("positron_elastic_transport_inverse_length_air").Interpolate(energy_eV)
            * density_ratio,
        Require("positron_annihilation_inverse_length_air").Interpolate(energy_eV)
            * density_ratio};
}

bool RreaInteractionTables::MinTableValueInRange(
    std::string const& name,
    amrex::Real lo_eV,
    amrex::Real hi_eV,
    amrex::Real& min_value) const noexcept
{
    auto const it = m_tables.find(name);
    if (it == m_tables.end() || it->second.energy_eV.empty() || !(lo_eV <= hi_eV)) {
        return false;
    }
    auto const& table = it->second;
    if (lo_eV < table.energy_eV.front() || hi_eV > table.energy_eV.back()) {
        return false;
    }
    amrex::Real const lo = lo_eV;
    amrex::Real const hi = hi_eV;
    amrex::Real best = std::min(table.Interpolate(lo), table.Interpolate(hi));
    for (std::size_t i = 0; i < table.energy_eV.size(); ++i) {
        if (table.energy_eV[i] >= lo && table.energy_eV[i] <= hi) {
            best = std::min(best, table.values[i]);
        }
    }
    min_value = best;
    return true;
}

amrex::Real RreaInteractionTables::ElectronCollisionLoss(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    amrex::Real const loss_stp_eV_per_m =
        Require("electron_collision_stopping_air").Interpolate(energy_eV);
    return loss_stp_eV_per_m
        * density_ratio
        * DebugSensitivityScale(
            DebugTransportSensitivityOptions().electron_collision_loss);
}

amrex::Real RreaInteractionTables::ElectronEffectiveDrag(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    amrex::Real const drag_stp_eV_per_m =
        Require("electron_collision_stopping_air").Interpolate(energy_eV);
    return drag_stp_eV_per_m * density_ratio;
}

amrex::Real RreaInteractionTables::ElectronHardMollerMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    // Validate the certified energy before the zero-phase-space guard; an
    // out-of-range query must never be disguised as an infinite MFP.
    amrex::Real const inverse_m_stp =
        Require("electron_hard_moller_inverse_length_air").Interpolate(energy_eV);
    // The rate table is exactly zero at 2*Tcut and authoritative immediately
    // above it.  Do not widen that zero-rate point into an unmodelled band.
    if (m_hard_moller_secondary_threshold_eV > amrex::Real(0.0)
        && energy_eV <= amrex::Real(2.0) * m_hard_moller_secondary_threshold_eV) {
        return amrex::Real(1.0e99);
    }
    return mean_free_path_from_inverse_length(
        inverse_m_stp * density_ratio)
        * DebugSensitivityScale(DebugTransportSensitivityOptions().hard_moller_mfp);
}

amrex::Real RreaInteractionTables::ElectronHardMollerEnergyLoss(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    // Mean drag from the DISCRETE delta-ray channel: <T> / lambda_hardMoller.
    // The parent's actual loss is realized stochastically by sampled Moller
    // events, so this must never be added to the continuous drag that transport
    // applies -- that would double-count.  It exists because restricted
    // stopping power alone is not the break-even criterion: at the 1.2 MeV
    // minimum it is 180.5 kV/m against a true total of 199.4, and a runaway
    // gate built on the restricted value fires about 10 percent too easily.
    auto const& rate = Require("electron_hard_moller_inverse_length_air");
    amrex::Real const inverse_m_stp = rate.Interpolate(energy_eV);
    if (!(inverse_m_stp > amrex::Real(0.0))
        || m_hard_moller_mean_secondary_eV.size() != rate.energy_eV.size()) {
        return amrex::Real(0.0);
    }
    amrex::Real const mean_secondary_eV = interp_semilogx_strict(
        rate.energy_eV, m_hard_moller_mean_secondary_eV, energy_eV);
    if (!(mean_secondary_eV > amrex::Real(0.0))) {
        return amrex::Real(0.0);
    }
    return mean_secondary_eV * inverse_m_stp * density_ratio;
}

amrex::Real RreaInteractionTables::ElectronElasticTransportMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return mean_free_path_from_inverse_length(
        ElectronTransportCoefficients(energy_eV, density_ratio)
            .elastic_transport_inverse_m);
}

// --- GS / Wentzel elastic runtime accessors ----------------------------------

namespace {

// Apply the explicit scattering sensitivity scale to every elastic branch.
amrex::Real apply_electron_theta_debug_scale(bool is_positron, amrex::Real cos_theta)
{
    if (is_positron) {
        return cos_theta;
    }
    amrex::Real const scale = DebugSensitivityScale(
        DebugTransportSensitivityOptions().electron_scattering_theta);
    if (scale == amrex::Real(1.0)) {
        return cos_theta;
    }
    double const clamped =
        std::min(std::max(static_cast<double>(cos_theta), -1.0), 1.0);
    return static_cast<amrex::Real>(
        std::cos(static_cast<double>(scale) * std::acos(clamped)));
}

}  // namespace

amrex::Real RreaInteractionTables::ElasticMeanFreePath(
    bool is_positron, amrex::Real energy_eV, amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    auto const& tab = is_positron ? m_positron_elastic_mfp : m_electron_elastic_mfp;
    if (tab.energy_eV.empty()) {
        amrex::Abort("ElasticMeanFreePath: elastic collision-MFP table not loaded");
    }
    // The production scale is exactly 1.0; explicit validation sensitivities
    // can still isolate the electron elastic-MFP contribution.
    amrex::Real const mfp_scale = is_positron
        ? amrex::Real(1.0)
        : DebugSensitivityScale(
              DebugTransportSensitivityOptions().electron_wentzel_mfp);
    // This is the collision MFP used in n=s/lambda_el by the few-collision and
    // conditional-angle samplers. It is deliberately distinct from the
    // unified coefficient table's elastic *transport* inverse length (1/lambda1).
    // STP collision MFP shortens with density (lambda = lambda_stp/rho_ratio).
    return interp_semilogx_strict(tab.energy_eV, tab.elastic_mfp_m_stp, energy_eV)
        * mfp_scale / density_ratio;
}

amrex::Real RreaInteractionTables::ScreeningEta(bool is_positron, amrex::Real energy_eV) const
{
    auto const& tab = is_positron ? m_positron_elastic_mfp : m_electron_elastic_mfp;
    if (tab.energy_eV.empty()) {
        amrex::Abort("ScreeningEta: elastic parameter table not loaded");
    }
    return interp_semilogx_strict(tab.energy_eV, tab.screening_eta, energy_eV);
}

amrex::Real RreaInteractionTables::SampleGsCosTheta(
    bool is_positron, amrex::Real energy_eV, amrex::Real path_n, amrex::Real cdf_u) const
{
    auto const& certified = is_positron
        ? m_positron_certified_range
        : m_electron_certified_range;
    RequireSchema6SamplerEnergy(
        "SampleGsCosTheta",
        is_positron ? "positron" : "electron",
        certified,
        energy_eV);
    if (!std::isfinite(static_cast<double>(cdf_u))
        || cdf_u < amrex::Real(0.0)
        || cdf_u > amrex::Real(1.0)) {
        amrex::Abort("SampleGsCosTheta: schema-6 CDF query must be in [0,1]");
    }
    bool const use_gs = energy_eV <= m_gs_wentzel_transition_energy_eV;
    RreaGsAngleTable const* tab = nullptr;
    if (is_positron) {
        tab = use_gs ? &m_positron_gs_angle : &m_positron_wentzel_angle;
    } else {
        tab = use_gs ? &m_electron_gs_angle : &m_electron_wentzel_angle;
    }
    if (tab == nullptr || tab->energy_eV.empty()) {
        amrex::Abort("SampleGsCosTheta: selected elastic angle table is not loaded");
    }
    if (!std::isfinite(static_cast<double>(energy_eV))
        || energy_eV < tab->energy_eV.front()
        || energy_eV > tab->energy_eV.back()) {
        amrex::Abort("SampleGsCosTheta: energy is outside the selected model branch");
    }
    amrex::Real const u = cdf_u;
    if (!std::isfinite(static_cast<double>(path_n))
        || path_n < m_gs_few_collision_threshold) {
        amrex::Abort(
            "SampleGsCosTheta: path n is below the multiple-scattering branch "
            "or is non-finite");
    }
    if (path_n >= m_gs_isotropic_above_n) {
        return amrex::Real(2.0) * u - amrex::Real(1.0);  // isotropic
    }
    amrex::Real const cos_theta = sample_gs_angle_cos(*tab, energy_eV, path_n, u);
    return apply_electron_theta_debug_scale(is_positron, cos_theta);
}

amrex::Real RreaInteractionTables::SampleSingleElasticCosTheta(
    bool is_positron, amrex::Real energy_eV, amrex::Real cdf_u) const
{
    RequireSchema6SamplerEnergy(
        "SampleSingleElasticCosTheta",
        is_positron ? "positron" : "electron",
        is_positron ? m_positron_certified_range : m_electron_certified_range,
        energy_eV);
    // Analytic screened-Rutherford inverse-CDF draw.
    amrex::Real const eta = ScreeningEta(is_positron, energy_eV);
    amrex::Real const u = std::min(std::max(cdf_u, amrex::Real(0.0)), amrex::Real(1.0) - amrex::Real(1.0e-15));
    amrex::Real const cos_theta =
        amrex::Real(1.0) - amrex::Real(2.0) * eta * u / (amrex::Real(1.0) + eta - u);
    return apply_electron_theta_debug_scale(is_positron, cos_theta);
}

amrex::Real RreaInteractionTables::SamplePositronBremsstrahlungPhotonEnergy(
    amrex::Real primary_energy_eV, amrex::Real cdf_u) const
{
    RequireSchema6SamplerEnergy(
        "SamplePositronBremsstrahlungPhotonEnergy",
        "positron",
        m_positron_certified_range,
        primary_energy_eV);
    auto const it = m_conditional_cdfs.find("positron_brems_photon_energy_cdf_air");
    if (it == m_conditional_cdfs.end()) {
        amrex::Abort("SamplePositronBremsstrahlungPhotonEnergy: positron brems CDF not loaded");
    }
    return sample_conditional_cdf(it->second, primary_energy_eV, cdf_u, /*log_interp=*/true);
}

amrex::Real RreaInteractionTables::RunawayThresholdField(amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    if (m_tables.find("electron_runaway_threshold_air") == m_tables.end()) {
        return amrex::Real(284000.0) * density_ratio;
    }
    return Require("electron_runaway_threshold_air").Interpolate(density_ratio);
}

amrex::Real RreaInteractionTables::SampleMollerSecondaryEnergy(
    amrex::Real primary_energy_eV,
    amrex::Real cdf_u) const
{
    RequireSchema6SamplerEnergy(
        "SampleMollerSecondaryEnergy",
        "electron",
        m_electron_certified_range,
        primary_energy_eV);
    if (m_moller_cdf.empty()) {
        amrex::Abort("Moller CDF table is not loaded");
    }
    if (!std::isfinite(static_cast<double>(primary_energy_eV))
        || primary_energy_eV < m_moller_cdf.front().primary_energy_eV
        || primary_energy_eV > m_moller_cdf.back().primary_energy_eV) {
        std::ostringstream message;
        message << "Moller CDF primary energy " << std::setprecision(17)
                << primary_energy_eV << " eV is outside the inclusive range ["
                << m_moller_cdf.front().primary_energy_eV << ", "
                << m_moller_cdf.back().primary_energy_eV
                << "] eV; endpoint clamping is forbidden";
        amrex::Abort(message.str());
    }
    cdf_u = std::max(amrex::Real(0.0), std::min(amrex::Real(1.0), cdf_u));

    auto const sample_group = [cdf_u](RreaMollerCdfGroup const& group) {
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
        [](RreaMollerCdfGroup const& group, amrex::Real energy) {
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

amrex::Real RreaInteractionTables::ElectronSoftRadiativeDrag(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return Require("electron_soft_radiative_stopping_air").Interpolate(energy_eV)
        * density_ratio
        * DebugSensitivityScale(
            DebugTransportSensitivityOptions().soft_radiative_drag);
}

amrex::Real RreaInteractionTables::ElectronBremsstrahlungMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return mean_free_path_from_inverse_length(
        Require("electron_tracked_brems_inverse_length_air").Interpolate(energy_eV)
            * density_ratio);
}

amrex::Real RreaInteractionTables::SampleBremsstrahlungPhotonEnergy(
    amrex::Real primary_energy_eV,
    amrex::Real cdf_u) const
{
    RequireSchema6SamplerEnergy(
        "SampleBremsstrahlungPhotonEnergy",
        "electron",
        m_electron_certified_range,
        primary_energy_eV);
    auto const it = m_conditional_cdfs.find("brems_photon_energy_cdf_air");
    if (it == m_conditional_cdfs.end()) {
        amrex::Abort("brems_photon_energy_cdf_air is not loaded");
    }
    return sample_conditional_cdf(it->second, primary_energy_eV, cdf_u, true);
}

amrex::Real RreaInteractionTables::SampleBremsstrahlungCosTheta(
    amrex::Real primary_energy_eV,
    amrex::Real cdf_u) const
{
    RequireSchema6SamplerEnergy(
        "SampleBremsstrahlungCosTheta",
        "charged-lepton",
        m_electron_certified_range,
        primary_energy_eV);
    // Geant4/Tsai two-component contract (brems_tsai_angle_sampler_fix,
    // audit F8).  The table contract is
    //   f(u) = C [ u exp(-a u) + d u exp(-3 a u) ],  a = 0.625, d = 27,
    //   theta = u * m_e c^2 / E_total,
    // i.e. a 0.25/0.75 mixture of Gamma(2, a) and Gamma(2, 3a) in u
    // (component weights 1/a^2 : d/(9 a^2) = 9 : d).  The previous
    // runtime used a plain exponential theta = -(1/gamma) ln(1-u), whose
    // mean and rms are 1.6x too forward.  Sampled here by deterministic
    // bisection of the closed-form mixture CDF
    //   CDF(u) = w1 G(u; a) + w2 G(u; 3a),
    //   G(u; L) = 1 - (1 + L u) exp(-L u).
    cdf_u = std::max(amrex::Real(0.0), std::min(amrex::Real(1.0), cdf_u));
    amrex::Real constexpr tsai_a = amrex::Real(0.625);
    amrex::Real constexpr tsai_d = amrex::Real(27.0);
    amrex::Real constexpr w1 = amrex::Real(9.0) / (amrex::Real(9.0) + tsai_d);
    amrex::Real constexpr w2 = amrex::Real(1.0) - w1;
    auto gamma2_cdf = [](amrex::Real u, amrex::Real rate) {
        amrex::Real const x = rate * u;
        return amrex::Real(1.0) - (amrex::Real(1.0) + x) * std::exp(-x);
    };
    auto mixture_cdf = [&](amrex::Real u) {
        return w1 * gamma2_cdf(u, tsai_a) + w2 * gamma2_cdf(u, amrex::Real(3.0) * tsai_a);
    };
    amrex::Real lo = amrex::Real(0.0);
    amrex::Real hi = amrex::Real(60.0);  // CDF(60) == 1 to double precision
    for (int iter = 0; iter < 60; ++iter) {
        amrex::Real const mid = amrex::Real(0.5) * (lo + hi);
        if (mixture_cdf(mid) < cdf_u) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    amrex::Real const u_tsai = amrex::Real(0.5) * (lo + hi);
    amrex::Real const gamma_tot = amrex::Real(1.0)
        + std::max(primary_energy_eV, amrex::Real(0.0)) / kElectronRestEnergyEv;
    amrex::Real const theta = u_tsai / std::max(gamma_tot, amrex::Real(1.0));
    return std::cos(std::min(theta, amrex::Real(rrea::pi)));
}

amrex::Real RreaInteractionTables::PhotonFeedbackMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return mean_free_path_from_inverse_length(
        PhotonProcessInverseLengths(energy_eV, density_ratio).TotalPerM());
}

RreaPhotonChannel RreaInteractionTables::SamplePhotonChannel(
    amrex::Real energy_eV,
    amrex::Real cdf_u) const
{
    RequireSchema6SamplerEnergy(
        "SamplePhotonChannel", "photon", m_photon_certified_range, energy_eV);
    cdf_u = std::max(amrex::Real(0.0), std::min(amrex::Real(1.0), cdf_u));
    auto const rates = PhotonProcessInverseLengths(
        energy_eV, amrex::Real(1.0));
    amrex::Real const total = rates.TotalPerM();
    if (!(total > amrex::Real(0.0))
        || !std::isfinite(static_cast<double>(total))) {
        amrex::Abort("schema-6 photon process inverse lengths sum to zero/non-finite");
    }
    amrex::Real const target = cdf_u * total;
    if (target < rates.compton_per_m) {
        return RreaPhotonChannel::Compton;
    }
    if (target < rates.compton_per_m + rates.photoelectric_per_m) {
        return RreaPhotonChannel::Photoelectric;
    }
    if (target < rates.compton_per_m + rates.photoelectric_per_m
            + rates.pair_nuclear_per_m) {
        return RreaPhotonChannel::PairNuclear;
    }
    return RreaPhotonChannel::PairTriplet;
}

RreaComptonFinalState RreaInteractionTables::SampleComptonKleinNishinaFinalState(
    amrex::Real primary_energy_eV,
    amrex::Real draw_mu,
    amrex::Real draw_accept) const
{
    RequireSchema6SamplerEnergy(
        "SampleComptonKleinNishinaFinalState",
        "photon",
        m_photon_certified_range,
        primary_energy_eV);
    if (primary_energy_eV <= amrex::Real(0.0)) {
        amrex::Abort("Compton sampler requires positive photon energy");
    }
    // khan_klein_nishina_rejection_2026_07:
    // Exact free-electron Klein-Nishina final state via Khan's rejection method
    // (the algorithm used by G4KleinNishinaCompton).  This replaces the old
    // fixed 128-point uniform-mu trapezoid + bisection inverse-CDF, which
    // under-resolved the forward peak (width ~1/alpha) above ~30 MeV and cost
    // ~6000 pdf evaluations per event.  Khan is O(1) per event and resolves the
    // forward peak exactly at all energies.
    //
    // The runtime hands this sampler two coupled uniforms (channels
    // ComptonRecoil=53, ComptonScatter=54).  Khan's accept/reject loop needs
    // more: round 0 consumes the two pre-drawn uniforms directly (so single-round
    // events keep today's RNG provenance) and the accept draw plus every later
    // round pull from a shared deterministic stream seeded from them (RNG
    // policy) -- the call-site RNG-stream layout is preserved exactly.
    draw_mu = std::max(amrex::Real(0.0), std::min(amrex::Real(1.0), draw_mu));
    draw_accept = std::max(amrex::Real(0.0), std::min(amrex::Real(1.0), draw_accept));
    RreaUniformStream stream(static_cast<double>(draw_mu), static_cast<double>(draw_accept));

    amrex::Real const alpha = primary_energy_eV / kElectronRestEnergyEv;  // E0 / mc^2
    amrex::Real const eps0 = amrex::Real(1.0) / (amrex::Real(1.0) + amrex::Real(2.0) * alpha);
    amrex::Real const eps0sq = eps0 * eps0;
    amrex::Real const a1 = -std::log(eps0);                       // ln(1 + 2 alpha)
    amrex::Real const a2 = amrex::Real(0.5) * (amrex::Real(1.0) - eps0sq);
    amrex::Real epsilon = eps0;   // scattered / incident photon energy ratio
    amrex::Real onecost = amrex::Real(0.0);
    int constexpr max_iter = 128;
    for (int iter = 0; iter < max_iter; ++iter) {
        amrex::Real const u1 = (iter == 0) ? draw_mu : static_cast<amrex::Real>(stream.Next());
        amrex::Real const u2 = (iter == 0) ? draw_accept : static_cast<amrex::Real>(stream.Next());
        amrex::Real epsilonsq;
        if (a1 > (a1 + a2) * u1) {
            epsilon = std::exp(-a1 * u2);          // 1/eps sampled ~ 1/eps  (eps in [eps0,1])
            epsilonsq = epsilon * epsilon;
        } else {
            epsilonsq = eps0sq + (amrex::Real(1.0) - eps0sq) * u2;  // eps sampled ~ eps
            epsilon = std::sqrt(epsilonsq);
        }
        onecost = (amrex::Real(1.0) - epsilon) / (epsilon * alpha);  // 1 - cos(theta)
        amrex::Real const sint2 = onecost * (amrex::Real(2.0) - onecost);
        amrex::Real const greject =
            amrex::Real(1.0) - epsilon * sint2 / (amrex::Real(1.0) + epsilonsq);
        if (greject >= static_cast<amrex::Real>(stream.Next())) {
            break;
        }
    }
    amrex::Real mu = amrex::Real(1.0) - onecost;
    mu = std::max(amrex::Real(-1.0), std::min(amrex::Real(1.0), mu));
    amrex::Real const scattered = epsilon * primary_energy_eV;
    RreaComptonFinalState state;
    state.scattered_photon_energy_eV = std::max(amrex::Real(0.0), scattered);
    state.recoil_electron_energy_eV = std::max(amrex::Real(0.0), primary_energy_eV - state.scattered_photon_energy_eV);
    state.cos_theta = mu;
    return state;
}

RreaPhotoelectricFinalState RreaInteractionTables::SamplePhotoelectricFinalState(
    amrex::Real photon_energy_eV,
    amrex::Real cdf_u) const
{
    RequireSchema6SamplerEnergy(
        "SamplePhotoelectricFinalState",
        "photon",
        m_photon_certified_range,
        photon_energy_eV);
    if (photon_energy_eV <= amrex::Real(0.0)) {
        amrex::Abort("Photoelectric sampler requires positive photon energy");
    }
    if (m_photoelectric_subshell_cdf.empty()) {
        amrex::Abort("Schema-6 photoelectric subshell CDF table is not loaded");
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
        [](RreaPhotoelectricSubshellCdfGroup const& group, amrex::Real energy) {
            return group.primary_energy_eV < energy;
        });
    RreaPhotoelectricSubshellCdfGroup const* group = nullptr;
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
        [](RreaPhotoelectricSubshellCdfRow const& row, amrex::Real u) {
            return row.cdf_u < u;
        });
    RreaPhotoelectricSubshellCdfRow const& row =
        row_it == group->rows.end() ? group->rows.back() : *row_it;
    if (row.binding_energy_eV > photon_energy_eV) {
        amrex::Abort("Photoelectric shell binding energy exceeds photon energy");
    }
    RreaPhotoelectricFinalState state;
    state.binding_energy_eV = row.binding_energy_eV;
    state.relaxation_energy_eV = row.relaxation_energy_eV;
    state.photoelectron_energy_eV = std::max(amrex::Real(0.0), photon_energy_eV - row.binding_energy_eV);
    state.element_Z = row.element_Z;
    state.element_symbol = row.element_symbol;
    state.shell_id = row.shell_id;
    return state;
}

amrex::Real RreaInteractionTables::PhotoelectricElectronEnergy(
    amrex::Real photon_energy_eV) const
{
    return SamplePhotoelectricFinalState(photon_energy_eV, amrex::Real(0.5)).photoelectron_energy_eV;
}

amrex::Real RreaInteractionTables::SamplePhotoelectronCosTheta(
    amrex::Real photoelectron_energy_eV,
    amrex::Real draw_polar) const
{
    RequireSchema6SamplerEnergy(
        "SamplePhotoelectronCosTheta",
        "electron",
        m_electron_certified_range,
        photoelectron_energy_eV,
        /*allow_exact_zero=*/true);
    // sauter_gavrila_photoelectron_angle_2026_07:
    // Sample the polar cos(theta) of the photoelectron relative to the incident
    // photon momentum from the relativistic Sauter-Gavrila K-shell distribution
    // (the model G4LivermorePhotoElectricModel / SauterGavrila uses in option4),
    // replacing the previous isotropic cos = 2u-1:
    //   dsigma/dmu ~ (1 - mu^2) / (1 - beta mu)^4 * [1 + b (1 - beta mu)]
    // with mu = cos(theta) and b = 0.5 gamma (gamma-1)(gamma-2).  In
    // t = 1-beta*mu, the target density (apart from a positive constant) is
    //
    //   C t^-4 + (2+bC) t^-3 + (2b-1) t^-2 - b t^-1,
    //   C = beta^2-1.
    //
    // Its analytic primitive is monotone on [1-beta,1+beta], so a bracketed
    // inversion consumes exactly the one PhotoelectricAngle uniform.  This
    // removes the old bounded rejection loop, whose last rejected proposal was
    // returned after 128 attempts and severely biased MeV--GeV photoelectrons.
    long double const u = static_cast<long double>(clamp_unit(draw_polar));
    if (u <= 0.0L) {
        return amrex::Real(-1.0);
    }
    if (u >= 1.0L) {
        return amrex::Real(1.0);
    }

    long double const gamma = 1.0L
        + static_cast<long double>(photoelectron_energy_eV)
            / static_cast<long double>(kElectronRestEnergyEv);
    long double const inv_gamma_sq = 1.0L / (gamma * gamma);
    long double const beta = std::sqrt(std::max(0.0L, 1.0L - inv_gamma_sq));

    if (beta < 1.0e-4L) {
        // The exact beta->0 limit is f(mu) = 3/4 (1-mu^2), with
        // F(mu) = (2+3mu-mu^3)/4.  Invert it monotonically instead of using
        // the isotropic fallback that previously changed the limiting model.
        long double lo = -1.0L;
        long double hi = 1.0L;
        for (int iter = 0; iter < 96; ++iter) {
            long double const mid = 0.5L * (lo + hi);
            if (mid == lo || mid == hi) {
                break;
            }
            long double const cdf = (2.0L + mid * (3.0L - mid * mid)) / 4.0L;
            if (cdf < u) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        return static_cast<amrex::Real>(0.5L * (lo + hi));
    }

    long double const b = 0.5L * gamma * (gamma - 1.0L) * (gamma - 2.0L);
    long double const c = -inv_gamma_sq;
    // Compute 1-beta without subtractive cancellation; this remains accurate
    // at the certified 10 GeV endpoint even when long double aliases double.
    long double const t_lo = inv_gamma_sq / (1.0L + beta);  // mu = +1
    long double const t_hi = 1.0L + beta;                   // mu = -1
    auto const primitive = [c, b](long double t) {
        return -c / (3.0L * t * t * t)
            - (2.0L + b * c) / (2.0L * t * t)
            - (2.0L * b - 1.0L) / t
            - b * std::log(t);
    };

    long double const f_lo = primitive(t_lo);
    long double const f_hi = primitive(t_hi);
    long double const total = f_hi - f_lo;
    if (!(total > 0.0L) || !std::isfinite(total)) {
        amrex::Abort(
            "Sauter-Gavrila photoelectron inverse CDF has a non-positive/non-finite normalization");
    }
    long double const target = (1.0L - u) * f_hi + u * f_lo;
    long double lo = t_lo;
    long double hi = t_hi;
    for (int iter = 0; iter < 128; ++iter) {
        long double const mid = 0.5L * (lo + hi);
        if (mid == lo || mid == hi) {
            break;
        }
        if (primitive(mid) < target) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    long double const t = 0.5L * (lo + hi);
    long double const mu = std::max(-1.0L, std::min(1.0L, (1.0L - t) / beta));
    return static_cast<amrex::Real>(mu);
}

RreaPairFinalState RreaInteractionTables::SamplePairFinalState(
    amrex::Real photon_energy_eV,
    RreaPhotonChannel channel,
    amrex::Real draw_invariant,
    amrex::Real draw_pair_polar,
    amrex::Real draw_pair_azimuth,
    amrex::Real draw_lepton_polar,
    amrex::Real draw_lepton_azimuth) const
{
    RequireSchema6SamplerEnergy(
        "SamplePairFinalState", "photon", m_photon_certified_range, photon_energy_eV);
    RreaPairFinalState state;
    state.channel = channel;

    bool const triplet = channel == RreaPhotonChannel::PairTriplet;
    bool const nuclear = channel == RreaPhotonChannel::PairNuclear;
    if (!triplet && !nuclear) {
        amrex::Abort("SamplePairFinalState called for a non-pair photon channel");
    }

    if (!RreaPairChannelHasPhaseSpace(photon_energy_eV, channel)) {
        return state;
    }

    if (m_pair_empirical_blocks.empty()) {
        amrex::Abort("schema-6 correlated pair final-state samples are not loaded");
    }
    // Blocks are stored under the split PairNuclear/PairTriplet channels.
    RreaPhotonChannel const block_channel = triplet
        ? RreaPhotonChannel::PairTriplet
        : RreaPhotonChannel::PairNuclear;
    amrex::Vector<RreaPairEmpiricalBlock const*> channel_blocks;
    for (auto const& block : m_pair_empirical_blocks) {
        if (block.channel == block_channel) {
            channel_blocks.push_back(&block);
        }
    }
    if (channel_blocks.empty()) {
        amrex::Abort("schema-6 correlated pair channel has no training blocks");
    }
    RreaPairEmpiricalBlock const* selected = channel_blocks.front();
    if (photon_energy_eV >= channel_blocks.back()->primary_energy_eV) {
        selected = channel_blocks.back();
    } else if (photon_energy_eV > channel_blocks.front()->primary_energy_eV) {
        auto const upper = std::lower_bound(
            channel_blocks.begin(), channel_blocks.end(), photon_energy_eV,
            [](RreaPairEmpiricalBlock const* block, amrex::Real energy) {
                return block->primary_energy_eV < energy;
            });
        if ((*upper)->primary_energy_eV == photon_energy_eV) {
            selected = *upper;
        } else {
            auto const lower = *(upper - 1);
            amrex::Real const t =
                (std::log(photon_energy_eV) - std::log(lower->primary_energy_eV))
                / (std::log((*upper)->primary_energy_eV)
                    - std::log(lower->primary_energy_eV));
            selected = clamp_unit(draw_pair_polar) < t ? *upper : lower;
        }
    }
    if (selected->training_records.empty()) {
        amrex::Abort("schema-6 selected pair final-state block is empty");
    }
    std::size_t const training_size =
        static_cast<std::size_t>(selected->training_records.size());
    std::size_t const record_index = std::min(
        training_size - 1U,
        static_cast<std::size_t>(
            clamp_unit(draw_invariant)
            * static_cast<amrex::Real>(training_size)));
    auto const& record = selected->training_records[record_index];
    amrex::ignore_unused(draw_lepton_polar, draw_lepton_azimuth);
    return BuildRreaPairEmpiricalFinalState(
        record, photon_energy_eV, channel, draw_pair_azimuth);
}

amrex::Real RreaInteractionTables::PositronCollisionLoss(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return Require("positron_collision_stopping_air").Interpolate(energy_eV)
        * density_ratio;
}

amrex::Real RreaInteractionTables::PositronEffectiveDrag(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return Require("positron_collision_stopping_air").Interpolate(energy_eV)
        * density_ratio;
}

amrex::Real RreaInteractionTables::PositronSoftRadiativeDrag(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return Require("positron_soft_radiative_stopping_air").Interpolate(energy_eV)
        * density_ratio
        * DebugSensitivityScale(
            DebugTransportSensitivityOptions().soft_radiative_drag);
}

amrex::Real RreaInteractionTables::PositronBremsstrahlungMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return mean_free_path_from_inverse_length(
        Require("positron_tracked_brems_inverse_length_air").Interpolate(energy_eV)
            * density_ratio);
}

amrex::Real RreaInteractionTables::PositronHardBhabhaMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    amrex::Real const inverse_m_stp =
        Require("positron_hard_bhabha_inverse_length_air").Interpolate(energy_eV);
    if (m_hard_moller_secondary_threshold_eV > amrex::Real(0.0)
        && energy_eV <= m_hard_moller_secondary_threshold_eV) {
        return amrex::Real(1.0e99);
    }
    return mean_free_path_from_inverse_length(
        inverse_m_stp * density_ratio);
}

amrex::Real RreaInteractionTables::SamplePositronBhabhaSecondaryEnergy(
    amrex::Real primary_energy_eV,
    amrex::Real cdf_u) const
{
    RequireSchema6SamplerEnergy(
        "SamplePositronBhabhaSecondaryEnergy",
        "positron",
        m_positron_certified_range,
        primary_energy_eV);
    auto const it = m_conditional_cdfs.find("positron_hard_bhabha_secondary_cdf_air");
    if (it == m_conditional_cdfs.end()) {
        amrex::Abort("positron_hard_bhabha_secondary_cdf_air is not loaded");
    }
    return sample_conditional_cdf(it->second, primary_energy_eV, cdf_u, true);
}

amrex::Real RreaInteractionTables::PositronAnnihilationMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return mean_free_path_from_inverse_length(
        Require("positron_annihilation_inverse_length_air").Interpolate(energy_eV)
            * density_ratio);
}

RreaPositronAnnihilationFinalState RreaInteractionTables::SamplePositronAnnihilationFinalState(
    amrex::Real positron_kinetic_energy_eV,
    amrex::Real draw_energy,
    amrex::Real draw_accept,
    amrex::Real draw_azimuth) const
{
    RequireSchema6SamplerEnergy(
        "SamplePositronAnnihilationFinalState",
        "positron",
        m_positron_certified_range,
        positron_kinetic_energy_eV,
        /*allow_exact_zero=*/true);
    RreaPositronAnnihilationFinalState state;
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

amrex::Real RreaInteractionTables::PositronTransportMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return mean_free_path_from_inverse_length(
        PositronTransportCoefficients(energy_eV, density_ratio)
            .elastic_transport_inverse_m);
}

amrex::Real RreaInteractionTables::PositronElasticTransportMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return PositronTransportMeanFreePath(energy_eV, density_ratio);
}

}  // namespace rrea
