#include "rrea/RreaInteractionTables.H"
#include "rrea/RreaUniformStream.H"
#include "rrea/RreaDebugOptions.H"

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
#include <map>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>
#include <filesystem>

namespace rrea {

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

amrex::Real interpolate_clamped_energy(
    RreaInteractionTable const& table,
    amrex::Real energy_eV)
{
    if (table.energy_eV.empty()) {
        amrex::Abort("cannot interpolate empty RREA interaction table");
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

// Schema 5 (Goudsmit-Saunderson elastic) additionally retires the
// loaded-not-applied Wentzel large-angle tail tables.
std::array<char const*, 2> const kSchema5ForbiddenProxyFiles = {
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
    bool const allow_duplicate_energy =
        table.name == "photon_interaction_mfp_air"
        || json_bool_or_default(object, "allow_duplicate_x", false);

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

amrex::Vector<RreaMollerCdfGroup> load_moller_cdf(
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

    amrex::Vector<RreaMollerCdfGroup> groups;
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
            groups.push_back(RreaMollerCdfGroup{});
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

// --- Schema-5 Goudsmit-Saunderson elastic table loaders/samplers ------------

// Clamped log-log interpolation (endpoints held) for the elastic MFP tables.
// Interpolate y LINEARLY against log(x) (semi-log-x), clamped to the endpoints.
// (The former name "loglog" was a misnomer -- y is linear, only x is logarithmic;
// numerics unchanged.)
amrex::Real interp_semilogx_clamped(
    amrex::Vector<amrex::Real> const& x,
    amrex::Vector<amrex::Real> const& y,
    amrex::Real q)
{
    if (x.size() < 2) {
        return y.empty() ? amrex::Real(0.0) : y.front();
    }
    if (q <= x.front()) return y.front();
    if (q >= x.back()) return y.back();
    auto const upper = std::lower_bound(x.begin(), x.end(), q);
    std::size_t const hi = static_cast<std::size_t>(std::distance(x.begin(), upper));
    std::size_t const lo = hi - 1U;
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
    if (!input) throw std::runtime_error("Could not open GS angle CDF table: " + path.string());
    std::string header_line;
    if (!std::getline(input, header_line)) {
        throw std::runtime_error("Empty GS angle CDF table: " + path.string());
    }
    auto const headers = split_csv_line(header_line);
    auto col = [&](char const* name) {
        auto it = std::find(headers.begin(), headers.end(), name);
        if (it == headers.end()) {
            throw std::runtime_error(std::string("GS angle CDF table missing column ") + name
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
        throw std::runtime_error("GS angle CDF needs >= 2 energy groups: " + path.string());
    }
    RreaGsAngleTable tab;
    for (auto const& ep : by_ep) tab.energy_eV.push_back(ep.first);
    for (auto const& pp : by_ep.begin()->second) tab.path_n.push_back(pp.first);
    for (auto const& up : by_ep.begin()->second.begin()->second) tab.cdf_u.push_back(up.first);
    int const ne = static_cast<int>(tab.energy_eV.size());
    int const np = static_cast<int>(tab.path_n.size());
    int const nu = static_cast<int>(tab.cdf_u.size());
    if (np < 2 || nu < 2) {
        throw std::runtime_error("GS angle CDF needs >= 2 path and u nodes: " + path.string());
    }
    // The sampler indexes one_minus_cos positionally across u-nodes, so every
    // (E,n) group MUST share the same, strictly-increasing u grid (F8); a group
    // with the right COUNT but different u-values would silently mis-map.
    for (int iu = 1; iu < nu; ++iu) {
        if (!(tab.cdf_u[iu] > tab.cdf_u[iu - 1])) {
            throw std::runtime_error("GS angle CDF u-nodes not strictly increasing: " + path.string());
        }
    }
    tab.one_minus_cos.resize(static_cast<std::size_t>(ne) * np * nu, amrex::Real(1.0));
    for (int ie = 0; ie < ne; ++ie) {
        auto const& pm = by_ep.at(tab.energy_eV[ie]);
        if (static_cast<int>(pm.size()) != np) {
            throw std::runtime_error("GS angle CDF path count varies across energy: " + path.string());
        }
        for (int ip = 0; ip < np; ++ip) {
            auto const& v = pm.at(tab.path_n[ip]);
            if (static_cast<int>(v.size()) != nu) {
                throw std::runtime_error("GS angle CDF node count varies across group: " + path.string());
            }
            std::size_t const base = (static_cast<std::size_t>(ie) * np + ip) * nu;
            for (int iu = 0; iu < nu; ++iu) {
                if (v[iu].first != tab.cdf_u[iu]) {
                    throw std::runtime_error("GS angle CDF u-nodes differ across (E,n) groups: "
                        + path.string());
                }
                tab.one_minus_cos[base + iu] = v[iu].second;
            }
        }
    }
    return tab;
}

// Bracket q in a sorted grid; returns lower index and log-fraction to next node.
void log_bracket(amrex::Vector<amrex::Real> const& g, amrex::Real q, int& i, amrex::Real& frac)
{
    int const last = static_cast<int>(g.size()) - 1;
    if (q <= g[0]) { i = 0; frac = amrex::Real(0.0); return; }
    if (q >= g[last]) { i = last - 1; frac = amrex::Real(1.0); return; }
    int lo = 0, hi = last;
    while (hi - lo > 1) { int const m = (lo + hi) / 2; if (g[m] <= q) lo = m; else hi = m; }
    i = lo;
    frac = (std::log(q) - std::log(g[lo])) / (std::log(g[hi]) - std::log(g[lo]));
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
    amrex::Real cos_val;
    if (u <= t.cdf_u[0]) {
        cos_val = cos_at_node(0);
    } else if (u >= t.cdf_u[nu - 1]) {
        cos_val = cos_at_node(nu - 1);
    } else {
        int lo = 0, hi = nu - 1;
        while (hi - lo > 1) { int const m = (lo + hi) / 2; if (t.cdf_u[m] <= u) lo = m; else hi = m; }
        amrex::Real const c0 = cos_at_node(lo);
        amrex::Real const c1 = cos_at_node(hi);
        amrex::Real const fu = (u - t.cdf_u[lo]) / (t.cdf_u[hi] - t.cdf_u[lo]);
        cos_val = c0 + fu * (c1 - c0);
    }
    return std::min(amrex::Real(1.0), std::max(amrex::Real(-1.0), cos_val));
}

RreaPhotonChannelProbabilities load_photon_channel_probabilities(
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

    RreaPhotonChannelProbabilities channels;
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

amrex::Real interpolate_positive_table(
    amrex::Vector<amrex::Real> const& x,
    amrex::Vector<amrex::Real> const& y,
    amrex::Real query)
{
    if (x.empty() || y.empty() || x.size() != y.size()) {
        amrex::Abort("Malformed RREA interpolation vectors");
    }
    if (query < x.front() || query > x.back()) {
        amrex::Abort("RREA interpolation query out of range");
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

}  // namespace

std::string RreaSha256File(std::string const& path)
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

amrex::Real RreaInteractionTable::Interpolate(amrex::Real energy_eV_query) const
{
    if (energy_eV.empty() || values.empty() || energy_eV.size() != values.size()) {
        amrex::Abort("RREA interaction table is empty or malformed: " + name);
    }
    if (energy_eV_query < energy_eV.front() || energy_eV_query > energy_eV.back()) {
        amrex::Abort("RREA interaction table energy out of range for " + name);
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
        amrex::Abort("Unsupported RREA interaction interpolation: " + interpolation);
    }
    amrex::Real const x0 = std::log(energy_eV[lo]);
    amrex::Real const x1 = std::log(energy_eV[hi]);
    amrex::Real const y0 = std::log(values[lo]);
    amrex::Real const y1 = std::log(values[hi]);
    amrex::Real const t = (std::log(energy_eV_query) - x0) / (x1 - x0);
    return std::exp(y0 + t * (y1 - y0));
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
    if (schema != "5") {
        throw std::runtime_error(
            "Unsupported interaction manifest schema_version: " + schema
            + " (only schema-5 RREA MC/PIC full-transport tables are supported)");
    }
    for (char const* forbidden : kSchema4ForbiddenProxyFiles) {
        if (file_exists(manifest_dir / "mc_tables" / forbidden)) {
            throw std::runtime_error(
                std::string("Schema-4/5 manifest refuses old proxy table: ") + forbidden);
        }
    }
    for (char const* forbidden : kSchema5ForbiddenProxyFiles) {
        if (file_exists(manifest_dir / "mc_tables" / forbidden)) {
            throw std::runtime_error(
                std::string("Schema-5 manifest refuses retired Wentzel table: ") + forbidden);
        }
    }

    std::map<std::string, RreaInteractionTable> tables;
    std::map<std::string, std::string> table_sha256s;
    amrex::Vector<RreaMollerCdfGroup> moller_cdf;
    std::map<std::string, amrex::Vector<RreaConditionalCdfGroup>> conditional_cdfs;
    RreaPhotonChannelProbabilities photon_channels;
    amrex::Vector<RreaPhotoelectricSubshellCdfGroup> photoelectric_subshell_cdf;
    RreaElasticMfpTable electron_elastic_mfp;
    RreaElasticMfpTable positron_elastic_mfp;
    RreaGsAngleTable electron_gs_angle;
    RreaGsAngleTable positron_gs_angle;
    for (auto const& object : table_objects(text)) {
        std::string const table_name = json_string(object, "name");
        std::string const table_kind = json_string_or_empty(object, "table_kind");
        if (table_kind == "gs_angle_cdf_2d") {
            auto gs = load_gs_angle_table(manifest_dir, object);
            if (table_name == "electron_gs_angle_cdf_air") {
                electron_gs_angle = std::move(gs);
            } else if (table_name == "positron_gs_angle_cdf_air") {
                positron_gs_angle = std::move(gs);
            } else {
                throw std::runtime_error("Unexpected gs_angle_cdf_2d table: " + table_name);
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
        std::string x_column = "energy_eV";
        auto table = load_table(manifest_dir, object, x_column);
        auto const [_, inserted] = tables.emplace(table.name, table);
        if (!inserted) {
            throw std::runtime_error("Duplicate interaction table name: " + table.name);
        }
        table_sha256s.emplace(table.name, table.sha256);
    }

    for (auto const& required : {
             "electron_collision_loss_air",
             "electron_radiative_loss_air",
             "electron_effective_drag_air",
             "electron_ion_pair_mfp_air",
             "electron_hard_moller_mfp_air",
             "electron_hard_moller_energy_loss_air",
             "electron_multiple_scattering_air",
             "electron_transport_mfp_air",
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
             "positron_total_effective_drag_air",
             // soft_radiative_drag_fix (2026-07 scattering review)
             "electron_soft_radiative_drag_air",
             "positron_soft_radiative_drag_air",
         }) {
        if (tables.find(required) == tables.end()) {
            throw std::runtime_error(std::string("Missing required RREA MC/PIC v4/v5 table: ") + required);
        }
    }
    // gs_elastic_upgrade_fix: Goudsmit-Saunderson elastic tables replace
    // the Highland Gaussian + Wentzel tail as the primary elastic model.
    if (electron_elastic_mfp.energy_eV.empty() || positron_elastic_mfp.energy_eV.empty()) {
        throw std::runtime_error("Missing required RREA MC/PIC v5 table: {electron,positron}_elastic_mfp_air");
    }
    if (electron_gs_angle.energy_eV.empty() || positron_gs_angle.energy_eV.empty()) {
        throw std::runtime_error("Missing required RREA MC/PIC v5 table: {electron,positron}_gs_angle_cdf_air");
    }
    for (auto const& required : {
             "electron_moller_secondary_cdf_air",
             "brems_photon_energy_cdf_air",
             "positron_hard_bhabha_secondary_cdf_air",
             // geant4_pair_energy_share_2026_07: Geant4 BetheHeitler5D pair
             // electron-energy-fraction CDF, sampled by SamplePairFinalState.
             "pair_energy_share_cdf_geant4_air",
         }) {
        if (conditional_cdfs.find(required) == conditional_cdfs.end()) {
            throw std::runtime_error(std::string("Missing required RREA MC/PIC v4/v5 CDF table: ") + required);
        }
    }
    // positron_brems_spectrum_fix: Geant4-measured positron photon-energy CDF.
    if (conditional_cdfs.find("positron_brems_photon_energy_cdf_air") == conditional_cdfs.end()) {
        throw std::runtime_error("Missing required RREA MC/PIC v5 CDF table: positron_brems_photon_energy_cdf_air");
    }
    if (photon_channels.energy_eV.empty()) {
        throw std::runtime_error("Missing required RREA MC/PIC v4/v5 table: photon_channel_probabilities_air");
    }
    if (photoelectric_subshell_cdf.empty()) {
        throw std::runtime_error("Missing required RREA MC/PIC v4/v5 table: photoelectric_subshell_cdf_air");
    }
    if (json_string_or_empty(text, "photon_feedback") != "enabled") {
        throw std::runtime_error("RREA MC/PIC v4/v5 manifest must enable photon_feedback");
    }
    if (json_string_or_empty(text, "positron_transport") != "enabled") {
        throw std::runtime_error("RREA MC/PIC v4/v5 manifest must enable positron_transport");
    }
    if (!json_bool_or_default(text, "hard_moller_loss_supplied", false)) {
        throw std::runtime_error("RREA MC/PIC v4/v5 manifest requires hard_moller_loss_supplied=true");
    }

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
    m_electron_scattering_theta_scale =
        json_number_or_default(text, "electron_scattering_theta_scale", amrex::Real(1.0));
    if (!std::isfinite(static_cast<double>(m_electron_scattering_theta_scale))
        || m_electron_scattering_theta_scale <= amrex::Real(0.0)) {
        throw std::runtime_error("manifest electron_scattering_theta_scale must be finite and positive");
    }
    // drag_scale_consistency_guard: the schema-4 restricted drag subtracts the
    // UNSCALED expected hard-Moller transfer while discrete events fire at the
    // scaled rate, so any non-unity hard_moller_mfp_scale silently deletes
    // stopping power from the ledger (the pre-2026-07 x80 calibration lost
    // ~99% of the hard-collision loss this way).  Non-unity scales are
    // sensitivity experiments and must be requested explicitly through the
    // rrea.debug_transport_sensitivity_enable path, not a manifest default.
    if (m_hard_moller_mfp_scale != amrex::Real(1.0)
        || m_electron_collision_loss_scale != amrex::Real(1.0)
        || m_electron_scattering_theta_scale != amrex::Real(1.0)) {
        throw std::runtime_error(
            "manifest transport scales must be 1.0 (physical defaults); use the "
            "rrea.debug_transport_sensitivity_* inputs for sensitivity studies");
    }
    m_manifest_path = manifest_path;
    m_manifest_sha256 = RreaSha256File(manifest_path);
    m_tables = std::move(tables);
    m_table_sha256s = std::move(table_sha256s);
    m_moller_cdf = std::move(moller_cdf);
    m_conditional_cdfs = std::move(conditional_cdfs);
    m_photon_channels = std::move(photon_channels);
    m_photoelectric_subshell_cdf = std::move(photoelectric_subshell_cdf);
    m_electron_elastic_mfp = std::move(electron_elastic_mfp);
    m_positron_elastic_mfp = std::move(positron_elastic_mfp);
    m_electron_gs_angle = std::move(electron_gs_angle);
    m_positron_gs_angle = std::move(positron_gs_angle);
    m_gs_few_collision_threshold =
        json_number_or_default(text, "gs_few_collision_threshold_n", amrex::Real(10.0));
    m_gs_isotropic_above_n =
        json_number_or_default(text, "gs_isotropic_above_n", amrex::Real(1.0e5));
    m_loaded = true;
}

RreaInteractionTable const& RreaInteractionTables::Require(std::string const& name) const
{
    auto const it = m_tables.find(name);
    if (it == m_tables.end()) {
        amrex::Abort("RREA interaction table not loaded: " + name);
    }
    return it->second;
}

bool RreaInteractionTables::HasTable(std::string const& name) const noexcept
{
    return m_tables.find(name) != m_tables.end();
}

// photon_transport_fix_2026_07/table_range_startup_guard: expose loaded-table
// energy ranges so the coupling can (a) fail early when a configured cutoff sits
// below a required table's minimum and (b) derive the transport guard ceilings
// from the actual loaded spans instead of hard-coded constants.
bool RreaInteractionTables::TableEnergyRangeEv(
    std::string const& name, amrex::Real& min_eV, amrex::Real& max_eV) const noexcept
{
    auto const it = m_tables.find(name);
    if (it == m_tables.end() || it->second.energy_eV.empty()) {
        return false;
    }
    // Named-table grids are sorted ascending (Interpolate uses front()/back()).
    min_eV = it->second.energy_eV.front();
    max_eV = it->second.energy_eV.back();
    return true;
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
    // Clamp the window to the grid so the edge interpolations cannot abort.
    amrex::Real const lo = std::max(lo_eV, table.energy_eV.front());
    amrex::Real const hi = std::min(hi_eV, table.energy_eV.back());
    if (!(lo <= hi)) {
        return false;
    }
    amrex::Real best = std::min(table.Interpolate(lo), table.Interpolate(hi));
    for (std::size_t i = 0; i < table.energy_eV.size(); ++i) {
        if (table.energy_eV[i] >= lo && table.energy_eV[i] <= hi) {
            best = std::min(best, table.values[i]);
        }
    }
    min_value = best;
    return true;
}

bool RreaInteractionTables::ConditionalCdfEnergyRangeEv(
    std::string const& name, amrex::Real& min_eV, amrex::Real& max_eV) const noexcept
{
    auto const it = m_conditional_cdfs.find(name);
    if (it == m_conditional_cdfs.end() || it->second.empty()) {
        return false;
    }
    amrex::Real lo = it->second.front().primary_energy_eV;
    amrex::Real hi = lo;
    for (auto const& group : it->second) {
        lo = std::min(lo, group.primary_energy_eV);
        hi = std::max(hi, group.primary_energy_eV);
    }
    min_eV = lo;
    max_eV = hi;
    return true;
}

bool RreaInteractionTables::PhotonChannelEnergyRangeEv(
    amrex::Real& min_eV, amrex::Real& max_eV) const noexcept
{
    if (m_photon_channels.energy_eV.empty()) {
        return false;
    }
    auto const mm = std::minmax_element(
        m_photon_channels.energy_eV.begin(), m_photon_channels.energy_eV.end());
    min_eV = *mm.first;
    max_eV = *mm.second;
    return true;
}

bool RreaInteractionTables::PhotoelectricSubshellEnergyRangeEv(
    amrex::Real& min_eV, amrex::Real& max_eV) const noexcept
{
    if (m_photoelectric_subshell_cdf.empty()) {
        return false;
    }
    amrex::Real lo = m_photoelectric_subshell_cdf.front().primary_energy_eV;
    amrex::Real hi = lo;
    for (auto const& group : m_photoelectric_subshell_cdf) {
        lo = std::min(lo, group.primary_energy_eV);
        hi = std::max(hi, group.primary_energy_eV);
    }
    min_eV = lo;
    max_eV = hi;
    return true;
}

amrex::Real RreaInteractionTables::ElectronStoppingPower(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return ElectronCollisionLoss(energy_eV, density_ratio);
}

amrex::Real RreaInteractionTables::PositronStoppingPower(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return PositronCollisionLoss(energy_eV, density_ratio);
}

amrex::Real RreaInteractionTables::ElectronIonizationMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return ElectronHardMollerMeanFreePath(energy_eV, density_ratio);
}

amrex::Real RreaInteractionTables::BremsstrahlungMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return ElectronBremsstrahlungMeanFreePath(energy_eV, density_ratio);
}

amrex::Real RreaInteractionTables::PhotonInteractionMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return PhotonFeedbackMeanFreePath(energy_eV, density_ratio);
}

amrex::Real RreaInteractionTables::ElectronCollisionLoss(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    amrex::Real const loss_stp_eV_per_m =
        interpolate_clamped_energy(Require("electron_collision_loss_air"), energy_eV);
    return loss_stp_eV_per_m
        * density_ratio
        * m_electron_collision_loss_scale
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
        interpolate_clamped_energy(Require("electron_effective_drag_air"), energy_eV);
    return drag_stp_eV_per_m * density_ratio;
}

amrex::Real RreaInteractionTables::ElectronIonPairMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    amrex::Real const mfp_stp_m =
        interpolate_clamped_energy(Require("electron_ion_pair_mfp_air"), energy_eV);
    return mfp_stp_m / density_ratio;
}

amrex::Real RreaInteractionTables::ElectronHardMollerMeanFreePath(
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
    amrex::Real const mfp_stp_m =
        interpolate_clamped_energy(Require("electron_hard_moller_mfp_air"), energy_eV);
    return mfp_stp_m
        * m_hard_moller_mfp_scale
        / density_ratio
        * DebugSensitivityScale(DebugTransportSensitivityOptions().hard_moller_mfp);
}

amrex::Real RreaInteractionTables::ElectronHardMollerEnergyLoss(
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
    amrex::Real const loss_stp_eV_per_m =
        interpolate_clamped_energy(Require("electron_hard_moller_energy_loss_air"), energy_eV);
    return loss_stp_eV_per_m
        * density_ratio
        * DebugSensitivityScale(
            DebugTransportSensitivityOptions().hard_moller_energy_loss);
}

amrex::Real RreaInteractionTables::ElectronElasticTransportMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return interpolate_clamped_energy(Require("electron_transport_mfp_air"), energy_eV) / density_ratio;
}

amrex::Real RreaInteractionTables::ElectronMultipleScatteringThetaRms(
    amrex::Real energy_eV,
    amrex::Real ds_m,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0) || ds_m < amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive and ds_m nonnegative");
    }
    amrex::Real const lambda1_m_stp = interpolate_clamped_energy(Require("electron_transport_mfp_air"), energy_eV);
    return moliere_core_theta_rms_from_transport_mfp(
        energy_eV, ds_m, density_ratio, lambda1_m_stp)
        * m_electron_scattering_theta_scale
        * DebugSensitivityScale(
            DebugTransportSensitivityOptions().electron_scattering_theta);
}

// --- Schema-5 Goudsmit-Saunderson elastic runtime accessors -----------------

namespace {

// gs_debug_scale_wiring_fix (EM/fluid review 2026-07): the schema-5 GS
// samplers must honor rrea.debug_scale_electron_scattering_theta like the
// legacy Moliere path did, or validation decks can no longer suppress elastic
// deflection (the single-count field-work validator measured a ~10 percent
// <cos theta> energy-gain deficit that its isolation overrides were supposed
// to remove).  Production scale is exactly 1.0 and returns the raw sample ->
// bit-identical.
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
        amrex::Abort("ElasticMeanFreePath: schema-5 elastic MFP table not loaded");
    }
    // gs_debug_scale_wiring_fix (EM/fluid review 2026-07): the legacy Wentzel
    // path honored rrea.debug_scale_electron_wentzel_mfp; the schema-5 GS
    // replacement must keep that isolation knob alive (the single-count
    // field-work validator relies on it to suppress elastic deflection).
    // Production scale is exactly 1.0 -> bit-identical.
    amrex::Real const mfp_scale = is_positron
        ? amrex::Real(1.0)
        : DebugSensitivityScale(
              DebugTransportSensitivityOptions().electron_wentzel_mfp);
    // STP elastic MFP shortens with density (lambda = lambda_stp / density_ratio).
    return interp_semilogx_clamped(tab.energy_eV, tab.elastic_mfp_m_stp, energy_eV)
        * mfp_scale / density_ratio;
}

amrex::Real RreaInteractionTables::ScreeningEta(bool is_positron, amrex::Real energy_eV) const
{
    auto const& tab = is_positron ? m_positron_elastic_mfp : m_electron_elastic_mfp;
    if (tab.energy_eV.empty()) {
        amrex::Abort("ScreeningEta: schema-5 elastic MFP table not loaded");
    }
    return interp_semilogx_clamped(tab.energy_eV, tab.screening_eta, energy_eV);
}

amrex::Real RreaInteractionTables::SampleGsCosTheta(
    bool is_positron, amrex::Real energy_eV, amrex::Real path_n, amrex::Real cdf_u) const
{
    amrex::Real u = std::min(std::max(cdf_u, amrex::Real(0.0)), amrex::Real(1.0));
    if (path_n >= m_gs_isotropic_above_n) {
        return amrex::Real(2.0) * u - amrex::Real(1.0);  // isotropic
    }
    auto const& tab = is_positron ? m_positron_gs_angle : m_electron_gs_angle;
    if (tab.energy_eV.empty()) {
        amrex::Abort("SampleGsCosTheta: schema-5 GS angle table not loaded");
    }
    amrex::Real const cos_theta = sample_gs_angle_cos(tab, energy_eV, path_n, u);
    return apply_electron_theta_debug_scale(is_positron, cos_theta);
}

amrex::Real RreaInteractionTables::SampleSingleElasticCosTheta(
    bool is_positron, amrex::Real energy_eV, amrex::Real cdf_u) const
{
    // Analytic screened-Rutherford draw; matches gs_elastic_model.single_scatter_inverse_cdf.
    amrex::Real const eta = ScreeningEta(is_positron, energy_eV);
    amrex::Real const u = std::min(std::max(cdf_u, amrex::Real(0.0)), amrex::Real(1.0) - amrex::Real(1.0e-15));
    amrex::Real const cos_theta =
        amrex::Real(1.0) - amrex::Real(2.0) * eta * u / (amrex::Real(1.0) + eta - u);
    return apply_electron_theta_debug_scale(is_positron, cos_theta);
}

amrex::Real RreaInteractionTables::SamplePositronBremsstrahlungPhotonEnergy(
    amrex::Real primary_energy_eV, amrex::Real cdf_u) const
{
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
    if (m_moller_cdf.empty()) {
        amrex::Abort("Moller CDF table is not loaded");
    }
    // Clamp instead of aborting (moller_cdf_clamp_fix, audit F3): the event
    // guard admits primaries in a ~0.1 eV window below the first CDF group
    // (2.000001 Wth vs the table front at 2.000002 Wth), and clamping matches
    // sample_conditional_cdf's handling everywhere else.
    primary_energy_eV = std::max(
        m_moller_cdf.front().primary_energy_eV,
        std::min(m_moller_cdf.back().primary_energy_eV, primary_energy_eV));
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

amrex::Real RreaInteractionTables::ElectronRadiativeLoss(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return Require("electron_radiative_loss_air").Interpolate(energy_eV) * density_ratio;
}

amrex::Real RreaInteractionTables::ElectronSoftRadiativeDrag(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    // soft_radiative_drag_fix: sub-cutoff continuous radiative drag (2026-07
    // scattering review).  Absent from legacy manifests -> no soft drag.
    auto const it = m_tables.find("electron_soft_radiative_drag_air");
    if (it == m_tables.end()) {
        return amrex::Real(0.0);
    }
    return interpolate_clamped_energy(it->second, energy_eV)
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
    return Require("bremsstrahlung_mfp_air").Interpolate(energy_eV) / density_ratio;
}

amrex::Real RreaInteractionTables::SampleBremsstrahlungPhotonEnergy(
    amrex::Real primary_energy_eV,
    amrex::Real cdf_u) const
{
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
    return std::cos(std::min(theta, amrex::Real(3.141592653589793238462643383279502884)));
}

amrex::Real RreaInteractionTables::PhotonFeedbackMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return Require("photon_interaction_mfp_air").Interpolate(energy_eV) / density_ratio;
}

RreaPhotonChannel RreaInteractionTables::SamplePhotonChannel(
    amrex::Real energy_eV,
    amrex::Real cdf_u) const
{
    if (m_photon_channels.energy_eV.empty()) {
        amrex::Abort("photon_channel_probabilities_air is not loaded");
    }
    cdf_u = std::max(amrex::Real(0.0), std::min(amrex::Real(1.0), cdf_u));
    amrex::Real p_compton = interpolate_positive_table(
        m_photon_channels.energy_eV,
        m_photon_channels.p_compton,
        energy_eV);
    amrex::Real p_photo = interpolate_positive_table(
        m_photon_channels.energy_eV,
        m_photon_channels.p_photoelectric,
        energy_eV);
    amrex::Real p_pair_nuclear = m_photon_channels.p_pair_nuclear.empty()
        ? interpolate_positive_table(m_photon_channels.energy_eV, m_photon_channels.p_pair, energy_eV)
        : interpolate_positive_table(m_photon_channels.energy_eV, m_photon_channels.p_pair_nuclear, energy_eV);
    amrex::Real p_pair_triplet = m_photon_channels.p_pair_triplet.empty()
        ? amrex::Real(0.0)
        : interpolate_positive_table(m_photon_channels.energy_eV, m_photon_channels.p_pair_triplet, energy_eV);
    // photon_transport_fix_2026_07/channel_prob_renorm: the channel probabilities
    // are interpolated independently in log-energy, so interpolation error leaves
    // their sum != 1.  Left unnormalized, the residual mass falls through to the
    // PairProduction catch-all below (below 1.022 MeV the pair-threshold guards turn
    // that into a null event -> artificial MFP lengthening; above threshold it
    // inflates the nuclear-pair branch).  Renormalize to a proper categorical before
    // the cumulative comparison; the split/non-split branch logic is unchanged.
    amrex::Real const p_sum = p_compton + p_photo + p_pair_nuclear + p_pair_triplet;
    if (!(p_sum > amrex::Real(0.0)) || !std::isfinite(static_cast<double>(p_sum))) {
        amrex::Abort("photon_channel_probabilities_air: channel probability sum is "
                     "non-positive or non-finite (malformed table)");
    }
    amrex::Real const inv_sum = amrex::Real(1.0) / p_sum;
    p_compton *= inv_sum;
    p_photo *= inv_sum;
    p_pair_nuclear *= inv_sum;
    p_pair_triplet *= inv_sum;
    if (cdf_u < p_compton) {
        return RreaPhotonChannel::Compton;
    }
    if (cdf_u < p_compton + p_photo) {
        return RreaPhotonChannel::Photoelectric;
    }
    if (m_photon_channels.charged_feedback_split_pair_channels) {
        if (cdf_u < p_compton + p_photo + p_pair_nuclear) {
            return RreaPhotonChannel::PairNuclear;
        }
        if (cdf_u < p_compton + p_photo + p_pair_nuclear + p_pair_triplet) {
            return RreaPhotonChannel::PairTriplet;
        }
    }
    return RreaPhotonChannel::PairProduction;
}

RreaComptonFinalState RreaInteractionTables::SampleComptonKleinNishinaFinalState(
    amrex::Real primary_energy_eV,
    amrex::Real draw_mu,
    amrex::Real draw_accept) const
{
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
    if (photon_energy_eV <= amrex::Real(0.0)) {
        amrex::Abort("Photoelectric sampler requires positive photon energy");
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
    amrex::Real draw_polar,
    amrex::Real draw_azimuth) const
{
    // sauter_gavrila_photoelectron_angle_2026_07:
    // Sample the polar cos(theta) of the photoelectron relative to the incident
    // photon momentum from the relativistic Sauter-Gavrila K-shell distribution
    // (the model G4LivermorePhotoElectricModel / SauterGavrila uses in option4),
    // replacing the previous isotropic cos = 2u-1:
    //   dsigma/dmu ~ (1 - mu^2) / (1 - beta mu)^4 * [1 + b (1 - beta mu)]
    // with mu = cos(theta) and b = 0.5 gamma (gamma-1)(gamma-2).  The strongly
    // forward-peaked 1/(1-beta mu)^4 factor is importance-sampled EXACTLY through
    // its inverse CDF in t = 1 - beta mu (in [1-beta, 1+beta]); the smooth
    // remainder (1-mu^2)(1+b t) is accepted by rejection.  A local splitmix64
    // seeded from the single supplied uniform provides the rejection stream, so
    // the call-site RNG-stream layout (channels 60/65) is unchanged.
    if (photoelectron_energy_eV <= amrex::Real(0.0)) {
        return amrex::Real(1.0);
    }
    amrex::Real const gamma = amrex::Real(1.0) + photoelectron_energy_eV / kElectronRestEnergyEv;
    amrex::Real const beta =
        std::sqrt(std::max(amrex::Real(0.0), gamma * gamma - amrex::Real(1.0))) / gamma;
    if (beta <= amrex::Real(1.0e-9)) {
        return amrex::Real(2.0) * clamp_unit(draw_polar) - amrex::Real(1.0);  // isotropic as T -> 0
    }
    amrex::Real const b = amrex::Real(0.5) * gamma * (gamma - amrex::Real(1.0)) * (gamma - amrex::Real(2.0));
    amrex::Real const t_lo = amrex::Real(1.0) - beta;   // t at mu = +1
    amrex::Real const t_hi = amrex::Real(1.0) + beta;   // t at mu = -1
    // Envelope = max over t of (1 + b t); the DCS bracket is >= 0 for physical mu.
    amrex::Real env = amrex::Real(1.0) + b * (b >= amrex::Real(0.0) ? t_hi : t_lo);
    if (!(env > amrex::Real(0.0))) {
        return amrex::Real(2.0) * clamp_unit(draw_polar) - amrex::Real(1.0);
    }

    // Round 0 consumes the pre-drawn polar uniform for the t proposal; the accept
    // draw comes from the shared stream.  Photoelectric RNG-policy exception: the
    // second pre-drawn uniform is the cone azimuth (used at the call site), so it
    // seeds the stream rather than serving as a round-0 proposal.
    RreaUniformStream stream(static_cast<double>(clamp_unit(draw_polar)),
                                static_cast<double>(clamp_unit(draw_azimuth)));

    // Inverse CDF of p(t) ~ t^-4 on [t_lo, t_hi]:  t^-3 = t_lo^-3 - u (t_lo^-3 - t_hi^-3).
    amrex::Real const inv_lo = amrex::Real(1.0) / (t_lo * t_lo * t_lo);
    amrex::Real const inv_hi = amrex::Real(1.0) / (t_hi * t_hi * t_hi);
    amrex::Real mu = amrex::Real(1.0);
    int constexpr max_iter = 128;
    for (int iter = 0; iter < max_iter; ++iter) {
        amrex::Real const u_t = (iter == 0) ? clamp_unit(draw_polar)
                                            : static_cast<amrex::Real>(stream.Next());
        amrex::Real const inv_t3 = inv_lo - u_t * (inv_lo - inv_hi);
        amrex::Real const t = std::cbrt(amrex::Real(1.0) / std::max(inv_t3, amrex::Real(1.0e-30)));
        mu = (amrex::Real(1.0) - t) / beta;
        mu = std::max(amrex::Real(-1.0), std::min(amrex::Real(1.0), mu));
        amrex::Real const weight = (amrex::Real(1.0) - mu * mu) * (amrex::Real(1.0) + b * t);
        if (weight >= static_cast<amrex::Real>(stream.Next()) * env) {
            break;
        }
    }
    return mu;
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
    RreaPairFinalState state;
    state.channel = channel;

    bool const triplet = channel == RreaPhotonChannel::PairTriplet;
    bool const nuclear = channel == RreaPhotonChannel::PairNuclear
        || channel == RreaPhotonChannel::PairProduction;
    if (!triplet && !nuclear) {
        amrex::Abort("SamplePairFinalState called for a non-pair photon channel");
    }

    amrex::Real const threshold = triplet ? kPairTripletThresholdEv : kPairNuclearThresholdEv;
    if (photon_energy_eV < threshold) {
        return state;
    }

    // geant4_pair_energy_share_2026_07:
    // Sample the electron total-energy fraction x = E_e-/(E_e- + E_e+) from the
    // Geant4 BetheHeitler5D-derived conditional CDF (pair_energy_share_cdf_geant4_air),
    // replacing the old heuristic low-invariant-mass draw (finding B).  The two
    // leptons share the photon energy -- the nuclear recoil momentum is ~keV,
    // negligible against the ~MeV leptons -- and are each emitted with the
    // characteristic pair opening angle ~ mc^2/E about the incident photon axis
    // (the local +z of the returned direction frame).  The scalar kinetic-energy
    // ledger is closed by the schema4_pair_energy_closure block below; the nuclear
    // recoil (or, for triplet, the atomic electron) absorbs the residual.
    auto const share_it = m_conditional_cdfs.find("pair_energy_share_cdf_geant4_air");
    if (share_it == m_conditional_cdfs.end()) {
        amrex::Abort("pair_energy_share_cdf_geant4_air is not loaded");
    }
    amrex::Real x_electron = sample_conditional_cdf(
        share_it->second, photon_energy_eV, clamp_unit(draw_invariant), false);
    x_electron = std::max(amrex::Real(0.0), std::min(amrex::Real(1.0), x_electron));

    // Total energy shared by the two created leptons: ~ the photon energy for
    // BOTH nuclear and triplet conversion.  triplet_spectator_recoil_fix
    // (photon review 2026-07): the triplet channel IS live (the schema-4/5
    // channel table carries nonzero p_pair_triplet_charged_feedback above
    // 4*m_e*c^2), and the old triplet budget of (E_gamma - m_e*c^2) forced the
    // energy-closure block below to hand the atomic recoil electron a fixed
    // +m_e*c^2 residual -- a ~511 keV electron along the photon axis on every
    // triplet event.  Physically the recoil spectrum is soft; treat the target
    // electron as a spectator (kinetic ~ 0, still booked as target ionization
    // by the caller) and give the pair the full kinetic budget E_gamma -
    // 2*m_e*c^2, which closes the ledger with zero residual away from clamps.
    amrex::Real const lepton_budget_eV = photon_energy_eV;
    amrex::Real const e_electron_total = std::max(kElectronRestEnergyEv, x_electron * lepton_budget_eV);
    amrex::Real const e_positron_total = std::max(kElectronRestEnergyEv, (amrex::Real(1.0) - x_electron) * lepton_budget_eV);

    state.valid = true;
    state.electron_energy_eV = std::max(amrex::Real(0.0), e_electron_total - kElectronRestEnergyEv);
    state.positron_energy_eV = std::max(amrex::Real(0.0), e_positron_total - kElectronRestEnergyEv);

    // Small pair opening angle ~ mc^2/E about the photon axis (local +z): a
    // Rayleigh-distributed polar angle with that scale reproduces the strongly
    // forward emission characteristic of high-energy pair production.
    auto const emission_dir = [](amrex::Real e_total_eV, amrex::Real u_polar, amrex::Real u_azimuth,
                                 amrex::Real& dx, amrex::Real& dy, amrex::Real& dz) {
        amrex::Real const theta_char = e_total_eV > kElectronRestEnergyEv
            ? kElectronRestEnergyEv / e_total_eV : amrex::Real(1.0);
        amrex::Real const theta = std::min(
            theta_char * safe_sqrt(-amrex::Real(2.0) * std::log(std::max(
                amrex::Real(1.0e-12), amrex::Real(1.0) - clamp_unit(u_polar)))),
            kTwoPi * amrex::Real(0.5));
        amrex::Real const cos_theta = std::cos(theta);
        amrex::Real const sin_theta = safe_sqrt(amrex::Real(1.0) - cos_theta * cos_theta);
        amrex::Real const phi = kTwoPi * clamp_unit(u_azimuth);
        dx = sin_theta * std::cos(phi);
        dy = sin_theta * std::sin(phi);
        dz = cos_theta;
    };
    emission_dir(e_electron_total, draw_lepton_polar, draw_pair_azimuth,
                 state.electron_dir_x, state.electron_dir_y, state.electron_dir_z);
    emission_dir(e_positron_total, draw_pair_polar, draw_lepton_azimuth,
                 state.positron_dir_x, state.positron_dir_y, state.positron_dir_z);

    if (triplet) {
        state.creates_target_ion = true;
        state.has_recoil_electron = true;
        // Spectator recoil: stays ~0; the closure below only absorbs
        // near-threshold clamp residuals, not a systematic +m_e*c^2.
        state.recoil_electron_energy_eV = amrex::Real(0.0);
        state.recoil_dir_x = amrex::Real(0.0);
        state.recoil_dir_y = amrex::Real(0.0);
        state.recoil_dir_z = amrex::Real(1.0);
    } else {
        state.local_deposit_energy_eV = amrex::Real(0.0);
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
    // schema4_pair_energy_closure:
    // The compact pair cascade is an approximate runtime sampler, not a full 5D
    // Bethe-Heitler matrix-element integrator.  Close the scalar kinetic-energy
    // ledger conservatively instead of aborting a long run when finite target
    // recoil, clamping, or near-threshold roundoff leaves a residual.  Positive
    // residuals become local/recoil deposition.  Negative residuals remove
    // energy from non-propagating deposits first, then from the recoil electron,
    // then proportionally from the created leptons.
    if (state.energy_residual_eV > amrex::Real(0.0)) {
        if (triplet) {
            state.recoil_electron_energy_eV += state.energy_residual_eV;
        } else {
            state.local_deposit_energy_eV += state.energy_residual_eV;
        }
        state.energy_residual_eV = amrex::Real(0.0);
    } else if (state.energy_residual_eV < amrex::Real(0.0)) {
        amrex::Real excess_eV = -state.energy_residual_eV;
        amrex::Real const deposit_take = std::min(state.local_deposit_energy_eV, excess_eV);
        state.local_deposit_energy_eV -= deposit_take;
        excess_eV -= deposit_take;
        amrex::Real const recoil_take = std::min(state.recoil_electron_energy_eV, excess_eV);
        state.recoil_electron_energy_eV -= recoil_take;
        excess_eV -= recoil_take;
        if (excess_eV > amrex::Real(0.0)) {
            amrex::Real const lepton_sum =
                state.electron_energy_eV + state.positron_energy_eV;
            if (lepton_sum > amrex::Real(0.0)) {
                amrex::Real const take = std::min(excess_eV, lepton_sum);
                amrex::Real const electron_fraction = state.electron_energy_eV / lepton_sum;
                state.electron_energy_eV = std::max(
                    amrex::Real(0.0),
                    state.electron_energy_eV - take * electron_fraction);
                state.positron_energy_eV = std::max(
                    amrex::Real(0.0),
                    state.positron_energy_eV - take * (amrex::Real(1.0) - electron_fraction));
                excess_eV -= take;
            }
        }
        state.energy_residual_eV = -excess_eV;
    }
    return state;
}

amrex::Real RreaInteractionTables::PositronCollisionLoss(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return interpolate_clamped_energy(Require("positron_collision_loss_air"), energy_eV) * density_ratio;
}

amrex::Real RreaInteractionTables::PositronRadiativeLoss(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return interpolate_clamped_energy(Require("positron_radiative_loss_air"), energy_eV) * density_ratio;
}

amrex::Real RreaInteractionTables::PositronEffectiveDrag(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return interpolate_clamped_energy(Require("positron_effective_drag_air"), energy_eV) * density_ratio;
}

amrex::Real RreaInteractionTables::PositronSoftRadiativeDrag(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    // soft_radiative_drag_fix: sub-cutoff continuous radiative drag (2026-07
    // scattering review).  Absent from legacy manifests -> no soft drag.
    auto const it = m_tables.find("positron_soft_radiative_drag_air");
    if (it == m_tables.end()) {
        return amrex::Real(0.0);
    }
    return interpolate_clamped_energy(it->second, energy_eV)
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
    return interpolate_clamped_energy(Require("positron_bremsstrahlung_mfp_air"), energy_eV) / density_ratio;
}

amrex::Real RreaInteractionTables::PositronHardBhabhaMeanFreePath(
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
    return interpolate_clamped_energy(Require("positron_hard_bhabha_mfp_air"), energy_eV)
        * m_hard_moller_mfp_scale
        / density_ratio;
}

amrex::Real RreaInteractionTables::PositronHardBhabhaEnergyLoss(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return interpolate_clamped_energy(Require("positron_hard_bhabha_energy_loss_air"), energy_eV) * density_ratio;
}

amrex::Real RreaInteractionTables::SamplePositronBhabhaSecondaryEnergy(
    amrex::Real primary_energy_eV,
    amrex::Real cdf_u) const
{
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
    auto const& table = Require("positron_annihilation_mfp_air");
    amrex::Real mfp_stp_m = interpolate_clamped_energy(table, energy_eV);
    // annihilation_mfp_low_energy_extension (e-/e+ transport review 2026-07,
    // B1b): the table starts at 10 keV while the transport cutoff is 1 keV, so
    // the flat endpoint clamp underestimated the rising low-energy cross
    // section.  Below the table front, scale by the sigma ~ 1/beta Heitler
    // low-energy limit: lambda(E) = lambda(E_min) * beta(E) / beta(E_min)
    // (exact Heitler deviates from 1/beta by < 1 percent there).  At or above
    // the table front this branch is never taken -> bit-identical.
    if (!table.energy_eV.empty() && energy_eV < table.energy_eV.front()
        && energy_eV > amrex::Real(0.0)) {
        auto const beta_of = [](amrex::Real kinetic_eV) {
            amrex::Real const gamma =
                amrex::Real(1.0) + kinetic_eV / kElectronRestEnergyEv;
            return std::sqrt(std::max(
                amrex::Real(0.0),
                amrex::Real(1.0) - amrex::Real(1.0) / (gamma * gamma)));
        };
        amrex::Real const beta_min = beta_of(table.energy_eV.front());
        if (beta_min > amrex::Real(0.0)) {
            mfp_stp_m *= beta_of(energy_eV) / beta_min;
        }
    }
    return mfp_stp_m / density_ratio;
}

RreaPositronAnnihilationFinalState RreaInteractionTables::SamplePositronAnnihilationFinalState(
    amrex::Real positron_kinetic_energy_eV,
    amrex::Real draw_energy,
    amrex::Real draw_accept,
    amrex::Real draw_azimuth) const
{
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
    return interpolate_clamped_energy(Require("positron_transport_mfp_air"), energy_eV) / density_ratio;
}

amrex::Real RreaInteractionTables::PositronElasticTransportMeanFreePath(
    amrex::Real energy_eV,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive");
    }
    return interpolate_clamped_energy(Require("positron_transport_mfp_air"), energy_eV) / density_ratio;
}

amrex::Real RreaInteractionTables::PositronMultipleScatteringThetaRms(
    amrex::Real energy_eV,
    amrex::Real ds_m,
    amrex::Real density_ratio) const
{
    if (density_ratio <= amrex::Real(0.0) || ds_m < amrex::Real(0.0)) {
        amrex::Abort("density_ratio must be positive and ds_m nonnegative");
    }
    amrex::Real const lambda1_m_stp = interpolate_clamped_energy(Require("positron_transport_mfp_air"), energy_eV);
    return moliere_core_theta_rms_from_transport_mfp(
        energy_eV, ds_m, density_ratio, lambda1_m_stp);
}

}  // namespace rrea
