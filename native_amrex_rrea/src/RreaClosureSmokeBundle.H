#ifndef RREA_CLOSURE_SMOKE_BUNDLE_H
#define RREA_CLOSURE_SMOKE_BUNDLE_H

// Shared test-only helper: writes a synthetic authenticated electron-closure
// bundle whose rows satisfy the loader's derivation identities, so the fluid
// and advance smokes exercise the real Load() path without duplicating the
// writer.  Header-only, test TUs only; production bundles come from
// scripts/generate_rrea_fluid_closure_bundle.py.

#include "rrea/RreaConstants.H"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace rrea {
std::string rrea_sha256_bytes(std::string data);
}

namespace rrea_closure_smoke {

struct Row {
    double en_td;
    double w_1e5_cm_s;
    double eta_1e39_cm5;
};

struct Derived {
    double k0 = 0.0;
    double eta_cm5 = 0.0;
    double k3 = 0.0;
    double nu3 = 0.0;
};

inline Derived derive(Row const& row)
{
    Derived out;
    double const w_m_s = row.w_1e5_cm_s * 1.0e3;
    out.k0 = w_m_s
        / (row.en_td * rrea::townsend_v_m2 * rrea::n_loschmidt_m3);
    out.eta_cm5 = row.eta_1e39_cm5 * 1.0e-39;
    out.k3 = (w_m_s * 100.0) * out.eta_cm5;
    double const n0_cm3 = rrea::n_loschmidt_m3 * 1.0e-6;
    out.nu3 = out.k3 * n0_cm3 * n0_cm3;
    return out;
}

// A row whose derived pair is exactly (k0_target/..., nu3_target/...) up to
// round-off: invert the derivation identities for (w, eta) at this node.
inline Row row_for_targets(double en_td, double k0_target, double nu3_target)
{
    double const w_m_s =
        k0_target * en_td * rrea::townsend_v_m2 * rrea::n_loschmidt_m3;
    double const n0_cm3 = rrea::n_loschmidt_m3 * 1.0e-6;
    double const k3 = nu3_target / (n0_cm3 * n0_cm3);
    double const eta_cm5 = k3 / (w_m_s * 100.0);
    return Row{en_td, w_m_s / 1.0e3, eta_cm5 * 1.0e39};
}

inline std::string csv_text(
    std::vector<Row> const& rows,
    double two_body_value = 0.0,
    double k0_scale = 1.0)
{
    std::ostringstream csv;
    csv << "en_td,flux_drift_velocity_m_per_s,"
           "reduced_flux_mobility_ref_m2_per_v_s,eta_over_n2_cm5,"
           "three_body_rate_cm6_per_s,three_body_frequency_ref_s,"
           "two_body_frequency_ref_s,relative_uncertainty_mobility,"
           "relative_uncertainty_three_body,source_row\n";
    csv << std::setprecision(17);
    for (std::size_t index = 0; index < rows.size(); ++index) {
        auto const derived = derive(rows[index]);
        csv << rows[index].en_td << ','
            << rows[index].w_1e5_cm_s * 1.0e3 << ','
            << derived.k0 * k0_scale << ','
            << derived.eta_cm5 << ','
            << derived.k3 << ','
            << derived.nu3 << ','
            << two_body_value << ",0.015,0.1,smoke_r" << index << '\n';
    }
    return csv.str();
}

inline std::string manifest_text(
    std::string const& csv_sha256,
    double range_lo,
    double range_hi)
{
    std::ostringstream manifest;
    manifest << std::setprecision(17)
             << "{\n"
                "  \"schema_version\": 1,\n"
                "  \"model_id\": \"smoke_closure_hold_below_v1\",\n"
                "  \"reference_number_density_m3\": "
             << rrea::n_loschmidt_m3
             << ",\n"
                "  \"en_certified_range_td\": ["
             << range_lo << ", " << range_hi
             << "],\n"
                "  \"interpolation\": {\n"
                "    \"mobility\": \"piecewise_log_linear_positive\",\n"
                "    \"three_body_frequency\": "
                "\"piecewise_log_linear_positive\",\n"
                "    \"below_range_policy\": \"hold_lowest_node\",\n"
                "    \"above_range_policy\": \"forbidden\"\n"
                "  },\n"
                "  \"artifacts\": [\n"
                "    {\"path\": \"electron_flux_mobility_and_attachment.csv\","
                " \"sha256\": \""
             << csv_sha256
             << "\"}\n"
                "  ]\n"
                "}\n";
    return manifest.str();
}

// Writes CSV + manifest into `dir`; returns (manifest path, manifest sha256).
inline std::pair<std::string, std::string> write_bundle(
    std::filesystem::path const& dir,
    std::string const& csv,
    double range_lo,
    double range_hi)
{
    std::filesystem::create_directories(dir);
    std::string const manifest =
        manifest_text(rrea::rrea_sha256_bytes(csv), range_lo, range_hi);
    auto write_text = [&dir](char const* name, std::string const& text) {
        std::ofstream out(dir / name, std::ios::binary);
        out << text;
    };
    write_text("electron_flux_mobility_and_attachment.csv", csv);
    write_text("manifest.json", manifest);
    return std::make_pair(
        (dir / "manifest.json").string(), rrea::rrea_sha256_bytes(manifest));
}

}  // namespace rrea_closure_smoke

#endif
