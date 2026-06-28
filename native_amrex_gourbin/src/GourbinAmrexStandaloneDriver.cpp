#include "gourbin/GourbinAmrexAdvance.H"
#include "gourbin/GourbinConstants.H"

#include <AMReX.H>
#include <AMReX_Array.H>
#include <AMReX_Array4.H>
#include <AMReX_Box.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_IntVect.H>
#include <AMReX_MFIter.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>
#include <AMReX_RealBox.H>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

struct DriverConfig {
    std::string mode = "smoke";
    std::filesystem::path output_dir = "gourbin_amrex_standalone_run";
    int n_cell_r = 32;
    int n_cell_z = 80;
    int max_grid_size = 32;
    int max_step = 20;
    int diag_interval = 5;
    double radius_m = 1200.0;
    double height_m = 3000.0;
    double acceleration_z_max_m = 400.0;
    double initial_ez_v_per_m = -400000.0;
    double dt_s = 2.5e-9;
    double final_time_s = 5.0e-8;
    double source_radius_m = 1200.0;
    double ionization_yield_per_primary = 3.0e8;
    double electron_mobility_m2_per_vs = 0.1;
    double attachment_frequency_s = 2.0e6;
    double injection_rate_per_s = 2.94e21;
    bool all_paper_rates = false;
    bool quiet = false;
};

struct Metrics {
    double time_s = 0.0;
    double mean_field_fraction = 0.0;
    double min_field_fraction = std::numeric_limits<double>::infinity();
    double max_field_fraction = 0.0;
    double max_low_electron_density_m3 = 0.0;
    double max_sigma_s_per_m = 0.0;
    double min_tau_m_s = std::numeric_limits<double>::infinity();
    double total_low_electrons = 0.0;
    double acceleration_volume_m3 = 0.0;
};

std::vector<double> paper_rates()
{
    return {
        2.94e13,
        2.94e14,
        2.94e15,
        2.94e16,
        2.94e17,
        2.94e18,
        2.94e19,
        2.94e20,
        2.94e21,
    };
}

std::string value_after_equals(std::string const& arg, char const* key)
{
    std::string const prefix = std::string(key) + "=";
    if (arg.rfind(prefix, 0) == 0) {
        return arg.substr(prefix.size());
    }
    return {};
}

double parse_double(std::string const& value, char const* key)
{
    char* end = nullptr;
    double parsed = std::strtod(value.c_str(), &end);
    if (end == value.c_str() || *end != '\0') {
        throw std::runtime_error(std::string("Could not parse ") + key + " as double: " + value);
    }
    return parsed;
}

int parse_int(std::string const& value, char const* key)
{
    char* end = nullptr;
    long parsed = std::strtol(value.c_str(), &end, 10);
    if (end == value.c_str() || *end != '\0') {
        throw std::runtime_error(std::string("Could not parse ") + key + " as int: " + value);
    }
    return static_cast<int>(parsed);
}

void apply_mode_defaults(DriverConfig& config)
{
    if (config.mode == "smoke") {
        config.n_cell_r = 32;
        config.n_cell_z = 80;
        config.max_grid_size = 32;
        config.final_time_s = 5.0e-8;
        config.max_step = 20;
        config.diag_interval = 1;
        config.all_paper_rates = false;
        config.injection_rate_per_s = 2.94e21;
    } else if (config.mode == "full") {
        config.n_cell_r = 240;
        config.n_cell_z = 600;
        config.max_grid_size = 64;
        config.final_time_s = 1.67e-6;
        config.max_step = 668;
        config.diag_interval = 10;
        config.all_paper_rates = true;
    } else {
        throw std::runtime_error("Unknown --mode. Use smoke or full.");
    }
}

DriverConfig parse_args(int argc, char** argv)
{
    DriverConfig config;
    for (int i = 1; i < argc; ++i) {
        std::string const arg = argv[i];
        if (arg == "--help" || arg == "-h") {
            amrex::Print()
                << "Usage: gourbin_amrex_standalone [--mode=smoke|full] [options]\n"
                << "  --output-dir=PATH\n"
                << "  --rate=2.94e21\n"
                << "  --n-cell-r=N --n-cell-z=N --max-step=N --diag-interval=N\n"
                << "  --final-time-s=T --dt-s=DT --source-radius-m=R\n"
                << "  --ionization-yield-per-primary=Y\n";
            std::exit(0);
        }

        std::string value;
        if (!(value = value_after_equals(arg, "--mode")).empty()) {
            config.mode = value;
        } else if (!(value = value_after_equals(arg, "--output-dir")).empty()) {
            config.output_dir = value;
        } else if (!(value = value_after_equals(arg, "--rate")).empty()) {
            config.injection_rate_per_s = parse_double(value, "--rate");
            config.all_paper_rates = false;
        } else if (!(value = value_after_equals(arg, "--n-cell-r")).empty()) {
            config.n_cell_r = parse_int(value, "--n-cell-r");
        } else if (!(value = value_after_equals(arg, "--n-cell-z")).empty()) {
            config.n_cell_z = parse_int(value, "--n-cell-z");
        } else if (!(value = value_after_equals(arg, "--max-grid-size")).empty()) {
            config.max_grid_size = parse_int(value, "--max-grid-size");
        } else if (!(value = value_after_equals(arg, "--max-step")).empty()) {
            config.max_step = parse_int(value, "--max-step");
        } else if (!(value = value_after_equals(arg, "--diag-interval")).empty()) {
            config.diag_interval = parse_int(value, "--diag-interval");
        } else if (!(value = value_after_equals(arg, "--final-time-s")).empty()) {
            config.final_time_s = parse_double(value, "--final-time-s");
        } else if (!(value = value_after_equals(arg, "--dt-s")).empty()) {
            config.dt_s = parse_double(value, "--dt-s");
        } else if (!(value = value_after_equals(arg, "--source-radius-m")).empty()) {
            config.source_radius_m = parse_double(value, "--source-radius-m");
        } else if (!(value = value_after_equals(arg, "--ionization-yield-per-primary")).empty()) {
            config.ionization_yield_per_primary = parse_double(value, "--ionization-yield-per-primary");
        } else if (!(value = value_after_equals(arg, "--electron-mobility-m2-per-vs")).empty()) {
            config.electron_mobility_m2_per_vs = parse_double(value, "--electron-mobility-m2-per-vs");
        } else if (!(value = value_after_equals(arg, "--attachment-frequency-s")).empty()) {
            config.attachment_frequency_s = parse_double(value, "--attachment-frequency-s");
        } else if (arg == "--all-paper-rates") {
            config.all_paper_rates = true;
        } else if (arg == "--single-rate") {
            config.all_paper_rates = false;
        } else if (arg == "--quiet") {
            config.quiet = true;
        } else {
            throw std::runtime_error("Unknown argument: " + arg);
        }
    }

    std::string const mode = config.mode;
    apply_mode_defaults(config);
    config.mode = mode;

    for (int i = 1; i < argc; ++i) {
        std::string const arg = argv[i];
        std::string value;
        if (!(value = value_after_equals(arg, "--output-dir")).empty()) {
            config.output_dir = value;
        } else if (!(value = value_after_equals(arg, "--rate")).empty()) {
            config.injection_rate_per_s = parse_double(value, "--rate");
            config.all_paper_rates = false;
        } else if (!(value = value_after_equals(arg, "--n-cell-r")).empty()) {
            config.n_cell_r = parse_int(value, "--n-cell-r");
        } else if (!(value = value_after_equals(arg, "--n-cell-z")).empty()) {
            config.n_cell_z = parse_int(value, "--n-cell-z");
        } else if (!(value = value_after_equals(arg, "--max-grid-size")).empty()) {
            config.max_grid_size = parse_int(value, "--max-grid-size");
        } else if (!(value = value_after_equals(arg, "--max-step")).empty()) {
            config.max_step = parse_int(value, "--max-step");
        } else if (!(value = value_after_equals(arg, "--diag-interval")).empty()) {
            config.diag_interval = parse_int(value, "--diag-interval");
        } else if (!(value = value_after_equals(arg, "--final-time-s")).empty()) {
            config.final_time_s = parse_double(value, "--final-time-s");
        } else if (!(value = value_after_equals(arg, "--dt-s")).empty()) {
            config.dt_s = parse_double(value, "--dt-s");
        } else if (!(value = value_after_equals(arg, "--source-radius-m")).empty()) {
            config.source_radius_m = parse_double(value, "--source-radius-m");
        } else if (!(value = value_after_equals(arg, "--ionization-yield-per-primary")).empty()) {
            config.ionization_yield_per_primary = parse_double(value, "--ionization-yield-per-primary");
        } else if (!(value = value_after_equals(arg, "--electron-mobility-m2-per-vs")).empty()) {
            config.electron_mobility_m2_per_vs = parse_double(value, "--electron-mobility-m2-per-vs");
        } else if (!(value = value_after_equals(arg, "--attachment-frequency-s")).empty()) {
            config.attachment_frequency_s = parse_double(value, "--attachment-frequency-s");
        }
    }

    config.max_step = std::min(config.max_step, static_cast<int>(std::ceil(config.final_time_s / config.dt_s)));
    if (config.n_cell_r <= 0 || config.n_cell_z <= 0 || config.max_step <= 0 || config.dt_s <= 0.0) {
        throw std::runtime_error("Invalid grid or time-step configuration");
    }
    return config;
}

amrex::Geometry make_geometry(DriverConfig const& config)
{
    amrex::Box domain(
        amrex::IntVect(AMREX_D_DECL(0, 0, 0)),
        amrex::IntVect(AMREX_D_DECL(config.n_cell_r - 1, config.n_cell_z - 1, 0)));
    amrex::RealBox real_box(
        {AMREX_D_DECL(0.0, 0.0, 0.0)},
        {AMREX_D_DECL(config.radius_m, config.height_m, 0.0)});
    amrex::Array<int, AMREX_SPACEDIM> periodic{AMREX_D_DECL(0, 0, 0)};
    return amrex::Geometry(domain, &real_box, amrex::CoordSys::cartesian, periodic.data());
}

double acceleration_source_volume(DriverConfig const& config)
{
    double const r = std::min(config.source_radius_m, config.radius_m);
    double const z = std::min(config.acceleration_z_max_m, config.height_m);
    return kPi * r * r * z;
}

void deposit_ionization_source(
    amrex::MultiFab& low_electron_source,
    amrex::MultiFab& positive_ion_source,
    amrex::Geometry const& geom,
    DriverConfig const& config,
    double injection_rate_per_s)
{
    low_electron_source.setVal(0.0);
    positive_ion_source.setVal(0.0);
    double const volume = acceleration_source_volume(config);
    double const source_density_per_m3_s =
        injection_rate_per_s * config.ionization_yield_per_primary / volume;
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();

    for (amrex::MFIter mfi(low_electron_source, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        amrex::Box const bx = mfi.tilebox();
        auto const src_low = low_electron_source.array(mfi);
        auto const src_pos = positive_ion_source.array(mfi);
        for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
            double const z = plo[1] + (static_cast<double>(j) + 0.5) * dx[1];
            for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                double const r = plo[0] + (static_cast<double>(i) + 0.5) * dx[0];
                double const value = (r <= config.source_radius_m && z <= config.acceleration_z_max_m)
                    ? source_density_per_m3_s
                    : 0.0;
                src_low(i, j, 0) = value;
                src_pos(i, j, 0) = value;
            }
        }
    }
}

double cell_volume_rz(amrex::Geometry const& geom, int i, int j)
{
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    double const r = plo[0] + (static_cast<double>(i) + 0.5) * dx[0];
    return 2.0 * kPi * r * dx[0] * dx[1];
}

Metrics compute_metrics(
    amrex::MultiFab const& ez,
    gourbin::LowEnergyFluidState const& fluid,
    amrex::Geometry const& geom,
    DriverConfig const& config,
    double time_s)
{
    Metrics metrics;
    metrics.time_s = time_s;
    double weighted_field_sum = 0.0;
    double volume_sum = 0.0;

    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    double const e0 = std::abs(config.initial_ez_v_per_m);

    for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        amrex::Box const bx = mfi.validbox();
        auto const ez_arr = ez.const_array(mfi);
        auto const ne = fluid.LowElectronDensity().const_array(mfi);
        auto const sigma = fluid.Conductivity().const_array(mfi);
        auto const tau = fluid.MaxwellTime().const_array(mfi);

        for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
            double const z = plo[1] + (static_cast<double>(j) + 0.5) * dx[1];
            bool const in_acceleration = z <= config.acceleration_z_max_m;
            for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                double const volume = cell_volume_rz(geom, i, j);
                metrics.max_low_electron_density_m3 =
                    std::max(metrics.max_low_electron_density_m3, ne(i, j, 0));
                metrics.max_sigma_s_per_m = std::max(metrics.max_sigma_s_per_m, sigma(i, j, 0));
                metrics.min_tau_m_s = std::min(metrics.min_tau_m_s, tau(i, j, 0));
                metrics.total_low_electrons += ne(i, j, 0) * volume;

                if (in_acceleration) {
                    double const fraction = std::abs(ez_arr(i, j, 0)) / e0;
                    weighted_field_sum += fraction * volume;
                    volume_sum += volume;
                    metrics.min_field_fraction = std::min(metrics.min_field_fraction, fraction);
                    metrics.max_field_fraction = std::max(metrics.max_field_fraction, fraction);
                }
            }
        }
    }

    amrex::ParallelDescriptor::ReduceRealSum(weighted_field_sum);
    amrex::ParallelDescriptor::ReduceRealSum(volume_sum);
    amrex::ParallelDescriptor::ReduceRealSum(metrics.total_low_electrons);
    amrex::ParallelDescriptor::ReduceRealMax(metrics.max_low_electron_density_m3);
    amrex::ParallelDescriptor::ReduceRealMax(metrics.max_sigma_s_per_m);
    amrex::ParallelDescriptor::ReduceRealMin(metrics.min_tau_m_s);
    amrex::ParallelDescriptor::ReduceRealMin(metrics.min_field_fraction);
    amrex::ParallelDescriptor::ReduceRealMax(metrics.max_field_fraction);

    metrics.acceleration_volume_m3 = volume_sum;
    metrics.mean_field_fraction = (volume_sum > 0.0) ? weighted_field_sum / volume_sum : 0.0;
    if (!std::isfinite(metrics.min_field_fraction)) {
        metrics.min_field_fraction = 0.0;
    }
    return metrics;
}

std::string case_id_from_rate(double rate)
{
    std::ostringstream out;
    out << "rate_" << std::scientific << std::setprecision(2) << rate;
    std::string value = out.str();
    std::replace(value.begin(), value.end(), '+', 'p');
    return value;
}

void write_metadata(
    std::filesystem::path const& output_dir,
    DriverConfig const& config)
{
    if (!amrex::ParallelDescriptor::IOProcessor()) {
        return;
    }
    std::ofstream out(output_dir / "run_metadata.json");
    out << std::setprecision(17);
    out << "{\n"
        << "  \"driver\": \"gourbin_amrex_standalone\",\n"
        << "  \"mode\": \"" << config.mode << "\",\n"
        << "  \"scope\": \"native_amrex_solver_only_source_driven_conductivity_poisson\",\n"
        << "  \"geometry\": \"RZ interpreted as AMReX 2D r-z\",\n"
        << "  \"domain_radius_m\": " << config.radius_m << ",\n"
        << "  \"domain_height_m\": " << config.height_m << ",\n"
        << "  \"acceleration_z_max_m\": " << config.acceleration_z_max_m << ",\n"
        << "  \"initial_ez_v_per_m\": " << config.initial_ez_v_per_m << ",\n"
        << "  \"n_cell_r\": " << config.n_cell_r << ",\n"
        << "  \"n_cell_z\": " << config.n_cell_z << ",\n"
        << "  \"dt_s\": " << config.dt_s << ",\n"
        << "  \"max_step\": " << config.max_step << ",\n"
        << "  \"final_time_s\": " << config.final_time_s << ",\n"
        << "  \"source_region\": \"0 <= z <= acceleration_z_max_m, 0 <= r <= source_radius_m\",\n"
        << "  \"source_radius_m\": " << config.source_radius_m << ",\n"
        << "  \"ionization_yield_per_primary\": " << config.ionization_yield_per_primary << ",\n"
        << "  \"warning\": \"This run exercises the native AMReX field solver and low-energy fluid closure; it does not include high-energy Monte Carlo/PIC photon-electron transport.\"\n"
        << "}\n";
}

Metrics run_case(
    DriverConfig const& config,
    double rate,
    std::filesystem::path const& case_dir)
{
    amrex::Geometry geom = make_geometry(config);
    amrex::BoxArray ba(geom.Domain());
    ba.maxSize(config.max_grid_size);
    amrex::DistributionMapping dm(ba);

    amrex::MultiFab phi(ba, dm, 1, 1);
    amrex::MultiFab rho(ba, dm, 1, 0);
    amrex::MultiFab er(ba, dm, 1, 0);
    amrex::MultiFab ez(ba, dm, 1, 0);
    rho.setVal(0.0);

    gourbin::GourbinAmrexLevelBinding binding{
        geom,
        ba,
        dm,
        &phi,
        &rho,
        nullptr,
        &er,
        &ez,
    };
    gourbin::GourbinAmrexAdvance advance({binding}, 1);

    gourbin::GourbinAmrexAdvanceConfig advance_config;
    advance_config.field_initializer.ez_acceleration_v_per_m = config.initial_ez_v_per_m;
    advance_config.field_initializer.acceleration_z_max_m = config.acceleration_z_max_m;
    advance_config.fluid.electron_mobility_m2_per_vs = config.electron_mobility_m2_per_vs;
    advance_config.fluid.attachment_frequency_s = config.attachment_frequency_s;
    advance_config.poisson.verbose = config.quiet ? 0 : 1;
    advance_config.poisson.relative_tolerance = 1.0e-10;
    advance_config.poisson.absolute_tolerance = 1.0e-12;
    advance.InitializeAccelerationField(advance_config.field_initializer);

    std::ofstream timeseries;
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::filesystem::create_directories(case_dir);
        timeseries.open(case_dir / "time_series.csv");
        timeseries << "step,time_s,mean_field_fraction,min_field_fraction,max_field_fraction,"
                   << "max_low_electron_density_m3,max_sigma_s_per_m,min_tau_m_s,total_low_electrons\n";
    }

    Metrics metrics = compute_metrics(ez, advance.Fluid(0), geom, config, 0.0);
    int const write_every = std::max(config.diag_interval, 1);
    auto write_row = [&](int step, Metrics const& row) {
        if (amrex::ParallelDescriptor::IOProcessor()) {
            timeseries << step << "," << std::setprecision(17)
                       << row.time_s << ","
                       << row.mean_field_fraction << ","
                       << row.min_field_fraction << ","
                       << row.max_field_fraction << ","
                       << row.max_low_electron_density_m3 << ","
                       << row.max_sigma_s_per_m << ","
                       << row.min_tau_m_s << ","
                       << row.total_low_electrons << "\n";
        }
    };
    write_row(0, metrics);

    for (int step = 1; step <= config.max_step; ++step) {
        double const time_s = static_cast<double>(step) * config.dt_s;
        deposit_ionization_source(
            advance.Fluid(0).LowElectronSourceRate(),
            advance.Fluid(0).PositiveIonSourceRate(),
            geom,
            config,
            rate);
        advance.AdvanceOneStep(config.dt_s, advance_config);
        if (step % write_every == 0 || step == config.max_step) {
            metrics = compute_metrics(ez, advance.Fluid(0), geom, config, time_s);
            write_row(step, metrics);
        }
    }

    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ofstream final(case_dir / "final_metrics.json");
        final << std::setprecision(17);
        final << "{\n"
              << "  \"case_id\": \"" << case_id_from_rate(rate) << "\",\n"
              << "  \"injection_rate_per_s\": " << rate << ",\n"
              << "  \"max_step\": " << config.max_step << ",\n"
              << "  \"final_time_s\": " << metrics.time_s << ",\n"
              << "  \"mean_field_fraction\": " << metrics.mean_field_fraction << ",\n"
              << "  \"min_field_fraction\": " << metrics.min_field_fraction << ",\n"
              << "  \"max_field_fraction\": " << metrics.max_field_fraction << ",\n"
              << "  \"max_low_electron_density_m3\": " << metrics.max_low_electron_density_m3 << ",\n"
              << "  \"max_sigma_s_per_m\": " << metrics.max_sigma_s_per_m << ",\n"
              << "  \"min_tau_m_s\": " << metrics.min_tau_m_s << ",\n"
              << "  \"total_low_electrons\": " << metrics.total_low_electrons << "\n"
              << "}\n";
    }
    return metrics;
}

}  // namespace

int main(int argc, char** argv)
{
    amrex::Initialize(argc, argv);
    int status = 0;
    try {
        DriverConfig const config = parse_args(argc, argv);
        std::vector<double> const rates = config.all_paper_rates
            ? paper_rates()
            : std::vector<double>{config.injection_rate_per_s};

        if (amrex::ParallelDescriptor::IOProcessor()) {
            std::filesystem::create_directories(config.output_dir);
        }
        amrex::ParallelDescriptor::Barrier();
        write_metadata(config.output_dir, config);

        std::ofstream summary;
        if (amrex::ParallelDescriptor::IOProcessor()) {
            summary.open(config.output_dir / "summary.csv");
            summary << "case_id,injection_rate_per_s,final_time_s,mean_field_fraction,"
                    << "min_field_fraction,max_field_fraction,max_low_electron_density_m3,"
                    << "max_sigma_s_per_m,min_tau_m_s,total_low_electrons\n";
        }

        for (double const rate : rates) {
            std::string const case_id = case_id_from_rate(rate);
            amrex::Print() << "Running " << case_id << " rate=" << rate << "\n";
            Metrics const metrics = run_case(config, rate, config.output_dir / case_id);
            if (amrex::ParallelDescriptor::IOProcessor()) {
                summary << case_id << "," << std::setprecision(17)
                        << rate << ","
                        << metrics.time_s << ","
                        << metrics.mean_field_fraction << ","
                        << metrics.min_field_fraction << ","
                        << metrics.max_field_fraction << ","
                        << metrics.max_low_electron_density_m3 << ","
                        << metrics.max_sigma_s_per_m << ","
                        << metrics.min_tau_m_s << ","
                        << metrics.total_low_electrons << "\n";
            }
        }
        amrex::Print() << "Wrote " << config.output_dir.string() << "\n";
    } catch (std::exception const& exc) {
        amrex::Print() << "gourbin_amrex_standalone failed: " << exc.what() << "\n";
        status = 1;
    }
    amrex::Finalize();
    return status;
}
