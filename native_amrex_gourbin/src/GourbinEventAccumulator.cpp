#include "gourbin/GourbinEventAccumulator.H"

#include "gourbin/GourbinConstants.H"

#include <AMReX_Array4.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_IntVect.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace gourbin {

namespace {

std::unique_ptr<amrex::MultiFab> make_scalar_field(
    amrex::BoxArray const& ba,
    amrex::DistributionMapping const& dm,
    int n_grow)
{
    return std::make_unique<amrex::MultiFab>(ba, dm, 1, n_grow);
}

constexpr double kPi = 3.141592653589793238462643383279502884;

}  // namespace

GourbinEventAccumulator::GourbinEventAccumulator(
    amrex::Vector<GourbinEventAccumulatorLevelBinding> level_bindings,
    int n_grow)
    : m_levels(std::move(level_bindings))
{
    if (m_levels.empty()) {
        throw std::runtime_error("GourbinEventAccumulator requires at least one level");
    }
    m_s_low_electron.reserve(m_levels.size());
    m_s_positive_ion.reserve(m_levels.size());
    m_s_direct_negative_ion.reserve(m_levels.size());
    m_ionization_event_count.reserve(m_levels.size());
    m_energy_loss_density_ev_m3.reserve(m_levels.size());
    for (auto const& level : m_levels) {
        if (level.box_array.empty()) {
            throw std::runtime_error("GourbinEventAccumulator level has empty BoxArray");
        }
        m_s_low_electron.push_back(make_scalar_field(
            level.box_array,
            level.distribution_map,
            n_grow));
        m_s_positive_ion.push_back(make_scalar_field(
            level.box_array,
            level.distribution_map,
            n_grow));
        m_s_direct_negative_ion.push_back(make_scalar_field(
            level.box_array,
            level.distribution_map,
            n_grow));
        m_ionization_event_count.push_back(make_scalar_field(
            level.box_array,
            level.distribution_map,
            n_grow));
        m_energy_loss_density_ev_m3.push_back(make_scalar_field(
            level.box_array,
            level.distribution_map,
            n_grow));
    }
    ResetAll();
}

int GourbinEventAccumulator::FinestLevel() const noexcept
{
    return static_cast<int>(m_levels.size()) - 1;
}

void GourbinEventAccumulator::Reset(int lev)
{
    m_s_low_electron.at(lev)->setVal(0.0);
    m_s_positive_ion.at(lev)->setVal(0.0);
    m_s_direct_negative_ion.at(lev)->setVal(0.0);
    m_ionization_event_count.at(lev)->setVal(0.0);
    m_energy_loss_density_ev_m3.at(lev)->setVal(0.0);
}

void GourbinEventAccumulator::ResetAll()
{
    for (int lev = 0; lev <= FinestLevel(); ++lev) {
        Reset(lev);
    }
}

void GourbinEventAccumulator::AddLowElectronSource(
    int lev,
    double r_m,
    double z_m,
    double weight)
{
    AddToField(lev, *m_s_low_electron.at(lev), r_m, z_m, weight);
}

void GourbinEventAccumulator::AddPositiveIonSource(
    int lev,
    double r_m,
    double z_m,
    double weight)
{
    AddToField(lev, *m_s_positive_ion.at(lev), r_m, z_m, weight);
}

void GourbinEventAccumulator::AddDirectNegativeIonSource(
    int lev,
    double r_m,
    double z_m,
    double weight)
{
    AddToField(lev, *m_s_direct_negative_ion.at(lev), r_m, z_m, weight);
}

void GourbinEventAccumulator::AddIonizationDiagnostic(
    int lev,
    double r_m,
    double z_m,
    double weight,
    double energy_loss_eV)
{
    AddToField(lev, *m_ionization_event_count.at(lev), r_m, z_m, weight);
    AddToField(
        lev,
        *m_energy_loss_density_ev_m3.at(lev),
        r_m,
        z_m,
        std::max(weight, 0.0) * std::max(energy_loss_eV, 0.0));
}

void GourbinEventAccumulator::NormalizeAndSync(int lev, double dt_s)
{
    if (dt_s <= 0.0) {
        throw std::runtime_error("GourbinEventAccumulator requires positive dt");
    }
    auto const& geom = m_levels.at(lev).geom;
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();

    auto normalize_source = [&](amrex::MultiFab& mf, bool divide_by_dt) {
        for (amrex::MFIter mfi(mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto const bx = mfi.tilebox();
            auto const arr = mf.array(mfi);
            amrex::ParallelFor(
                bx,
#if (AMREX_SPACEDIM >= 2)
                [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                    double const r_outer = plo[0] + (static_cast<double>(i) + 1.0) * dx[0];
                    double const r_inner = amrex::max(
                        0.0,
                        plo[0] + static_cast<double>(i) * dx[0]);
                    double const volume = kPi * (r_outer * r_outer - r_inner * r_inner) * dx[1];
#else
                [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                    double const volume = dx[0];
#endif
                    double const denom = divide_by_dt ? volume * dt_s : volume;
                    arr(i, j, k) = (denom > 0.0) ? arr(i, j, k) / denom : 0.0;
                });
        }
        mf.FillBoundary(geom.periodicity());
    };

    normalize_source(*m_s_low_electron.at(lev), true);
    normalize_source(*m_s_positive_ion.at(lev), true);
    normalize_source(*m_s_direct_negative_ion.at(lev), true);
    normalize_source(*m_ionization_event_count.at(lev), false);
    normalize_source(*m_energy_loss_density_ev_m3.at(lev), false);
}

void GourbinEventAccumulator::NormalizeAndSyncAll(double dt_s)
{
    for (int lev = 0; lev <= FinestLevel(); ++lev) {
        NormalizeAndSync(lev, dt_s);
    }
}

amrex::MultiFab& GourbinEventAccumulator::LowElectronSourceRate(int lev)
{
    return *m_s_low_electron.at(lev);
}

amrex::MultiFab& GourbinEventAccumulator::PositiveIonSourceRate(int lev)
{
    return *m_s_positive_ion.at(lev);
}

amrex::MultiFab& GourbinEventAccumulator::DirectNegativeIonSourceRate(int lev)
{
    return *m_s_direct_negative_ion.at(lev);
}

amrex::MultiFab& GourbinEventAccumulator::IonizationEventCount(int lev)
{
    return *m_ionization_event_count.at(lev);
}

amrex::MultiFab& GourbinEventAccumulator::EnergyLossDensityEvPerM3(int lev)
{
    return *m_energy_loss_density_ev_m3.at(lev);
}

amrex::MultiFab const& GourbinEventAccumulator::LowElectronSourceRate(int lev) const
{
    return *m_s_low_electron.at(lev);
}

amrex::MultiFab const& GourbinEventAccumulator::PositiveIonSourceRate(int lev) const
{
    return *m_s_positive_ion.at(lev);
}

amrex::MultiFab const& GourbinEventAccumulator::DirectNegativeIonSourceRate(int lev) const
{
    return *m_s_direct_negative_ion.at(lev);
}

amrex::MultiFab const& GourbinEventAccumulator::IonizationEventCount(int lev) const
{
    return *m_ionization_event_count.at(lev);
}

amrex::MultiFab const& GourbinEventAccumulator::EnergyLossDensityEvPerM3(int lev) const
{
    return *m_energy_loss_density_ev_m3.at(lev);
}

void GourbinEventAccumulator::AddToField(
    int lev,
    amrex::MultiFab& field,
    double r_m,
    double z_m,
    double value)
{
    if (lev < 0 || lev > FinestLevel() || !std::isfinite(value) || value == 0.0) {
        return;
    }
    auto const& geom = m_levels.at(lev).geom;
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    int const i = static_cast<int>(std::floor((r_m - plo[0]) / dx[0]));
#if (AMREX_SPACEDIM >= 2)
    int const j = static_cast<int>(std::floor((z_m - plo[1]) / dx[1]));
#else
    int const j = 0;
#endif
    amrex::IntVect const cell(AMREX_D_DECL(i, j, 0));
    if (!geom.Domain().contains(cell)) {
        return;
    }

    for (amrex::MFIter mfi(field); mfi.isValid(); ++mfi) {
        if (!mfi.validbox().contains(cell)) {
            continue;
        }
        auto const arr = field.array(mfi);
        arr(cell[0], cell[1], 0) += value;
        return;
    }
}

double GourbinEventAccumulator::CellVolumeRZ(amrex::Geometry const& geom, int i, int j)
{
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    double const r_outer = plo[0] + (static_cast<double>(i) + 1.0) * dx[0];
    double const r_inner = std::max(0.0, plo[0] + static_cast<double>(i) * dx[0]);
#if (AMREX_SPACEDIM >= 2)
    double const dz = dx[1];
#else
    double const dz = 1.0;
#endif
    return kPi * (r_outer * r_outer - r_inner * r_inner) * dz;
}

}  // namespace gourbin
