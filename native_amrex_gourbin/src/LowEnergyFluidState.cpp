#include "gourbin/LowEnergyFluidState.H"

#include "gourbin/GourbinConstants.H"

#include <AMReX_Array4.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_MFIter.H>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace gourbin {

namespace {

std::unique_ptr<amrex::MultiFab> make_scalar_field(
    amrex::BoxArray const& ba,
    amrex::DistributionMapping const& dm,
    int n_grow)
{
    return std::make_unique<amrex::MultiFab>(ba, dm, 1, n_grow);
}

}  // namespace

LowEnergyFluidState::LowEnergyFluidState(
    amrex::BoxArray const& ba,
    amrex::DistributionMapping const& dm,
    int n_grow)
    : m_ne_low(make_scalar_field(ba, dm, n_grow)),
      m_n_pos(make_scalar_field(ba, dm, n_grow)),
      m_n_neg(make_scalar_field(ba, dm, n_grow)),
      m_s_low_electron(make_scalar_field(ba, dm, n_grow)),
      m_s_positive_ion(make_scalar_field(ba, dm, n_grow)),
      m_s_direct_negative_ion(make_scalar_field(ba, dm, n_grow)),
      m_sigma(make_scalar_field(ba, dm, n_grow)),
      m_tau_m(make_scalar_field(ba, dm, n_grow)),
      m_rho_fluid(make_scalar_field(ba, dm, n_grow))
{
    SetVal(0.0);
}

void LowEnergyFluidState::SetVal(double value)
{
    m_ne_low->setVal(value);
    m_n_pos->setVal(value);
    m_n_neg->setVal(value);
    m_s_low_electron->setVal(value);
    m_s_positive_ion->setVal(value);
    m_s_direct_negative_ion->setVal(value);
    m_sigma->setVal(value);
    m_tau_m->setVal(value);
    m_rho_fluid->setVal(value);
}

void LowEnergyFluidState::UpdateFromIonizationSource(
    double dt,
    LowEnergyFluidConfig const& config)
{
    if (dt < 0.0) {
        throw std::runtime_error("LowEnergyFluidState requires non-negative dt");
    }

    double const attachment_frequency = std::max(config.attachment_frequency_s, 0.0);
    double const attachment_decay = std::exp(-attachment_frequency * dt);
    double const source_attachment_factor = (attachment_frequency > 0.0)
        ? (1.0 - attachment_decay) / attachment_frequency
        : dt;
    double const recombination = std::max(config.recombination_coefficient_m3_per_s, 0.0);

    for (amrex::MFIter mfi(*m_ne_low, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const ne = m_ne_low->array(mfi);
        auto const np = m_n_pos->array(mfi);
        auto const nn = m_n_neg->array(mfi);
        auto const src_low_electron = m_s_low_electron->array(mfi);
        auto const src_positive_ion = m_s_positive_ion->array(mfi);
        auto const src_direct_negative_ion = m_s_direct_negative_ion->array(mfi);
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                double const low_electron_source_rate =
                    amrex::max(src_low_electron(i, j, k), 0.0);
                double const positive_ion_source_density =
                    amrex::max(src_positive_ion(i, j, k), 0.0) * dt;
                double const direct_negative_ion_source_density =
                    amrex::max(src_direct_negative_ion(i, j, k), 0.0) * dt;
                double const low_electron_source_density = low_electron_source_rate * dt;
                double const old_ne = amrex::max(ne(i, j, k), 0.0);

                // Exact update for dne/dt = S_low - nu_att*ne over this step,
                // assuming the ionization source is constant during dt.
                double const new_ne = (attachment_frequency > 0.0)
                    ? old_ne * attachment_decay
                        + low_electron_source_rate * source_attachment_factor
                    : old_ne + low_electron_source_density;
                double const attached = amrex::max(
                    old_ne + low_electron_source_density - new_ne,
                    0.0);

                ne(i, j, k) = amrex::max(new_ne, 0.0);
                np(i, j, k) = amrex::max(np(i, j, k), 0.0) + positive_ion_source_density;
                nn(i, j, k) = amrex::max(nn(i, j, k), 0.0)
                    + direct_negative_ion_source_density + attached;

                if (recombination > 0.0) {
                    double const raw_loss = recombination * np(i, j, k) * nn(i, j, k) * dt;
                    double const pair_loss = amrex::min(
                        amrex::min(np(i, j, k), nn(i, j, k)),
                        raw_loss);
                    np(i, j, k) = amrex::max(np(i, j, k) - pair_loss, 0.0);
                    nn(i, j, k) = amrex::max(nn(i, j, k) - pair_loss, 0.0);
                }

                src_low_electron(i, j, k) = 0.0;
                src_positive_ion(i, j, k) = 0.0;
                src_direct_negative_ion(i, j, k) = 0.0;
            });
    }
}

void LowEnergyFluidState::ComputeConductivity(LowEnergyFluidConfig const& config)
{
    for (amrex::MFIter mfi(*m_sigma, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const ne = m_ne_low->const_array(mfi);
        auto const np = m_n_pos->const_array(mfi);
        auto const nn = m_n_neg->const_array(mfi);
        auto const sigma = m_sigma->array(mfi);
        auto const tau = m_tau_m->array(mfi);
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                double const value = qe * (
                    config.electron_mobility_m2_per_vs * amrex::max(ne(i, j, k), 0.0)
                    + config.positive_ion_mobility_m2_per_vs * amrex::max(np(i, j, k), 0.0)
                    + config.negative_ion_mobility_m2_per_vs * amrex::max(nn(i, j, k), 0.0));
                sigma(i, j, k) = amrex::max(value, 0.0);
                tau(i, j, k) = (sigma(i, j, k) > 0.0) ? eps0 / sigma(i, j, k) : 1.0e300;
            });
    }
    ComputeFluidChargeDensity();
}

void LowEnergyFluidState::ComputeFluidChargeDensity()
{
    for (amrex::MFIter mfi(*m_rho_fluid, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const ne = m_ne_low->const_array(mfi);
        auto const np = m_n_pos->const_array(mfi);
        auto const nn = m_n_neg->const_array(mfi);
        auto const rho = m_rho_fluid->array(mfi);
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                rho(i, j, k) = qe * (
                    amrex::max(np(i, j, k), 0.0)
                    - amrex::max(nn(i, j, k), 0.0)
                    - amrex::max(ne(i, j, k), 0.0));
            });
    }
}

}  // namespace gourbin
