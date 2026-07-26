#include "RreaAirInteraction.H"

#include "RreaWarpXCoupling.H"

#include "WarpX.H"

#include <AMReX.H>
#include <AMReX_IntVect.H>
#include <AMReX_ParmParse.H>
#include <AMReX_ParallelDescriptor.H>

#include <cmath>

namespace rrea::warpx {

RreaAirInteraction::RreaAirInteraction(RreaAirInteractionConfig config)
    : m_config(config)
    , m_particle_interaction(config.particle_interaction)
{}

void RreaAirInteraction::Apply(
    WarpX& warpx,
    RreaWarpXCoupling& coupling,
    int step,
    amrex::Real time_s,
    amrex::Real dt_s)
{
    if (m_config.fixed_ionization_source_weight > 0.0
        && !m_config.debug_fixed_ionization_source) {
        amrex::Abort(
            "rrea.fixed_ionization_source_weight requires "
            "rrea.debug_fixed_ionization_source=1");
    }
    if (m_config.debug_fixed_ionization_source
        && m_config.fixed_ionization_source_weight > 0.0) {

        // Validation-only source: a deterministic event in the center of the
        // level-0 domain exercises the event accumulator and conductivity
        // feedback without pretending to be the final atmospheric RREA operator.
        auto const& geom = warpx.Geom(0);
        amrex::Real const r = amrex::Real(0.5) * (geom.ProbLo(0) + geom.ProbHi(0));
#if (AMREX_SPACEDIM >= 2)
        amrex::Real const z = amrex::Real(0.5) * (geom.ProbLo(1) + geom.ProbHi(1));
#else
        amrex::Real const z = amrex::Real(0.0);
#endif

        // Emit the validation event exactly once globally.  Every rank enters
        // this hook, so an unconditional deposit makes the source weight scale
        // with MPI size and invalidates layout/restart comparisons.  Elect the
        // rank that owns the center cell from the canonical level-0
        // BoxArray/DistributionMapping instead of assuming that the IO rank
        // owns this spatial location.
        auto const dx = geom.CellSizeArray();
        auto const prob_lo = geom.ProbLoArray();
        int const i = static_cast<int>(std::floor((r - prob_lo[0]) / dx[0]));
#if (AMREX_SPACEDIM >= 2)
        int const j = static_cast<int>(std::floor((z - prob_lo[1]) / dx[1]));
#else
        int const j = 0;
#endif
        amrex::IntVect const source_cell(AMREX_D_DECL(i, j, 0));
        auto const& box_array = warpx.boxArray(0);
        auto const& processor_map = warpx.DistributionMap(0).ProcessorMap();
        int owner_rank = -1;
        int const box_count = static_cast<int>(box_array.size());
        for (int box_index = 0; box_index < box_count; ++box_index) {
            if (box_array[box_index].contains(source_cell)) {
                owner_rank = processor_map[box_index];
                break;
            }
        }
        if (owner_rank < 0) {
            amrex::Abort(
                "RREA fixed ionization source center cell has no owning grid");
        }
        if (amrex::ParallelDescriptor::MyProc() != owner_rank) {
            return;
        }
        coupling.AccumulateIonizationEvent(
            0,
            r,
            z,
            m_config.fixed_ionization_source_weight,
            m_config.fixed_ionization_secondary_eV,
            m_config.fixed_ionization_loss_eV);
        coupling.RecordTransportIonization(
            m_config.fixed_ionization_source_weight,
            m_config.fixed_ionization_loss_eV,
            m_config.fixed_ionization_secondary_eV < m_config.low_energy_cutoff_eV,
            m_config.fixed_ionization_secondary_eV >= m_config.low_energy_cutoff_eV);
        return;
    }

    m_particle_interaction.Apply(
        warpx,
        coupling,
        coupling.InteractionTables(),
        step,
        time_s,
        dt_s);
}

}  // namespace rrea::warpx
