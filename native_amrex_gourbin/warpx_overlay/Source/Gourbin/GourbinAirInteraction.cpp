#include "GourbinAirInteraction.H"

#include "GourbinWarpXCoupling.H"

#include "WarpX.H"

#include <AMReX.H>
#include <AMReX_ParmParse.H>

namespace gourbin::warpx {

GourbinAirInteraction::GourbinAirInteraction(GourbinAirInteractionConfig config)
    : m_config(config)
    , m_particle_interaction(config.particle_interaction)
{}

void GourbinAirInteraction::Apply(
    WarpX& warpx,
    GourbinWarpXCoupling& coupling,
    int step,
    amrex::Real time_s,
    amrex::Real dt_s)
{
    if (m_config.fixed_ionization_source_weight > 0.0
        && !m_config.debug_fixed_ionization_source) {
        amrex::Abort(
            "gourbin.fixed_ionization_source_weight requires "
            "gourbin.debug_fixed_ionization_source=1");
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

}  // namespace gourbin::warpx
