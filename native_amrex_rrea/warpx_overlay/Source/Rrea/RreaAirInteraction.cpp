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
    m_particle_interaction.Apply(
        warpx,
        coupling,
        coupling.InteractionTables(),
        step,
        time_s,
        dt_s);
}

}  // namespace rrea::warpx
