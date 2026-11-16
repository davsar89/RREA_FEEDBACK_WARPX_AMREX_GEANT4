#ifndef RREA_POPULATION_PARTICLES_H
#define RREA_POPULATION_PARTICLES_H
#include "RreaParticleSweep.H"
#include "RreaPopulationRecord.H"
#include "RreaRng.H"
namespace rrea::warpx {
struct PopulationLiveRecord {
    rrea::RreaGlobalCicParticle particle;
    std::uint64_t* idcpu=nullptr;
    amrex::ParticleReal* weight=nullptr;
    amrex::Real energy=0;
};
struct BuildPopulationLiveRecord {
    PopulationRecordBuilder record;
    RREA_HOST_DEVICE bool operator()(RreaLiveParticle const& p,PopulationLiveRecord& out) const noexcept {
        out.particle=record(p.r,p.z,p.ux,p.uy,p.uz,p.theta,p.weight,false,0,p.idcpu);
        out.idcpu=&p.idcpu;out.weight=&p.weight;
        out.energy=record.photon?p.PhotonEnergyEv():p.KineticEnergyEv();
        return true;
    }
};
struct PopulationSplitRecord {
    amrex::ParticleReal x=0,y=0,z=0,ux=0,uy=0,uz=0,weight=0;
    bool electron_counted=false;
};
struct SplitPopulationParticle {
    double minimum_weight=0;
    RREA_HOST_DEVICE bool operator()(RreaLiveParticle const& p,PopulationSplitRecord& out) const noexcept {
        auto const split=RreaAdaptiveResampleSplitOutcome(p.weight,minimum_weight);
        if(!split.split)return false;
        auto const w=static_cast<amrex::ParticleReal>(split.child_weight);
        p.weight=w;
        out={p.r*std::cos(p.theta),p.r*std::sin(p.theta),p.z,p.ux,p.uy,p.uz,w,p.electron_counted};
        return true;
    }
};
} // namespace rrea::warpx
#endif
