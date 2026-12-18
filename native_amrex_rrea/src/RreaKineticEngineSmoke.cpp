#include "RreaKineticStep.H"
#include "RreaSecondaryValidation.H"
#include "rrea/RreaInteractionTables.H"
#include "rrea/RreaGpuSmoke.H"
#include "rrea/RreaSmokeRequire.H"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <utility>
#include <vector>

namespace {
using namespace rrea;
using namespace rrea::warpx;
using namespace rrea::smoke;
struct TestId {
    long long* value;
    bool is_valid()const{return *value>0;}
    void make_invalid(){*value=-std::abs(*value);}
    operator long long()const{return *value;}
};
struct Particles {
    std::array<GpuVector<double>,8> a;
    GpuVector<long long> ids;
    explicit Particles(std::size_t n):ids(n){for(auto& v:a)v.resize(n);}
    ChargedSoAView view(){return {a[0].data(),a[1].data(),a[2].data(),a[3].data(),
        a[4].data(),a[5].data(),a[6].data(),a[7].data()};}
};
struct AdvanceLive {
    ChargedSoAView soa;long long* ids;int species;
    void operator()(KineticStep const& k,long i,
                                     TransportSideEffects& fx)const {
        if(species==2)k.Photon(fx,soa,i,TestId{ids+i},0);
        else k.Charged(fx,soa,i,TestId{ids+i},0,species==1);
    }
};
struct AdvanceNewborn {
    RreaSecondaryParticle* payload;int* survive;
    void operator()(KineticStep const& k,long i,
                                     TransportSideEffects& fx)const {
        survive[i]=k.AdvanceNewborn(payload[i],fx);
    }
};
std::array<std::size_t,13> processes{};
std::size_t total_groups=0,total_payloads=0,total_ops=0;
void CheckLog(KineticStep const& k,TransportSideEffects const& fx) {
    require(!fx.group_open,"unfinished kinetic transaction");
    for(auto const& group:fx.groups) {
        auto errors=ValidateKineticGroup(k,group);
        for(int j=0;j<4;++j)require(errors[j]==0,"group validation category "+std::to_string(j)+
            " process "+std::to_string(static_cast<int>(group.process)));
        ++processes[static_cast<int>(group.process)];
        total_payloads+=group.particles.size();total_ops+=group.ledger_entries.size();
    }
    total_groups+=fx.groups.size();
}
// What a replayed history must reproduce: a secondary's state, and a log's
// process sequence with every secondary it created.
void Append(std::vector<double>& out,RreaSecondaryParticle const& p) {
    out.insert(out.end(),{static_cast<double>(p.species),p.x_m,p.y_m,p.z_m,p.dir_x,p.dir_y,p.dir_z,
        p.weight,p.kinetic_or_photon_energy_eV,p.birth_elapsed_step_fraction,
        static_cast<double>(p.electron_counted)});
}
std::vector<double> Record(TransportSideEffects const& fx) {
    std::vector<double> record;
    for(auto const& g:fx.groups) {
        record.push_back(static_cast<double>(g.process));
        for(auto const& p:g.particles)Append(record,p);
    }
    return record;
}
void RequireSame(std::vector<double> const& actual,std::vector<double> const& expected) {
    require(actual.size()==expected.size(),"reordered history record length mismatch");
    for(std::size_t i=0;i<actual.size();++i)
        require_close_rel(actual[i],expected[i],1e-12,"reordered history record");
}
void Fill(Particles& p,KineticStep const& k,int species) {
    double const energies[]={1.1e3,6e4,5e5,5e6,5e7,5e8};
    for(std::size_t i=0;i<p.ids.size();++i) {
        auto const e=energies[i%6];double const sign=(i%2)?1:-1;
        double const dx=0.2,dy=0.3,dz=sign*std::sqrt(0.87);
        double const r=300.0,theta=0.35,z=(i%11==0)?sign*799.9:0.0;
        p.ids[i]=static_cast<long long>(10000+species*10000+i);
        p.a[0][i]=r;p.a[1][i]=z;
        p.a[6][i]=theta;p.a[2][i]=1.0+0.125*(i%5);
        double const gamma=1+e/rrea::me_c2_eV;
        double const magnitude=species==2?e:rrea::c_m_per_s*std::sqrt(gamma*gamma-1);
        p.a[3][i]=magnitude*dx;
        p.a[4][i]=magnitude*dy;
        p.a[5][i]=magnitude*dz;
    }
}
void CheckLives(KineticStep const& k) {
    constexpr int n=180;
    for(int species=0;species<3;++species) {
        Particles reference(n);Fill(reference,k,species);
        auto const original=reference;
        std::vector<std::vector<double>> expected;
        AdvanceLive cpu{reference.view(),reference.ids.data(),species};
        for(int i=0;i<n;++i) {
            TransportSideEffects fx(k.coupling.low_cutoff);cpu(k,i,fx);
            CheckLog(k,fx);expected.push_back(Record(fx));
            if(species==0 && original.a[3][i]*original.a[3][i]
                +original.a[4][i]*original.a[4][i]+original.a[5][i]*original.a[5][i]
                > std::pow(rrea::RreaElectronProperVelocityFromKineticEv(1e6),2))
                require(reference.a[7][i]==1,"energetic live electron lost first-passage flag");
        }
        // A second execution in reverse order verifies that the order the
        // transport threads take the histories in does not feed back into the
        // counter-keyed random stream.
        auto repeated=original;AdvanceLive repeat{repeated.view(),repeated.ids.data(),species};
        for(int i=n-1;i>=0;--i){TransportSideEffects fx(k.coupling.low_cutoff);repeat(k,i,fx);
            RequireSame(Record(fx),expected[i]);}
        require(repeated.ids==reference.ids,"reordered history identity mismatch");
        for(std::size_t a=0;a<repeated.a.size();++a)for(int i=0;i<n;++i)
            require_close_rel(repeated.a[a][i],reference.a[a][i],1e-12,"reordered history state");
    }
}
void CheckNewborns(KineticStep const& k) {
    constexpr int n=120;
    GpuVector<RreaSecondaryParticle> reference(n);
    GpuVector<int> alive(n);
    for(int i=0;i<n;++i){auto& p=reference[i];
        p.species=static_cast<RreaSecondarySpecies>(i%3);p.root_species=p.species;
        p.x_m=250;p.y_m=50;p.z_m=(i%13==0)?799.99:-1;
        p.weight=1.125;p.kinetic_or_photon_energy_eV=(i%5==0)?6e4:5e6;
        p.dir_x=0;p.dir_y=0;p.dir_z=1;
        p.birth_elapsed_step_fraction=0.25*(i%5);
        p.root_rng_particle_id=100000+i;p.transient_lineage=2+i;
    }
    auto const original=reference;
    std::vector<std::vector<double>> expected;
    AdvanceNewborn cpu{reference.data(),alive.data()};
    for(int i=0;i<n;++i){TransportSideEffects fx(k.coupling.low_cutoff);cpu(k,i,fx);
        CheckLog(k,fx);expected.push_back(Record(fx));}
    auto repeated=original;GpuVector<int> repeat_alive(n);
    AdvanceNewborn repeat{repeated.data(),repeat_alive.data()};
    for(int i=n-1;i>=0;--i){TransportSideEffects fx(k.coupling.low_cutoff);repeat(k,i,fx);
        RequireSame(Record(fx),expected[i]);
        std::vector<double> a,b;Append(a,repeated[i]);Append(b,reference[i]);RequireSame(a,b);}
    require(repeat_alive==alive,"reordered newborn survivor mismatch");
    std::vector<RreaSecondaryParticle> survivors;
    for (int i = 0; i < n; ++i) {
        if (alive[i]) {
            if(original[i].species==RreaSecondarySpecies::Electron
                && original[i].kinetic_or_photon_energy_eV>=1e6)
                require(reference[i].electron_counted,"energetic newborn lost first-passage flag");
            require(KineticFinalSurvivorValid(k, reference[i]),
                    "valid newborn rejected at final insertion");
            survivors.push_back(reference[i]);
        }
    }
    require(!survivors.empty(), "newborn fixture produced no final survivors");
    auto invalid = survivors.front();
    invalid.weight = std::numeric_limits<amrex::Real>::quiet_NaN();
    require(!KineticFinalSurvivorValid(k, invalid), "NaN survivor weight accepted");
    invalid = survivors.front();
    invalid.z_m = k.geom.ProbHi(1);
    require(!KineticFinalSurvivorValid(k, invalid), "half-open upper boundary accepted");
}
// Physical pins of the one charged history, independent of the random draws.
std::array<std::size_t,13> Processes(TransportSideEffects const& fx) {
    std::array<std::size_t,13> n{};
    for(auto const& g:fx.groups)++n[static_cast<int>(g.process)];
    return n;
}
struct LiveAndNewborn {TransportSideEffects live,newborn;};
// The same state advanced as a live parent and as a birth-fraction-0 newborn.
LiveAndNewborn RunBoth(KineticStep const& k,RreaSecondarySpecies species,double r,double theta,
                       double z,double kinetic_eV,double dx,double dy,double dz) {
    double const gamma=1+kinetic_eV/rrea::me_c2_eV;
    double const u=rrea::c_m_per_s*std::sqrt(gamma*gamma-1)/std::sqrt(dx*dx+dy*dy+dz*dz);
    Particles live(1);
    live.ids[0]=7;live.a[2][0]=1.0;live.a[0][0]=r;live.a[1][0]=z;live.a[6][0]=theta;
    live.a[3][0]=u*dx;live.a[4][0]=u*dy;live.a[5][0]=u*dz;
    LiveAndNewborn out{TransportSideEffects(k.coupling.low_cutoff),
                       TransportSideEffects(k.coupling.low_cutoff)};
    k.Charged(out.live,live.view(),0,TestId{live.ids.data()},0,
              species==RreaSecondarySpecies::Positron);
    RreaSecondaryParticle p;
    p.species=p.root_species=species;p.weight=1.0;
    p.x_m=r*std::cos(theta);p.y_m=r*std::sin(theta);p.z_m=z;
    p.dir_x=u*dx;p.dir_y=u*dy;p.dir_z=u*dz;
    p.kinetic_or_photon_energy_eV=RreaKineticEnergyEvFromProperVelocity(p.dir_x,p.dir_y,p.dir_z);
    p.birth_elapsed_step_fraction=0;p.root_rng_particle_id=7;p.transient_lineage=1;
    k.AdvanceNewborn(p,out.newborn);
    CheckLog(k,out.live);CheckLog(k,out.newborn);
    return out;
}
// <cos theta> to the initial direction of electrons after one step of
// `collisions` elastic mean free paths, batching at most `cap` of them per
// substep.  The drag/impulse driver is opened up so the GS cap alone sets the
// substep.
double MeanCosAfterOneStep(KineticStep k,int n,double kinetic_eV,double collisions,double cap,
                           std::uint64_t& substeps) {
    double const gamma=1+kinetic_eV/rrea::me_c2_eV;
    double const u=rrea::c_m_per_s*std::sqrt(gamma*gamma-1);
    k.m_config.transport_max_gs_collisions_per_substep=cap;
    k.m_config.transport_max_field_impulse_fraction=1.0;
    k.dt_s=collisions*k.tables.ElasticMeanFreePath(false,kinetic_eV,1.0)/(u/gamma);
    Particles p(n);
    double sum=0;int alive=0;
    substeps=0;
    for(int i=0;i<n;++i) {
        p.ids[i]=500000+i;p.a[2][i]=1.0;p.a[0][i]=250;
        p.a[5][i]=u;
        TransportSideEffects fx(k.coupling.low_cutoff);
        k.Charged(fx,p.view(),i,TestId{p.ids.data()+i},0,false);
        substeps=std::max<std::uint64_t>(substeps,fx.tally.max_transport_subcycles);
        if(p.ids[i]>0) {
            sum+=p.a[5][i]/std::sqrt(p.a[3][i]*p.a[3][i]+p.a[4][i]*p.a[4][i]+p.a[5][i]*p.a[5][i]);
            ++alive;
        }
    }
    require(alive>n*9/10,"the GS cap pin lost its electrons");
    return sum/alive;
}
void CheckHistoryPins(KineticStep k) {
    // Elastic scattering is a continuous process: the deflection over a fixed
    // path must not depend on how many collisions one substep batches.  The
    // electron slows over this path, so scattering each substep at its
    // post-drag energy made -ln<cos theta> 18% larger in one substep (0.452)
    // than in eight (0.382); at each leg's midpoint energy they agree to 1%
    // (0.370 and 0.371, sampling error 0.7%).
    std::uint64_t fine_substeps=0,coarse_substeps=0;
    double const fine=MeanCosAfterOneStep(k,40000,1e5,120,16,fine_substeps);
    double const coarse=MeanCosAfterOneStep(k,40000,1e5,120,128,coarse_substeps);
    std::cout<<"GS cap invariance, 100 keV: <cos> = "<<fine<<" in "<<fine_substeps
             <<" substeps vs "<<coarse<<" in "<<coarse_substeps<<"\n";
    require(fine_substeps>=4*coarse_substeps && fine>0 && fine<0.95
            && std::abs(std::log(coarse)/std::log(fine)-1)<0.03,
            "elastic deflection depends on the GS collision cap");
    // The two branches of apply_gs_elastic_scatter are one process: five
    // collisions per substep are drawn one at a time from ElasticCollisionLaw,
    // sixteen come from the Geant4 angle table.  With 640k electrons
    // -ln<cos theta> is 1.2% larger for the single collisions (the table sits
    // 1.0% under the law's chain at n = 16; sampler smoke); 160k resolve it to
    // 0.55%.  At 1 MeV the Mott ratio lowers the deflection by 7%: with the
    // thinning removed the ratio below measures 1.095.
    std::uint64_t few_substeps=0,table_substeps=0;
    double const few=MeanCosAfterOneStep(k,160000,1e6,240,5,few_substeps);
    double const table=MeanCosAfterOneStep(k,160000,1e6,240,16,table_substeps);
    std::cout<<"GS branch agreement, 1 MeV: <cos> = "<<few<<" in "<<few_substeps
             <<" substeps (single collisions) vs "<<table<<" in "<<table_substeps
             <<" (table), -ln ratio "<<std::log(few)/std::log(table)<<"\n";
    require(few_substeps>=2*table_substeps && table>0 && table<0.995
            && std::abs(std::log(few)/std::log(table)-1)<0.045,
            "single-collision and table elastic scattering disagree");
    // Origin changes neither the physics nor the numerics: the same 5 MeV state
    // is sized to the same substep count (optical-depth, GS and impulse
    // drivers alike) as a live parent and as a newborn owed the whole step.
    for(auto species:{RreaSecondarySpecies::Electron,RreaSecondarySpecies::Positron}) {
        auto const bulk=RunBoth(k,species,250,0.35,0,5e6,0.2,0.3,std::sqrt(0.87));
        require(bulk.live.tally.max_transport_subcycles>1
                && bulk.live.tally.max_transport_subcycles
                    ==bulk.newborn.tally.max_transport_subcycles,
                "live and newborn histories in one state must take the same substeps");
    }
    // Tracked cutoff 10 keV, T_cut 50 keV (Moller needs K > 100 keV), photon
    // cutoff 60 keV (brems needs K > 60 keV): no discrete channel is open.  A
    // 50.2 keV electron 0.5 mm below z_hi moving +z reaches the face on its
    // first microchord having lost ~0.4 keV, so it leaves below T_cut in a
    // weak field -- a state the demotion gate would thermalize.  An observed
    // exit outranks that end-state policy: live or newborn, it escapes.
    k.coupling.low_cutoff=1e4;k.coupling.moller_cutoff=5e4;k.coupling.photon_cutoff=6e4;
    auto const face=RunBoth(k,RreaSecondarySpecies::Electron,250,0,k.geom.ProbHi(1)-5e-4,
                            5.02e4,0,0,1);
    for(auto const* fx:{&face.live,&face.newborn}) {
        auto const n=Processes(*fx);
        require(n[static_cast<int>(RreaSecondaryProcess::ParticleEscape)]==1
                && n[static_cast<int>(RreaSecondaryProcess::LowEnergyDemotion)]==0,
                "an electron leaving on its first microchord must escape, not demote");
        for(auto const& g:fx->groups)
            if(g.process==RreaSecondaryProcess::ParticleEscape)
                require(g.conservation.parent_energy_before_eV<k.coupling.moller_cutoff,
                        "the face pin must end in a demotable state to test the ordering");
    }
    // A C&D plane sees the physical energy K0 + qE dz, not the split energy
    // that carries the whole leading half-kick (24 keV on a 5% impulse
    // substep here): in near-vacuum an electron leaving z = -2 m at 0.985 MeV
    // in 10 kV/m crosses z = -1, 0, 1 m at 0.995, 1.005 and 1.015 MeV.
    k.coupling.density.scalar_ratio=1e-6;
    auto const cd=RunBoth(k,RreaSecondarySpecies::Electron,250,0,-2,0.985e6,0,0,1);
    for(auto const* fx:{&cd.live,&cd.newborn}) {
        auto const& c=fx->cd_electron_plane_crossings;
        require(c.size()==3 && !c[0].at_least_one_mev && c[1].at_least_one_mev
                && c[2].at_least_one_mev,
                "C&D plane crossing must carry the physical energy on the kicked chord");
    }
    // Opposing 10 kV/m removes 200 eV in 2 cm. The rest thermalizes
    // there, including for a newborn with the same transport budget.
    for(auto species:{RreaSecondarySpecies::Electron,RreaSecondarySpecies::Positron}) {
        bool const pos=species==RreaSecondarySpecies::Positron;
        auto const kick=RunBoth(k,species,250,0,0,1.02e4,0,0,pos?1:-1);
        for(auto const* fx:{&kick.live,&kick.newborn}) {
            double z_stop=NAN;
            for(auto const& g:fx->groups) {
                if(g.process!=(pos?RreaSecondaryProcess::PositronAnnihilation
                                  :RreaSecondaryProcess::LowEnergyDemotion)) continue;
                require_close(g.conservation.parent_energy_before_eV,1e4,"stop energy");
                z_stop=g.material_sources.front().z_m;
            }
            require_close_rel(std::abs(z_stop),0.02,1e-3,"field-limited range");
        }
    }
    // A drag stop inside a chord books the physical energy, not the split one:
    // in the uniform field all that is deposited is K0 + 1e4 eV/m (z_stop - z0),
    // and the mesh ops (the fluid source itself) carry it, less soft brems, as
    // deposit / W_air ion pairs: drag pairs plus the demoted electron's cascade.
    k.coupling.density.scalar_ratio=0.02;
    auto const drag=RunBoth(k,RreaSecondarySpecies::Electron,250,0,0,2e4,0,0,1);
    for(auto const* fx:{&drag.live,&drag.newborn}) {
        double z_stop=NAN,pairs=0;
        for(auto const& g:fx->groups)for(auto const& op:g.ledger_entries) {
            if(op.kind==RreaLedgerOpKind::AccumulateLowEnergyElectron)z_stop=op.a[1];
            if(op.kind==RreaLedgerOpKind::AccumulateIonizationEvent)pairs+=op.a[2];
        }
        require_close_rel(pairs*k.tables.WAirEvPerIonPair()+fx->tally.photon_continuous_soft_brems_energy_eV,
                          2e4+1e4*z_stop,1e-9,"an interior drag stop puts K0 plus the work to the stop into mesh ion pairs");
    }
    // A subcutoff photon (30 keV < 60 keV) thermalizes in place and closes the
    // photon energy ledger via photon_local_deposit_energy_eV.
    {
        double const E = 3.0e4, w = 2.5;
        Particles live(1);
        live.ids[0]=9; live.a[0][0]=250; live.a[1][0]=0; live.a[2][0]=w;
        live.a[3][0]=0; live.a[4][0]=0; live.a[5][0]=E; live.a[6][0]=0;
        TransportSideEffects fx_live(k.coupling.low_cutoff), fx_new(k.coupling.low_cutoff);
        k.Photon(fx_live, live.view(), 0, TestId{live.ids.data()}, 0);
        RreaSecondaryParticle p;
        p.species=p.root_species=RreaSecondarySpecies::Photon;
        p.x_m=250; p.dir_z=1; p.weight=w; p.kinetic_or_photon_energy_eV=E;
        p.birth_elapsed_step_fraction=0; p.root_rng_particle_id=9; p.transient_lineage=1;
        k.AdvanceNewborn(p, fx_new);
        for (auto const* fx : {&fx_live, &fx_new}) {
            CheckLog(k, *fx);
            require_close_rel(fx->tally.photon_local_deposit_energy_eV, w * E, 1e-12,
                              "subcutoff photon local deposit ledger");
            require_close_rel(fx->tally.transport_ionization_weight * k.tables.WAirEvPerIonPair(),
                              w * E, 1e-12, "subcutoff photon neutral pairs w E / W_air");
        }
    }
}

// A near-tip brems draw used to spend the rest of the leading half-kick
// before reaching the event, creating 4591 eV despite group-level closure.
void CheckBremsWork(KineticStep k, MaxwellTMRZ ambient) {
    k.coupling.field.ambient=std::as_const(ambient).view();
    k.coupling.low_cutoff=1e3;
    k.coupling.density.scalar_ratio=0.25;
    for(double field:{0.,125000.}) for(double dt:{2.5e-9,6.25e-10}) {
        std::fill(ambient.ez.begin(),ambient.ez.end(),-field);
        k.dt_s=dt;
        Particles p(1);
        p.ids[0]=16967543;
        p.a[0][0]=250; p.a[2][0]=1;
        p.a[5][0]=RreaElectronProperVelocityFromKineticEv(1e6);
        TransportSideEffects fx(k.coupling.low_cutoff);
        k.Charged(fx,p.view(),0,TestId{p.ids.data()},0,false);
        CheckLog(k,fx);
        auto const& t=fx.tally;
        require(t.electron_brems_photon_count==1 && !t.hard_moller_event_count,
                "expected a single brems event");
        double z_stop=NAN;
        for(auto const& g:fx.groups) for(auto const& op:g.ledger_entries)
            if(op.kind==RreaLedgerOpKind::AccumulateLowEnergyElectron) z_stop=op.a[1];
        require_close_rel(t.total_brems_photon_energy_eV + t.transport_energy_loss_eV
                          + t.photon_continuous_soft_brems_energy_eV,
                          1e6+field*z_stop,1e-10,"brems energy exceeds work to stop");
    }
}
}
int main(int argc,char** argv) {
    rrea::smoke::GpuSession session;
    if(argc!=2){
        std::cerr << "usage: rrea_kinetic_engine_smoke <transport_physics.json>\n";
        return 2;
    }
    try {
        rrea::RreaInteractionTables tables;tables.Load(argv[1]);
        rrea::MaxwellTMRZ field;field.nr=8;field.nz=16;field.dr=100;field.dz=100;field.z_lo=-800;field.resize();
        auto ambient=field;std::fill(ambient.ez.begin(),ambient.ez.end(),-1e4);
        KineticStep k;k.tables=tables.View();k.step=42;k.dt_s=1e-7;k.time_s=4.2e-6;
        k.geom={{0,-800},{800,800}};k.m_config.max_subcycles=4096;
        k.coupling.seed=918273;k.coupling.low_cutoff=5e4;
        k.coupling.electron_creation_enabled=true;
        k.coupling.moller_cutoff=5e4;k.coupling.photon_cutoff=5e4;
        k.coupling.field.field=std::as_const(field).view();
        k.coupling.field.ambient=std::as_const(ambient).view();
        k.coupling.field.prob_lo_z=-800;k.coupling.field.hi[0]=7;k.coupling.field.hi[1]=15;
        rrea::GpuVector<double> planes{-1,0,1};k.coupling.planes={planes.data(),planes.size()};k.coupling.planes_enabled=true;
        CheckLives(k);CheckNewborns(k);CheckHistoryPins(k);CheckBremsWork(k,ambient);
        require(total_groups>0 && total_payloads>0 && total_ops>0,"transport test produced no transactions");
        std::cout<<"kinetic histories: 540 live + 120 newborn; groups="<<total_groups
                 <<" payloads="<<total_payloads<<" operations="<<total_ops
                 <<"\nhistory pins passed (substep parity, exit before demotion)\nprocess counts:";
        for(std::size_t i=0;i<processes.size();++i)std::cout<<' '<<i<<':'<<processes[i];
        std::cout<<"\nhistory reordering and group validation passed\n";
        return 0;
    }catch(std::exception const& e){std::cerr<<"kinetic smoke: "<<e.what()<<'\n';return 1;}
}
