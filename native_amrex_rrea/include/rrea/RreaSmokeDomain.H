#ifndef RREA_SMOKE_DOMAIN_H
#define RREA_SMOKE_DOMAIN_H

// The AMReX smokes' RZ test domain: cells [0, n) in r and z spanning the
// physical box [0, r_max] x [0, z_max].

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MFIter.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>

#include <stdexcept>

namespace rrea::smoke {

struct TestDomain {
    amrex::Geometry geom;
    amrex::BoxArray ba;
    amrex::DistributionMapping dm;
};

inline amrex::Geometry MakeRzGeometry(
    int nr, int nz, double r_max_m, double z_max_m)
{
    amrex::IntVect const lo(0);
    amrex::IntVect hi(0);
    hi[0] = nr - 1;
    hi[1] = nz - 1;
    amrex::RealBox real_box;
    real_box.setLo(0, 0.0);
    real_box.setHi(0, r_max_m);
    real_box.setLo(1, 0.0);
    real_box.setHi(1, z_max_m);
    amrex::Vector<int> periodic(AMREX_SPACEDIM, 0);
    return amrex::Geometry(amrex::Box(lo, hi), &real_box, 0, periodic.data());
}

// max_box <= 0 keeps the domain as one box.
inline TestDomain MakeRzDomain(
    int nr, int nz, double r_max_m, double z_max_m, int max_box = 8)
{
    auto const geom = MakeRzGeometry(nr, nz, r_max_m, z_max_m);
    amrex::BoxArray ba(geom.Domain());
    if (max_box > 0) {
        ba.maxSize(max_box);
    }
    return {geom, ba, amrex::DistributionMapping(ba)};
}

// Sets component 0 of valid cell (i, j) on the rank that owns it.
inline void SetCell(amrex::MultiFab& field, int i, int j, double value)
{
    amrex::IntVect const iv(AMREX_D_DECL(i, j, 0));
    for (amrex::MFIter mfi(field); mfi.isValid(); ++mfi) {
        if (mfi.validbox().contains(iv)) {
            field[mfi](iv, 0) = value;
        }
    }
}

// Component 0 of valid cell (i, j), from its one owner to every rank.
inline double CellValue(amrex::MultiFab const& field, int i, int j)
{
    amrex::IntVect const iv(AMREX_D_DECL(i, j, 0));
    double owned[2] = {0.0, 0.0};
    for (amrex::MFIter mfi(field); mfi.isValid(); ++mfi) {
        if (mfi.validbox().contains(iv)) {
            owned[0] += static_cast<double>(field[mfi](iv, 0));
            owned[1] += 1.0;
        }
    }
    amrex::ParallelDescriptor::ReduceRealSum(owned, 2);
    if (owned[1] != 1.0) {
        throw std::runtime_error("cell sample did not have exactly one owner");
    }
    return owned[0];
}

} // namespace rrea::smoke

#endif // RREA_SMOKE_DOMAIN_H
