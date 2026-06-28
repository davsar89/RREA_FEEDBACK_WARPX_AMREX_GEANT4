#ifndef GOURBIN_CONDUCTIVITY_POISSON_SOLVER_H
#define GOURBIN_CONDUCTIVITY_POISSON_SOLVER_H

#include <AMReX_Array.H>
#include <AMReX_BCRec.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Vector.H>

#include <memory>

namespace gourbin {

struct ConductivityPoissonConfig {
    double dt_s = 0.0;
    double relative_tolerance = 1.0e-10;
    double absolute_tolerance = 1.0e-12;
    int max_mg_iterations = 200;
    int verbose = 0;
};

struct ConductivityPoissonState {
    amrex::Vector<amrex::Geometry> geoms;
    amrex::Vector<amrex::BoxArray> box_arrays;
    amrex::Vector<amrex::DistributionMapping> distribution_maps;
    amrex::Vector<amrex::MultiFab*> phi;
    amrex::Vector<amrex::MultiFab const*> rho_c_per_m3;
    amrex::Vector<amrex::MultiFab const*> div_j_pic_c_per_m3_s;
    amrex::Vector<amrex::MultiFab const*> rho_external_c_per_m3;
    amrex::Vector<amrex::MultiFab const*> sigma_s_per_m;
    amrex::Vector<amrex::MultiFab const*> phi_boundary;
    amrex::Vector<amrex::MultiFab*> efield_x;
    amrex::Vector<amrex::MultiFab*> efield_z;
};

class ConductivityPoissonSolver {
public:
    static void Solve(
        ConductivityPoissonState const& state,
        ConductivityPoissonConfig const& config);

    static void ComputeBeta(
        amrex::MultiFab& beta,
        amrex::MultiFab const& sigma,
        double dt_s);

    static void BuildRhs(
        amrex::MultiFab& rhs,
        amrex::MultiFab const& rho_c_per_m3,
        amrex::MultiFab const* div_j_pic_c_per_m3_s,
        amrex::MultiFab const* rho_external_c_per_m3,
        double dt_s);

    static void ComputeElectricFieldFromPhi(
        amrex::MultiFab& ex,
        amrex::MultiFab& ez,
        amrex::MultiFab const& phi,
        amrex::Geometry const& geom);

private:
    static amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM>
    MakeFaceBeta(
        amrex::MultiFab const& cell_beta,
        amrex::Geometry const& geom);
};

}  // namespace gourbin

#endif
