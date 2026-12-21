#ifndef RREA_GPU_SMOKE_H
#define RREA_GPU_SMOKE_H

// Test-only runtime ownership: the same primitive smokes compile without
// AMReX on a CPU, or launch real kernels in the CUDA CMake build. Managed
// allocations must die before the AMReX arenas; no fake CUDA executor is used.
#include "rrea/RreaGpu.H"
#if defined(RREA_USE_CUDA) || defined(RREA_AMREX_FIELD_SOLVER)
#  include <AMReX.H>
#  include <AMReX_ParmParse.H>
#  include <AMReX_Print.H>
#  include <exception>
#  include <functional>
#endif

namespace rrea::smoke {

#if defined(RREA_USE_CUDA) || defined(RREA_AMREX_FIELD_SOLVER)
inline void InitializeAmrexSmoke(int& argc, char**& argv)
{
    amrex::Initialize(argc, argv, std::function<void()>([] {
#ifdef RREA_USE_CUDA
        amrex::ParmParse pp("amrex");
        if (!pp.contains("the_arena_is_managed")) {
            pp.add("the_arena_is_managed", 1);
        }
        // AMReX reserves 3/4 of the card by default; tests need a few MiB.
        if (!pp.contains("the_arena_init_size")) {
            pp.add("the_arena_init_size", 0);
        }
#endif
    }));
}

// An AMReX smoke's main: initialize, run the cases, report "<name> passed"
// or every failing rank's "<name> failed: <what>", finalize, and return 0 or 1.
template <class Cases>
int RunAmrexSmoke(int argc, char** argv, char const* name, Cases&& cases)
{
    InitializeAmrexSmoke(argc, argv);
    int result = 0;
    try {
        cases();
        amrex::Print() << name << " passed\n";
    } catch (std::exception const& error) {
        result = 1;
        amrex::AllPrint() << name << " failed: " << error.what() << "\n";
    }
    amrex::Finalize();
    return result;
}
#endif

class GpuSession {
#if defined(RREA_USE_CUDA) || defined(RREA_AMREX_FIELD_SOLVER)
    bool owns_runtime_ = false;
#endif
public:
    GpuSession()
    {
#if defined(RREA_USE_CUDA) || defined(RREA_AMREX_FIELD_SOLVER)
        if (amrex::Initialized()) { return; }
        // Table smokes have their own positional JSON argument. Do not feed
        // that document to AMReX's input-deck parser or modify caller argv.
        int argc = 1;
        char name[] = "rrea_gpu_smoke";
        char* arguments[] = {name, nullptr};
        char** argv = arguments;
        InitializeAmrexSmoke(argc, argv);
        owns_runtime_ = true;
#endif
    }
    ~GpuSession()
    {
#if defined(RREA_USE_CUDA) || defined(RREA_AMREX_FIELD_SOLVER)
        if (owns_runtime_) {
            GpuSynchronize();
            amrex::Finalize();
        }
#endif
    }
    GpuSession(GpuSession const&) = delete;
    GpuSession& operator=(GpuSession const&) = delete;
};

} // namespace rrea::smoke
#endif
