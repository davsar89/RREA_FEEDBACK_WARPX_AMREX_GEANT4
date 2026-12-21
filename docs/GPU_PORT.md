# Experimental hybrid CUDA execution

**Olivia GH200 operation:** see [OLIVIA_GPU.md](OLIVIA_GPU.md) for the
one-to-four-GPU MPI launcher, configuration, accounting and transfers.

A CUDA build runs the custom Maxwell solver and the fluid/field coupling on
the device. The energetic electron, positron and photon transport, the
secondary transaction and population control always run on the host transport
threads; there is no device kinetic path and no backend switch.

**Record the configuration actually measured.** The CUDA build defaults the
fluid and Maxwell switches to the device. Laptop measurements in the journal
describe their stated configurations, not GH200 performance. `gpu_fluid=0`
does not make every fluid operation host code: the face solver still uses the
compiled AMReX backend.

## Validation and performance

The architecture guide owns current timing tables, validation limits, the
retained GH200 configuration and the record of the removed GPU kinetic backend
(section "Execution backend and measured GPU scaling"); `JOURNAL.md` records
the retained and rejected rounds.

Profile the actual workload with Nsight or AMReX. Arena allocation counts are
not CUDA API-call counts, and synchronization waits overlap device work.
Set `tiny_profiler.print_threshold=0` when inspecting call counts: omitted
regions may have been folded into `Other`, rather than never executed.

## Execution scope

| Component | Where it runs in a CUDA build |
| --- | --- |
| Custom RZ Maxwell solver | Device: field updates, absorbing boundaries, energy/Joule/Poynting reductions |
| Low-energy carrier transport | Device: drift/diffusion fluxes, positivity limiting, density updates, stability and finite-state checks |
| Electron fluid closure | Device: immutable numerical table view and shared interpolation |
| Main field/fluid coupling | Device: current assembly, field handoff, time averaging, continuity and Gauss reductions |
| Initialization | Compact host-evaluated axial/radial profiles, device mesh fill |
| Event accumulator | Device fold from scratch arrays into mesh; event scatter is host work |
| Energetic electrons, positrons and photons | Host: histories, newborn transport, validation and ordered replay on the transport threads |
| Population control | Host: CIC support plans, weight/ID commit, refill and MPI routing |
| Checkpoints, file output and diagnostics | Host consumers with explicit synchronization |

The existing reaction/conductivity AMReX kernels remain in use.

## Memory and ownership

`RreaGpu.H` gives the field/fluid primitives a CPU path and a CUDA path.
CUDA field/current/closure buffers use managed allocations with pointer-only
kernel views. Host owning C++ vectors, strings, maps and configuration objects are not
passed to device kernels. AMReX `ParallelFor` and reductions operate on the
mesh; the custom Maxwell solver uses the same equations in both builds.

**Every production CUDA invocation must set this before AMReX initialization:**

```text
amrex.the_arena_is_managed=1
amrex.the_arena_init_size=0
```

The host kinetic transport, transaction, diagnostic, particle and mesh
consumers dereference the shared arrays, so device-only allocation is unsafe.
A startup guard rejects it rather than assuming that a CPU can dereference a
device pointer. Component tests initialize their test arenas accordingly.

GPU work is joined before host consumers, host MPI collectives, checkpoint I/O,
and disposal of temporary arrays. The coupling singleton is released before
AMReX destroys its memory arenas. These are explicit correctness boundaries,
not a promise of overlapping CPU/GPU computation.

The full-domain Maxwell arrays and current collective are still replicated
across MPI ranks. The host field gather, source replay, particle insertion,
diagnostics and I/O move shared pages between device and host.

## Runtime controls

| Parameter | Meaning |
| --- | --- |
| `rrea.gpu_maxwell` | 0/1: run the field solver on the device (default 1). |
| `rrea.gpu_fluid` | 0/1: run the field/fluid advance on the device (default 1). |

Both are owned by `RreaGpu.H` and ignored by a CPU build. The production
driver accepts them as separate `--extra-warpx-arg key=value` tokens;
`rrea_run_support.py` owns the allowlist. The driver's
`--transport-omp-threads` sets the host kinetic thread count.

## Build on a CUDA development machine

Use a Git checkout with its upstream gitlinks (`git submodule update --init`):
a source ZIP lacks the AMReX and WarpX sources, and the `.gitmodules` branch
names are not commit pins. Other source trees can be passed to the builder:

```bash
WARPX_SOURCE=/absolute/path/to/WarpX-26.06 \
AMREX_SOURCE=/absolute/path/to/AMReX-26.06 \
CUDA_ARCH=90 JOBS=4 \
bash scripts/build_rrea_cuda.sh
```

`90` is the GH200 target; use the actual architecture for another GPU. The
script needs a CUDA toolkit with a compatible host compiler, CMake, zlib and
host OpenMP; it installs nothing, fetches nothing and submits no job. It
builds the pinned WarpX checkout with the real overlay in double precision,
without fast math or IPO, into `tmp/rrea_cuda/` (`MPI=OFF` by default), runs
the RREA CTest cases serially except the four-rank fixtures; any failed case
fails the script. WarpX keeps AMReX's host OpenMP off in a CUDA build, so
`RREA_CUDA_HOST_OMP=ON` is what threads the host kinetic transport; it does
not change AMReX's GPU launch policy. Cluster submission is in `OLIVIA_GPU.md`.

## First execution and validation

The native test wrapper supplies the managed-memory arguments; a manually
written WarpX command must append them. Start from the tested short-capture
command in `OLIVIA_GPU.md`, which also owns GPU assignment and checkpoint
transfer, then set duration, mesh and seeds through the production driver.

Before interpreting CUDA results, run the complete native CUDA suite: the real
WarpX transport and continuity fixtures, and `rrea_gpu_primitives_smoke` with
the Maxwell, fluid and advance smokes, which launch real device kernels.
Compare a CPU and a CUDA build through physical observables and their
statistical spread, never trajectory identity: device reduction order changes
field round-off, sorting can change newborn IDs and therefore RNG realizations,
and one short trajectory validates neither rare-event rates nor accuracy.
Inspect charge/current closure, the field-energy ledger, carrier positivity,
causal propagation, population and energy spectra, avalanche statistics,
secondary birth timing and mesh/timestep convergence, with several seeds, and
exercise checkpoint/restart in both directions before continuing a run across
builds.

## Source map

| File or family | Role |
| --- | --- |
| `include/rrea/RreaGpu.H` | Device/host launch helpers, managed vectors, module switches, managed-memory guard |
| `include/rrea/RreaGpuSmoke.H` | Test-only AMReX/CUDA session for the native smokes |
| `include/rrea/RreaMaxwellTMRZ.H`, `RreaMaxwellTMRZRecord.H` | Custom RZ Maxwell solver and its reductions |
| `src/LowEnergyFluidState.cpp`, `LowEnergyFluidFaceTransport.cpp` | Low-energy carrier state and face transport |
| `src/RreaAmrexAdvance.cpp`, `RreaFieldInitializer.cpp`, `RreaEventAccumulator.cpp` | Field/fluid coupling, initialization, event fold |
| `include/rrea/RreaElectronClosure.H` | Closure table view evaluated in device kernels |

Reference: the AMReX GPU guide
(https://amrex-codes.github.io/amrex/docs_html/GPU.html); use the version
matching the pinned AMReX tree.

## Remaining scaling work

A distributed Maxwell/current implementation is a separate multi-GPU design
task. Tune host-device boundaries using representative profiles rather than
inferring performance from kernel count.
