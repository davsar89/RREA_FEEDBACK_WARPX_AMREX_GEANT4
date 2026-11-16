# Experimental hybrid CUDA execution

**Olivia GH200 operation:** see [OLIVIA_GPU.md](OLIVIA_GPU.md) for the
one-to-four-GPU MPI launcher, configuration, accounting and transfers.

A CUDA build runs the custom Maxwell solver and the fluid/field coupling on
the device. The energetic electron, positron and photon transport, the
secondary transaction and population control always run on the host transport
threads; there is no device kinetic path and no backend switch.

**Historical:** a GPU kinetic backend (device histories, newborn waves and
CIC support planning, selected by `rrea.kinetic_backend`) existed until
November 2026. It never beat host kinetics at any measured scale (round R1 in
the architecture guide) and was removed. Its code is not kept: the history was
squashed on 2026-11-10.

**Record the configuration actually measured.** The CUDA build defaults the
fluid and Maxwell switches to the device. Laptop measurements in the journal
describe their stated configurations, not GH200 performance. `gpu_fluid=0`
does not make every fluid operation host code: the face solver still uses the
compiled AMReX backend.

## Validation and performance

The architecture guide owns current timing tables, validation limits and the
retained GH200 configuration (section "Execution backend and measured GPU
scaling"); `JOURNAL.md` records retained/rejected rounds and evidence locations.

CPU and CUDA builds run the same kinetic code on the host. Compare builds
through physical observables and their statistical spread, not trajectory
identity: device reduction order changes field round-off, sorting can alter
newborn ID assignment and therefore RNG realizations even when the equations
are unchanged, and agreement on one short trajectory does not validate
rare-event rates or establish physical accuracy.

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

Use a Git checkout and its upstream gitlinks (`git submodule update --init`);
a source ZIP does **not** contain the AMReX or WarpX dependency sources, and
the `.gitmodules` branch names are not commit pins.

Supply the compatible existing source trees at `upstream/AMReX-26.06` and
`upstream/WarpX-26.06`, or pass their paths to the builder:

```bash
WARPX_SOURCE=/absolute/path/to/WarpX-26.06 \
AMREX_SOURCE=/absolute/path/to/AMReX-26.06 \
CUDA_ARCH=90 JOBS=4 \
bash scripts/build_rrea_cuda.sh
```

`90` is the intended GH200 build target. Use the actual target architecture for
another GPU. The build requires a compatible CUDA toolkit/host C++ compiler,
CMake, zlib and host OpenMP support, as well as the dependencies required
by the pinned WarpX tree. The script does not install a toolchain, fetch external
sources or submit scheduler jobs.

The builder configures the pinned WarpX checkout with the real overlay, selects CUDA with double precision,
disables fast math and IPO, and builds the application, native library and tests.
Kernel-owning translation units are explicitly compiled as CUDA with C++20.
WarpX keeps AMReX's host OpenMP off in a CUDA build, so `RREA_CUDA_HOST_OMP=ON`
is what threads the host kinetic transport there; it does not change AMReX's
GPU/OpenMP launch policy. The standalone builder defaults to `MPI=OFF`; see
the script for its job limits.

The work tree defaults to `tmp/rrea_cuda/`. The script runs real native CTest
cases serially, excluding the four-rank fixtures. It fails immediately on a failed build or test. Cluster submission is in
`OLIVIA_GPU.md`.

## First execution and validation

The native test wrapper supplies the managed-memory arguments. For a manually
written WarpX command, append them yourself.

Use the tested short-capture command in `OLIVIA_GPU.md`, then set the
scientifically appropriate duration, mesh and seed configuration through the
production driver. The same guide owns GPU assignment and checkpoint transfer.

Before interpreting results from a CUDA build, run the complete native CUDA
suite, including the real WarpX transport/continuity fixtures;
`rrea_gpu_primitives_smoke` and the Maxwell, fluid and advance smokes launch
real device kernels there. On the same physical problem, inspect
charge/current closure, the field-energy ledger, carrier positivity, causal
propagation, population/energy spectra, avalanche statistics, secondary birth
timing, and mesh/timestep convergence, with several seeds. GPU reduction
order can change roundoff; require physical/numerical consistency rather than
byte identity. Exercise checkpoint/restart in both directions before relying
on continuation between a CPU and a CUDA build.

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
