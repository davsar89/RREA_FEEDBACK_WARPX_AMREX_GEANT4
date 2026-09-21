# Experimental hybrid CUDA execution

**Olivia GH200 operation:** see [OLIVIA_GPU.md](OLIVIA_GPU.md) for the
one-to-four-GPU MPI launcher, configuration, accounting and transfers. The first
GH200 build passed all 25 native CUDA tests on 2026-09-19; campaign measurements
and limits are in the architecture TeX guide, section "Execution backend and
measured GPU scaling"; `JOURNAL.md` records the evidence locations.

**Record the backend actually measured.** The CUDA code defaults the custom
fluid, Maxwell and kinetic switches to the device, but the production deck
sets `rrea.kinetic_backend=cpu` for hybrid execution. The Olivia
launcher selects CPU kinetics with 48 allocated host cores and transport
threads, GPU fluid/Maxwell and global OpenMP at one. An explicit
`--extra-warpx-arg rrea.kinetic_backend=gpu` selects GPU kinetics. Performance
and CPU reference continuations run on Olivia; workstation timings are excluded.
`gpu_fluid=0` does not make every fluid operation host code: the face solver
still uses the compiled AMReX backend. Compare equivalent physical work and
inspect conservation, numerical stability and statistical observables; matching
bytes is not a scientific acceptance criterion.

## Validation and performance

The architecture guide owns current timing tables and validation limits;
`JOURNAL.md` records retained/rejected rounds and evidence locations. The
retained GH200 configuration uses CPU kinetics with 48 host transport threads
and GPU field/fluid updates. GPU kinetics remains a tested alternative, not
the measured fastest configuration. Historical backend measurements do not establish current-code scaling.

For paired CPU/CUDA comparisons, `scripts/rrea_threeway_gate.sh` runs the
production executables and `scripts/rrea_threeway_check.py` checks the recorded
backends and numerical observables. Override executable paths for the machine.
Keep sorting, tiling, mesh, diagnostics and workload matched. Sorting can alter
newborn ID assignment and therefore RNG realizations even when the equations
are unchanged; agreement on one short trajectory does not validate rare-event
rates or establish physical accuracy.

Profile the actual workload with Nsight or AMReX. Arena allocation counts are
not CUDA API-call counts, and synchronization waits overlap device work.
Set `tiny_profiler.print_threshold=0` when inspecting call counts: omitted
regions may have been folded into `Other`, rather than never executed.

## Execution scope

| Component | CUDA path in this source |
| --- | --- |
| Custom RZ Maxwell solver | Field updates, absorbing boundaries, energy/Joule/Poynting reductions |
| Low-energy carrier transport | Drift/diffusion fluxes, positivity limiting, density updates, stability and finite-state checks |
| Electron fluid closure | Immutable numerical table view and shared interpolation evaluated in device kernels |
| Main field/fluid coupling | Current assembly, field handoff, time averaging, continuity and Gauss reductions |
| Initialization | Compact host-evaluated axial/radial profiles, device mesh fill |
| Event accumulator | Device fold from scratch arrays into mesh; event scatter remains host work |
| Energetic electrons, positrons and photons | GPU histories, immutable table views, original samplers, field/density gather |
| Secondary creation and newborn transport | Device history logs, count/pack, GPU newborn waves and validation; ordered deposition/ledger replay remains host work |
| Population control | GPU live records, constrained support plans, weight/ID commit and refill; MPI routing, support ordering/capacity and insertion orchestration remain host work |
| Checkpoints, file output and several diagnostics | Host consumers with explicit synchronization |

The existing reaction/conductivity AMReX kernels remain in use. This port does
not replace the kinetic physics with a simplified GPU model. Rayleigh scattering
remains excluded, the production double-precision settings remain, and the
checkpoint record layout is not intentionally changed. Cross-device restart and coupled production checks have been exercised;
the architecture guide records their scope.

## Memory and ownership

`RreaGpu.H` gives the standalone physics primitives a CPU path and a CUDA path.
CUDA field/current/closure buffers use managed allocations with pointer-only
kernel views. Host owning C++ vectors, strings, maps and configuration objects are not
passed to device kernels. Kinetic histories additionally own device-created
scratch vectors; these are packed and destroyed on the GPU, not read or freed
on the CPU (see `GPU_KINETICS.md`). AMReX `ParallelFor` and reductions operate on the
mesh; the custom Maxwell solver uses the same equations in both backends.

**Every production CUDA invocation must set this before AMReX initialization:**

```text
amrex.the_arena_is_managed=1
amrex.the_arena_init_size=0
```

The retained host transaction, diagnostic, particle and mesh consumers make device-only allocation unsafe
in this intermediate implementation. A startup guard rejects it rather than
assuming that a CPU can dereference a device pointer. The production test wrapper
adds this argument for CUDA tests; component tests initialize their test arenas
accordingly. Merely adding this flag to the original CPU source is not a GPU port.

GPU work is joined before host consumers, host MPI collectives, checkpoint I/O,
and disposal of temporary arrays. The coupling singleton is released before
AMReX destroys its memory arenas. These are explicit correctness boundaries,
not a promise of overlapping CPU/GPU computation.

The full-domain Maxwell arrays and current collective are still replicated
across MPI ranks. GPU transport now gathers fields directly on device, but
host source replay, particle insertion orchestration, diagnostics and I/O can
still move shared pages. Dynamic device allocation and divergent histories can
also limit performance. The measured hybrid speedups and scaling limits are in the architecture guide.

## Build on a CUDA development machine

Use the project's original Git checkout and its recorded upstream gitlinks when
available. The delivered source ZIP, like the input ZIP, does **not** contain the
AMReX or WarpX dependency sources. A ZIP alone cannot run `git submodule update`:
that requires a real Git checkout containing those gitlinks. `.gitmodules`
records the fork URLs and the `rrea-pinned-26.06` branches, but branch names alone
are not immutable commit pins.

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
CMake, Python, zlib and host OpenMP support, as well as the dependencies required
by the pinned WarpX tree. The script does not install a toolchain, fetch external
sources or submit scheduler jobs.

The builder prepares the real WarpX overlay, selects CUDA with double precision,
disables fast math and IPO, and builds the application, native library and tests.
Kernel-owning translation units are explicitly compiled as CUDA with C++20.
`RREA_CUDA_HOST_OMP=ON` independently retains threading for the kinetic CPU
reference/fallback; it does not change AMReX's GPU/OpenMP launch policy.
The standalone builder defaults to `MPI=OFF`; the Olivia launcher sets `MPI=ON`
and uses one rank per GPU, including within a node.
Compilation defaults to four jobs, with a hard maximum of twelve.

The work tree defaults to `tmp/rrea_cuda/`. The script runs real native CTest
cases serially and excludes the four-rank fixtures from that initial single-GPU
run. It fails immediately on a failed build or test. This build/test path completed on Olivia GH200 on 2026-09-19; use the
operational guide above for cluster submission.

## First execution and validation

Start with one MPI rank and one visible GPU. Do not reuse an eight-rank CPU
launcher without planning GPU assignment and the replicated solver memory.
The native test wrapper supplies the managed-memory argument. For a manually
prepared WarpX command, append it yourself.

Use the tested short-capture command in `OLIVIA_GPU.md`, then set the
scientifically appropriate duration, mesh and seed configuration through the
production driver. The same guide owns GPU assignment and checkpoint transfer.

Before interpreting results from this backend, run the complete native CUDA
suite, including the real WarpX transport/continuity fixtures. Check device
memory accesses with Compute Sanitizer. On the same physical problem, inspect
charge/current closure, the field-energy ledger, carrier positivity, causal
propagation, avalanche statistics, and mesh/timestep convergence. GPU reduction
order can change roundoff; require physical/numerical consistency rather than
byte identity. Exercise checkpoint/restart in both directions before relying on
cross-backend continuation. The Olivia campaign exercised one to three GPUs and checkpoint transfer in
both directions; larger rank counts and long-run convergence remain unmeasured.

## Local checks and their limits

The original field/fluid stage passed six standalone numerical programs with
GCC, Clang and address/undefined-behavior sanitizers. The kinetic extension
adds a nine-program CPU runner. See `GPU_KINETICS.md` for the test scope.

```bash
CXX=g++ bash scripts/test_rrea_gpu_primitives.sh
CXX=clang++ SANITIZE=1 bash scripts/test_rrea_gpu_primitives.sh
CXX=g++ bash scripts/test_rrea_gpu_kinetics_cpu.sh
CXX=clang++ SANITIZE=1 bash scripts/test_rrea_gpu_kinetics_cpu.sh
CXX=clang++ BINARY64=1 bash scripts/test_rrea_gpu_kinetics_cpu.sh
```

## Remaining full-device and scaling work

The collision equations, secondary histories and constrained population
kernels are now present. Further device-residency work includes ordered source
and deposition replay, candidate preparation, insertion orchestration and
support routing/ordering. A distributed Maxwell/current implementation is a
separate multi-GPU design task. Tune queues/allocations and host-device boundaries using
representative profiles rather than inferring performance from kernel count.
