# Olivia: one to four GH200s

Use branch `main`. The historical parent name `warpx_rrea_smoke` also
holds production runs and must not be treated as disposable test output. GPU nodes have ARM64 hosts; a laptop or Olivia CPU-node
executable cannot run there. The job loads `NRIS/GPU`, GCC 13.3, CUDA 12.6,
CMake, Python and OpenMPI, builds for CUDA architecture 90, and runs one MPI
process per GPU on one node. `accel` consumes GPU hours, separately from the
CPU allocation. MPI is also used within a node; it is not only for inter-node
communication. The selected OpenMPI module supports CUDA buffers.
[Sigma2 job settings](https://documentation.sigma2.no/jobs/job_scripts/olivia_job_scripts.html)
and [accounting](https://documentation.sigma2.no/jobs/projects_accounting.html).

Authentication and downloads use the existing `scripts/olivia.py` helper;
see `OLIVIA_CONNECTION_AND_2FA.md`. Complete the local production build and
native physics tests required by `CLAUDE.md` before submitting a build or run.

## Build

`sync` transfers committed HEAD only. Commit intended changes before syncing,
or explicitly `push` each changed file for a working-tree experiment. CPU
performance references also run on Olivia, using its CPU partition; workstation
runs are correctness checks only. The GPU builder below uses `accel`.

```text
python scripts/olivia.py quota
python scripts/olivia.py jobs
python scripts/olivia.py sync
python scripts/olivia.py script cluster/olivia/submit_gpu.sh WARPX_SOURCE=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/upstream_git/davsar89-WarpX-8f3ee117692d AMREX_SOURCE=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/upstream_git/davsar89-AMReX-bf15fdce5209 build
python scripts/olivia.py status <job-id> --tail 40
```

The pinned upstream trees already exist at those paths. The default build is
`/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/gpu_cuda_mpi/build` (MPI+CUDA).
Build jobs need only the default one GPU.
The build job compiles the full overlay and runs native CUDA tests serially;
four-rank fixtures are excluded from that one-GPU build job.
Read the Slurm exit status and test summary before launching a capture.

## Configure and run

Settings `KEY=VALUE` precede `run`; subsequent arguments go directly to the
production driver. There is no second set of physics defaults. For example:

```text
python scripts/olivia.py script cluster/olivia/submit_gpu.sh WALLTIME=00:20:00 run --run-root /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs --output-dir /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gpu_short/capture --e0-peak-kv-per-m 120 --stop-time-s 1e-7 --dt-s 2.5e-9 --macro-count 50 --diag-interval 10 --checkpoint-interval 20
```

This is a short fresh capture, not the mature population of a long discharge.
PARMA's macro count is per initial time interval: 50 per 100 ns has the same
sampling rate as 100000 per 200 us. Shortening the interval while retaining
100000 macros makes their weights tiny and the stationary bath enormous.
The diagnostic interval is shorter than the 40-step run so the reduced CSV
needed by analysis and capture continuation is produced.
The wrapper defaults to one GH200, CPU kinetics with 48 allocated host cores
and 48 transport threads, GPU fluid/Maxwell, and the managed arena. Global
OpenMP remains one thread. Set `CPUS=N` to request N host cores and transport
threads; an explicit `--transport-omp-threads` argument can override that count.
Use `--extra-warpx-arg rrea.kinetic_backend=gpu` for GPU kinetics. Set `GPUS=2`, `GPUS=3` or `GPUS=4` before `run` to
use that many MPI ranks and GPUs on the same node. Slurm binds one GPU per
rank (`--gpus-per-task=1 --gpu-bind=single:1`); the driver launches the engine
with `srun` and PMIx. GPU count does not change the physical mesh or timestep.
Some field arrays and work remain replicated, so linear scaling is not assumed.
Use driver `--help` for mesh, seed, diagnostic and material-closure settings.
Change `GPUS`, `CPUS`, `MEMORY`, `WALLTIME`, `QOS`, `GPU_WORK` or `REPO_ROOT` before
`build`/`run`. Runs allocate 48 host cores per rank; build and custom `exec`
jobs default to 12. Build parallelism remains `JOBS=12`. Memory is 96 GiB per
GPU, walltime two hours and `QOS=devel`; use `QOS=nn9526k` for longer jobs.
`exec <command> <arguments>` runs a custom
controller command on the allocated node (for example `exec nvidia-smi`).
That command owns any `srun` launches; do not start one Python controller per
GPU when all of them would write the same run directory.

Select an existing build with `GPU_WORK`; rebuild the chosen directory from
current `main` before production use.

For a scaling comparison, use the MPI executable for **every** GPU count,
including one. Keep the checkpoint, mesh, physics and diagnostics fixed; vary
only ranks/GPUs. Record per-rank CUDA device identities and CPU affinity.
Report both speedup `T1/Tn` and GPU cost per step `n*Tn`, excluding the same
startup window. A four-GPU allocation used to compare smaller steps still
bills all four reserved GPUs throughout; `n*Tn` describes the cost of a
production job requesting only its needed `n` GPUs.

Measured scaling and its limits are in the architecture TeX guide, section
"Execution backend and measured GPU scaling". `JOURNAL.md` locates the raw
commands, timings, telemetry and conservation diagnostics.

## Monitor, stop, retrieve, restart

```text
python scripts/olivia.py jobs
python scripts/olivia.py status <job-id> --tail 40
python scripts/olivia.py run "tail -n 10 /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gpu_short/capture/stdout.txt"
python scripts/olivia.py pull /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gpu_short/capture/rrea_reduced.csv tmp/gpu_short_reduced.csv
python scripts/olivia.py cancel <job-id>
python scripts/olivia.py pull-restart gpu_short --dest /home/david/rrea_runs
```

Check for a recent `rrea_checkpoint/COMPLETE` before cancelling. A continuation
requires the checkpoint **and** capture streams; a checkpoint-only timing
experiment is not a resumable capture. Use the driver's explicit checkpoint
path, `--restart-epoch-break --restart-epoch-reason local_to_gpu` for an engine
or rank change, and keep the original stop time or extend it. See
`RREA_RERUN_GUIDE.md` for the full restart rules.

## Products on a GH200 host

Use the standard render/radio commands in `RREA_RERUN_GUIDE.md` through
`exec` on the capture host, then download the compact products. The ARM stack
needs an isolated Python environment: NumPy 2.2.6, SciPy 1.15.3 and Matplotlib
3.9.2 work together; unset `PYTHONPATH` so the older system NumPy cannot shadow
it. Load `FFmpeg/7.0.2-GCCcore-13.3.0` and activate
`$PRDR/dsarria/warpx_rrea_smoke/venv_products_gh200`. Set
`MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK`.
CloudScat automatically selects `external/cloudscat_cpp/build_gh200` on ARM64,
preserving the x86 `build` directory. The ordinary Python commands in the rerun guide
then work without a custom wrapper or Python overrides.
