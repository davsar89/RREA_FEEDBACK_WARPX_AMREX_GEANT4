# OLIVIA Command Workflow Notes

How to **interact** with OLIVIA (Sigma2/NRIS) once the authenticated
ControlMaster exists. Connection, authentication, liveness, reopen, and close
instructions live only in `docs/OLIVIA_CONNECTION_AND_2FA.md`.

## Everything goes through `scripts/olivia.py`

All OLIVIA interaction is centralized in `python scripts/olivia.py` (policy in
`AGENTS.md`). It applies the fail-closed socket options and per-argument
quoting centrally, reopens a dropped socket automatically, and compresses
every transfer because the link is slow (~50 kB/s raw). Do not hand-write
`wsl -e ssh ...` one-liners; when a recurring workflow is missing, add a
subcommand.

| Task | Command |
| --- | --- |
| One remote command | `olivia.py run "sacct -j 123"` (quote regex/parens inside the remote line) |
| Compound remote logic | `olivia.py script steps.sh [KEY=VALUE...]` (local script via `bash -s`) |
| Queue + recent history | `olivia.py jobs [--days N]` |
| One-shot job snapshot | `olivia.py status <jobids...>` (state, log/stderr tails, capture progress) |
| Follow a job | `olivia.py watch <jobid> [--until-time-s T]` |
| Cancel jobs | `olivia.py cancel <jobids...>` (scancel, then shows the queue) |
| Quota before submitting | `olivia.py quota` (`cost` + sanitized-env `dusage`) |
| File up / down | `olivia.py push local remote` / `olivia.py pull remote local` |
| Update the cluster repo | `olivia.py sync` (repo_amrex_latest ← committed HEAD, digest-verified) |
| Build the engine | `olivia.py build [--watch]` (archive HEAD, upload, verify, sbatch) |
| Chained production capture | `olivia.py script cluster/olivia/submit_profiled_video_chain.sh KEY=VALUE...` (recipe in `docs/RREA_RERUN_GUIDE.md`) |
| C&D campaign | `cluster/olivia/submit_rrea_cd_campaign.py`, executed on OLIVIA (its own authenticated contract) |
| Pull capture analysis CSVs | `olivia.py pull-capture <captures...>` (`--list` to enumerate) |

Raw one-liners are banned because nested `wsl`/`bash` quoting, PowerShell
expansion of `$name` and `$()`, and git-bash rewriting of the POSIX socket path
corrupt them silently. If a raw fallback is ever unavoidable, every post-connect
`ssh`/`scp` must include `-o ProxyCommand=false -o BatchMode=yes`, and an
unexpected authentication or host-key prompt is a stop condition.

Keep login-node work light — file movement, module loads, `cost`, `sbatch`,
`squeue`, `sacct`, log inspection. Never run a WarpX build or simulation as a
foreground login-node job; always use Slurm.

## Quota first — `cost` and `dusage`

Run `olivia.py quota` before any meaningful submission (standing rule).
`cost` reports project billing hours (PE = max(cores, mem_GB/2.91)); `dusage`
reports disk **and inode** quota — long diagnostic runs can exhaust inodes
with hundreds of thousands of tiny per-step files, so prefer compact outputs
(`rrea_reduced.csv`, summary/command JSON, small logs) and never copy full
per-step `rrea_diag` mesh trees back unless explicitly needed. When pulling a
snapshot of live capture CSVs, `cp` them into a `/tmp/<stage>` dir on OLIVIA
before tarring — a straight tar of a live capture can fail with "file changed
as we read it".

## Working layout on OLIVIA

```text
W=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke
  uploads/<full-commit>/                   # source archive, digest, reviewed launchers
  sources/rrea_cd_<full-commit>/           # immutable extracted tracked source
  upstream_git/{WarpX-26.06-*,AMReX-26.06-*}/  # clean pinned upstream sources
  opt/rrea_cd_26_06_<commit12>_job<id>/    # unique build, executable, evidence
  runs/profiled_video_schema6_<jobid>/     # production capture outputs
  logs/                                    # Slurm .out/.err
  repo_amrex_latest/rrea_transport_tables/schema6/production/   # frozen tables
      # manifest digest: DEFAULT_MANIFEST_SHA256 in
      # scripts/validate_rrea_full_transport_tables.py
```

## Runtime modules

Any script that runs the installed `warpx.rz` (and any interactive check that
loads it) must load the same modules used for the build, or `warpx.rz` fails
with a stale `libstdc++` / missing `CXXABI_1.3.15`:

```bash
module --force purge >/dev/null 2>&1 || true
module load NRIS/CPU
module load foss/2025a
```

The canonical build launcher intentionally uses this same two-module stack and
fails closed if its required `cmake`, Git, MPI compiler, Python, archive, and
hashing tools are unavailable. Do not add an undocumented interactive module
stack around it.

## Build notes

`olivia.py build` archives committed HEAD (never the working tree) with the
embedded `CODEX_SOURCE_COMMIT` marker, uploads it compressed, verifies the
digest remotely, extracts to `sources/rrea_cd_<sha>/`, and submits
`slurm_build_warpx_lto_only.sbatch` with `--export=ALL`. Keep `--export=ALL`
for the build launcher: `--export=NONE` or a named-only list can lose required
login/home context and fail in `MPI_Init` before any WarpX or RREA code runs.
(The authenticated C&D campaign planner deliberately uses its own explicit,
protected environment contract; that is a separate path, not a template for
build submission.)

`docs/RREA_RERUN_GUIDE.md`, "Immutable source", owns what the build job
verifies, creates, and prints. A new executable does not disturb existing runs;
checkpoints only restart on the executable/configuration that wrote them, so an
engine change means a fresh run.

If a built-in smoke reports `Unable to get user home directory`,
`opal_init failed`, or `MPI_Init_thread` before WarpX starts, inspect
`<prefix>/smoke/warpx_smoke.err`, `rrea_smoke.err` if it exists, the Slurm
stderr, and `sacct -j JOBID --format=JobID,State,NodeList,ExitCode -P`. If the
same infrastructure failure repeats on one compute node, retain the logs and
resubmit the complete canonical build with `--exclude=<that-node>` and the
unchanged `--export=ALL` environment. Do not paper over the failed smoke, and
do not interpret this pre-initialization failure as simulation physics. If it
follows the job to another node, stop and escalate the cluster problem instead
of retrying blindly.

## Failed-job triage

For a failed real job, retain both Slurm stdout and stderr (`olivia.py status`
tails both) and inspect them with `sacct` state, exit code, and MaxRSS:
distinguish the first application abort from a later `srun`/`slurmstepd`
cleanup signal, and diagnose OOM only from explicit Slurm or kernel evidence
rather than the final signal line alone.
