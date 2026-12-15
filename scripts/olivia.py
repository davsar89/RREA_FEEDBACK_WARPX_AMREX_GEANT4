"""The one helper for OLIVIA remote work over the persistent mux socket.

Every session task -- running commands, checking Slurm, moving files, building
the engine -- goes through this tool; do not hand-write per-task ssh/scp
scripts. Remote calls use a persistent ControlMaster, chosen by where this
runs (see WHERE). Native Linux uses the `olivia` alias of ~/.ssh/config, whose
master a plain `ssh olivia` opens. Windows and WSL use the opener's socket
inside WSL; if it drops, the helper asks the opener to rebuild it in
automated-TOTP mode from private local state, and this module never reads or
prints the credentials. Small push/pull
streams use gzip; whole-run restart transfers use resumable rsync.

Submission commands live in docs/OLIVIA_COMMAND_WORKFLOW_NOTES.md (CPU) and
docs/OLIVIA_GPU.md (GH200).

`build` transfers committed HEAD (never the working tree) and submits the
configured WarpX/AMReX build.
"""

from __future__ import annotations

import argparse
import configparser
import gzip
import io
import platform
import shlex
import subprocess
import sys
import tarfile
import time
from pathlib import Path

# Where this process runs: Windows Python drives WSL, WSL is recognised by its
# kernel release, anything else is native Linux.
WHERE = ("windows" if sys.platform == "win32" else
         "wsl" if "microsoft" in platform.uname().release.lower() else "linux")
SOCKET = "/tmp/codex_olivia_dsarria_mux"
# ConnectTimeout bounds new connections, not remote commands on a stalled master.
SSH_OPTS = ["-o", "BatchMode=yes", "-o", "ConnectTimeout=10"]
if WHERE == "linux":
    LOGIN = "olivia"
else:
    LOGIN = "dsarria@olivia.sigma2.no"
    SSH_OPTS = ["-S", SOCKET, "-o", "ProxyCommand=false", *SSH_OPTS]
RSH = "ssh " + " ".join(SSH_OPTS)

ROOT = Path(__file__).resolve().parent.parent
BASE = "/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke"
WARPX_SUBMODULE = "upstream/WarpX-26.06"
AMREX_SUBMODULE = "upstream/AMReX-26.06"
LINUX_HELP = (
    "No live OLIVIA ControlMaster (native Linux) and `bash -ic 'ssh olivia true'` "
    "could not open one; run `ssh olivia` once in a terminal.")
SOCKET_HELP = (
    "OLIVIA control socket is not live and could not be reopened "
    "automatically.  Open it from a Windows-side shell (never git-bash -- it "
    "rewrites the socket path and reports a live socket as dead); the env var "
    "must be set INSIDE WSL because Windows environment does not cross the "
    "WSL boundary:\n"
    "  wsl -e env OLIVIA_TOTP_AUTOMATED=1 bash scripts/olivia_open_socket.sh")


# extractall's `filter` parameter exists exactly when tarfile.data_filter does
# (3.12, and the 3.10.12 security backport).
_TAR_EXTRACT_KWARGS = {"filter": "data"} if hasattr(tarfile, "data_filter") else {}


def in_wsl(argv: list[str]) -> list[str]:
    """Run a Linux argv where the mux socket lives: WSL on Windows, here on Linux."""
    return ["wsl", "-e", *argv] if sys.platform == "win32" else argv


def ssh_argv() -> list[str]:
    """The ssh prefix every remote call shares."""
    return in_wsl(["ssh", *SSH_OPTS, LOGIN])


def ssh(args: list[str], *, stdin: bytes | None = None,
        check: bool = True) -> subprocess.CompletedProcess:
    """One remote command over the shared socket, arguments as a list.

    ssh joins its command words with spaces and the remote shell re-splits
    them, so each argument is quoted here to keep list semantics end to end.
    """
    proc = subprocess.run(ssh_argv() + [" ".join(shlex.quote(a) for a in args)],
                          input=stdin, capture_output=True)
    if check and proc.returncode != 0:
        sys.stderr.write(proc.stderr.decode("utf-8", "replace")[-2000:])
        raise SystemExit(
            f"remote command failed ({proc.returncode}): {' '.join(args)[:200]}")
    return proc


def text(args: list[str], *, stdin: bytes | None = None) -> str:
    return ssh(args, stdin=stdin).stdout.decode("utf-8", "replace").strip()


def remote_files(paths: list[str]) -> set[str]:
    """Which remote paths are regular files, in one round trip.

    A transport failure raises (text checks the exit code); only a file that
    is really absent reads as absent.
    """
    script = 'for f; do [ -f "$f" ] && printf "%s\\n" "$f"; done; exit 0'
    return set(text(["bash", "-c", script, "_", *paths]).splitlines())


def socket_is_live() -> bool:
    return ssh(["true"], check=False).returncode == 0


def ensure_socket() -> None:
    """Reopen the mux socket automatically when it has dropped.

    Windows/WSL use the automated-TOTP opener. On Windows invoke
    from PowerShell/Python, not Git Bash, to avoid rewriting the WSL socket
    path. Native Linux reopens its `ssh olivia` master through an interactive
    shell, because the login needs ~/.bashrc and a non-interactive caller has none.
    """
    if socket_is_live():
        return
    if WHERE == "linux":
        subprocess.run(["bash", "-ic", "ssh olivia true"], check=False, timeout=240,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        if not socket_is_live():
            raise SystemExit(LINUX_HELP)
        return
    opener = Path(__file__).resolve().with_name("olivia_open_socket.sh")
    # The automated-TOTP flag must be set inside WSL: Windows-side environment
    # does not cross the WSL boundary, and without it the opener blocks
    # forever on an interactive TOTP prompt.
    cmd = in_wsl(["env", "OLIVIA_TOTP_AUTOMATED=1", "bash", opener.name])
    try:
        opened = subprocess.run(cmd, cwd=opener.parent,
                                timeout=240).returncode == 0
    except subprocess.TimeoutExpired:
        opened = False
    if not (opened and socket_is_live()):
        raise SystemExit(SOCKET_HELP)


def cmd_run(args: argparse.Namespace) -> None:
    print(text(["bash", "-c", args.command]))


def cmd_script(args: argparse.Namespace) -> None:
    forwarded = list(args.args)
    with open(args.file, "rb") as handle:
        # Strip CR: remote bash reads this on stdin, and a CRLF copy (a locally
        # rewritten file on Windows) breaks `set -o pipefail`.
        script = handle.read().replace(b"\r\n", b"\n")
    print(text(["bash", "-s", "--", *forwarded], stdin=script))


def cmd_jobs(args: argparse.Namespace) -> None:
    print(text(["squeue", "-u", "dsarria",
                "--format=%.10i %.25j %.8T %.10M %.6D %R"]))
    since = time.strftime(
        "%Y-%m-%d", time.localtime(time.time() - args.days * 86400))
    print(text(["sacct", "-u", "dsarria", "-S", since, "-X",
                "--format=JobID,JobName%35,State%14,Elapsed,End"]))


def cmd_push(args: argparse.Namespace) -> None:
    with open(args.local, "rb") as handle:
        payload = gzip.compress(handle.read(), 6)
    remote = shlex.quote(args.remote)
    print(text(["bash", "-c",
                f"mkdir -p $(dirname {remote}) && gzip -dc > {remote}"
                f" && ls -l {remote}"], stdin=payload))


def cmd_pull(args: argparse.Namespace) -> None:
    proc = ssh(["bash", "-c", f"gzip -c < {shlex.quote(args.remote)}"])
    data = gzip.decompress(proc.stdout)
    with open(args.local, "wb") as handle:
        handle.write(data)
    print(f"{args.local}: {len(data)} bytes")


# What the figure scripts read.
CAPTURE_ANALYSIS_FILES = (
    "rrea_reduced.csv",
    "rrea_video/particle_moments.csv",
    "rrea_video/video_capture_metadata.json",
)
# Some figure sidecars exist only after their corresponding host-side
# reduction. Probe first so a missing optional file does not fail the remote
# archive.
CAPTURE_OPTIONAL_FILES = (
    "command.json",
    "rrea_cd_plane_flux.csv",
    "rrea_video/current_profile.csv",
    "rrea_video/photon_band_series.csv",
    "rrea_video/electron_band_series.csv",
    # Huygens/Love observer series: the waveform and spectrum panels. Produced
    # by slurm_rrea_em_observers.sbatch, which reads the multi-GB boundary
    # record that pull-capture never fetches.
    "rrea_video/rrea_em_observer_ground.csv",
    "rrea_video/rrea_em_observer_ground_metadata.json",
    "rrea_video/rrea_em_observer_aircraft.csv",
    "rrea_video/rrea_em_observer_aircraft_metadata.json",
    "rrea_video/rrea_em_observer_nadir.csv",
    "rrea_video/rrea_em_observer_nadir_metadata.json",
)

# Baseline continuation files in the layout the driver expects. Append-only
# streams travel with the checkpoint; saved write counts and frame byte offsets
# are checked before appending. Compressed size is data-dependent.
RESTART_REQUIRED_FILES = (
    "command.json",
    "rrea_reduced.csv",
    "profiled_video_seed_schedule.csv",
    "video_capture_steps.csv",
    "rrea_video/video_frames.bin",
    "rrea_video/video_frame_metadata.csv",
    "rrea_video/video_capture_metadata.json",
    "rrea_video/particle_moments.csv",
)
# Conditional files: transfer when present; the driver/engine owns requirements.
RESTART_OPTIONAL_FILES = (
    ".rrea_run_directory.json",
    "video_render_map.json",
    "ambient_field_audit.json",
    "restart_trim_log.json",
    # PARMA continuous-source runs cannot restart without their stored flux
    # table (the driver fails closed); pulse/C&D captures don't have one,
    # so it is optional HERE and enforced by its single owner, the driver.
    "parma_source_table.txt",
    # Only a C&D capture has one, but when it does the driver TRIMS it on
    # restart (plan_cd_plane_flux_trim) and it carries the signed plane
    # crossings the whole multiplication measurement is made of.
    "rrea_cd_plane_flux.csv",
    # The Huygens surface record. AppendMaxwellBoundaryRecord trims it to the
    # restart time and appends, so carrying it keeps ONE continuous radio
    # record across a machine move; leaving it behind starts a second segment
    # at the restart time that no observer reduction can join to the first.
    "rrea_em_boundary.bin",
    "rrea_video/current_profile.csv",
    "rrea_video/electron_creation_history.bin.gz",
    "rrea_video/electron_band_series.csv",
    "rrea_video/photon_band_series.csv",
)


def cmd_pull_capture(args: argparse.Namespace) -> None:
    """Pull captures' compact analysis files so figures redraw without a rerun.

    Fetch band/radio CSV sidecars in one gzipped tar stream per capture.
    Mesh-based field plots and creation maps additionally need their frame or
    creation-history streams. Capture names are shell-quoted; optional sidecars
    are selected by probing.
    """
    if args.list:
        print(ssh(["ls", f"{BASE}/runs"]).stdout.decode("utf-8", "replace"))
        return
    for capture in args.captures:
        # Accept the two explicit capture layouts; never guess beyond them.
        layouts = (f"{BASE}/runs/{capture}/capture", f"{BASE}/runs/{capture}")
        found = remote_files([f"{d}/{name}" for d in layouts for name in
                              ("rrea_reduced.csv", *CAPTURE_OPTIONAL_FILES)])
        remote_dir = next(
            (d for d in layouts if f"{d}/rrea_reduced.csv" in found), None)
        if remote_dir is None:
            raise SystemExit(
                f"no rrea_reduced.csv under {BASE}/runs/{capture} (or its "
                f"capture/ subdirectory); check the name with --list")
        present = [name for name in CAPTURE_OPTIONAL_FILES
                   if f"{remote_dir}/{name}" in found]
        result = ssh(
            ["tar", "czf", "-", "-C", remote_dir,
             *CAPTURE_ANALYSIS_FILES, *present],
            check=False)
        if result.returncode != 0:
            raise SystemExit(
                f"{capture}: remote tar failed:\n"
                f"{result.stderr.decode('utf-8', 'replace')[-1500:]}")
        dest = args.dest / capture
        dest.mkdir(parents=True, exist_ok=True)
        for name in CAPTURE_OPTIONAL_FILES:  # a local copy would be stale
            if name not in present:
                print(f"{capture}: no {name} (not fetched)")
                (dest / name).unlink(missing_ok=True)
        archive = dest / "_fetch.tar.gz"
        archive.write_bytes(result.stdout)
        with tarfile.open(archive) as tar:
            tar.extractall(dest, **_TAR_EXTRACT_KWARGS)
        archive.unlink()
        missing = sorted(
            f for f in CAPTURE_ANALYSIS_FILES if not (dest / f).exists())
        if missing:
            raise SystemExit(f"{capture}: incomplete fetch, missing {missing}")
        size = sum((dest / f).stat().st_size for f in CAPTURE_ANALYSIS_FILES)
        print(f"{capture}: {size/1e6:.1f} MB uncompressed "
              f"({len(result.stdout)/1e6:.1f} MB transferred) -> {dest}")


def _step(checkpoint: str) -> int:
    """Step of a .../chkNNNNNN path; -1 when the name is not a checkpoint's."""
    digits = checkpoint.rstrip("/").rsplit("/", 1)[-1][3:]
    return int(digits) if digits.isdigit() else -1


def _refuse_older(newest_at_destination: int, chosen: str, destination: str) -> None:
    """A transfer rewrites the destination in place, so a checkpoint sent over
    a continuation at the same or a later step would destroy its progress."""
    if newest_at_destination >= _step(chosen):
        raise SystemExit(
            f"{destination} already holds COMPLETE chk{newest_at_destination:06d}, "
            f"not older than {chosen.rsplit('/', 1)[-1]}; decide which side is "
            "authoritative and remove the other before transferring")


def _newest_complete_checkpoint(remote_dir: str, name: str, missing_ok: bool = False) -> str:
    """A complete checkpoint path in either run layout ("" if missing_ok and none)."""
    roots = (remote_dir + "/capture", remote_dir)
    if name == "auto":
        listing = text(["bash", "-c", "ls -d " + " ".join(
            shlex.quote(root) + "/chk[0-9]*" for root in roots) + " 2>/dev/null || true"])
        candidates = sorted(
            (p for p in listing.splitlines() if _step(p) >= 0), key=_step, reverse=True)
    else:
        candidates = [f"{root}/{name}" for root in roots]
    # COMPLETE is written last, so its presence is the only safe signal that
    # the directory is not still being filled in.
    complete = remote_files([f"{c}/rrea_checkpoint/COMPLETE" for c in candidates])
    for candidate in candidates:
        if f"{candidate}/rrea_checkpoint/COMPLETE" in complete:
            return candidate
    if missing_ok:
        return ""
    raise SystemExit(f"no COMPLETE chk* under {remote_dir}")


def _tilde(path: str) -> str:
    """Shell-quote a path, leaving a leading ~ expandable.

    shlex.quote("~/x") returns "'~/x'", which bash does not tilde-expand, so
    the staged run would land in a literal "~" directory under the Windows
    cwd -- on /mnt/c inside the repo, where a continuation must never live.
    """
    if path == "~" or path.startswith("~/"):
        return "~" + shlex.quote(path[1:])
    return shlex.quote(path)


def _restart_plan(exists, chk: tuple[str, str],
                  src_capture: str, dst_capture: str, label: str
                  ) -> list[tuple[str, str]]:
    """The artifact set the driver refuses to restart without, either direction.

    `exists` tests one capture-relative file on the source side: one batched
    remote probe one way, Path.is_file the other.  Optional files are
    reported, not demanded.
    """
    missing = [f for f in RESTART_REQUIRED_FILES if not exists(f)]
    if missing:
        raise SystemExit(
            f"{label} is missing restart artifacts the driver requires: "
            + ", ".join(missing))
    present = [f for f in RESTART_OPTIONAL_FILES if exists(f)]
    for f in RESTART_OPTIONAL_FILES:
        if f not in present:
            print(f"{label}: no {f}")
    # COMPLETE travels last (_rsync excludes it from the directory copy), so an
    # interrupted transfer never leaves a checkpoint that looks complete.
    marker = "rrea_checkpoint/COMPLETE"
    return [chk] + [(f"{src_capture}/{f}", f"{dst_capture}/{f}")
                    for f in (*RESTART_REQUIRED_FILES, *present)
                    ] + [(chk[0] + marker, chk[1] + marker)]


def _rsync(source: str, target: str, *, make_parent: str | None = None) -> None:
    """Move one artifact over the mux socket, resumable in place.

    --partial --inplace lets a large stream resume instead of restarting into
    a fresh temporary. Exactly one side
    carries LOGIN:; the other may start with ~, so both go through _tilde.
    """
    prefix = f"mkdir -p {_tilde(make_parent)} && " if make_parent else ""
    print(f"-> {target}", flush=True)
    run_local_shell(
        prefix
        + f"rsync -az --partial --inplace --info=progress2 --no-inc-recursive "
          f"--exclude=/rrea_checkpoint/COMPLETE "
          f"-e {shlex.quote(RSH)} {_tilde(source)} {_tilde(target)}")


def cmd_pull_restart(args: argparse.Namespace) -> None:
    """Stage a cluster capture for continuation on this machine, completely.

    This transfers the checkpoint and every append-only stream the driver
    realigns to it; neither subset is a complete production restart.

    The destination is a LINUX path, not a Windows one, because the run
    continues under a Linux MPI build: staging onto /mnt/c and stepping there
    means every checkpoint write crosses the 9p bridge.  Transfers use rsync
    over the same mux socket, so a dropped link resumes in place.

    Rank count is expected to change -- that is the point of moving a run to a
    laptop -- and the engine treats a rank-count change as a restart-epoch
    deviation, so the printed resume line carries --restart-epoch-break.
    """
    layouts = (f"{BASE}/runs/{args.run}/capture", f"{BASE}/runs/{args.run}")
    found = remote_files([f"{d}/{f}" for d in layouts
                          for f in (*RESTART_REQUIRED_FILES, *RESTART_OPTIONAL_FILES)])
    capture_dir = next((d for d in layouts if f"{d}/command.json" in found), None)
    if capture_dir is None:
        raise SystemExit(
            f"no capture/command.json under {BASE}/runs/{args.run}; "
            "a capture that never recorded its command cannot be restarted")
    chosen = _newest_complete_checkpoint(f"{BASE}/runs/{args.run}", args.checkpoint)
    chk_root, name = chosen.rsplit("/", 1)

    dest = args.dest.rstrip("/") + "/" + args.run
    local = subprocess.run(
        in_wsl(["bash", "-c", "ls -d " + " ".join(
            f"{_tilde(dest)}{sub}/chk[0-9]*/rrea_checkpoint/COMPLETE"
            for sub in ("", "/capture")) + " 2>/dev/null || true"]),
        capture_output=True, text=True).stdout
    _refuse_older(
        max((_step(p.rsplit("/rrea_checkpoint/", 1)[0]) for p in local.split()),
            default=-1),
        chosen, dest)
    plan = _restart_plan(
        lambda f: f"{capture_dir}/{f}" in found,
        (f"{chk_root}/{name}/", f"{dest}/{name}/"),
        capture_dir, f"{dest}/capture", args.run)
    for source, target in plan:
        _rsync(LOGIN + ":" + source, target,
               make_parent=target.rsplit("/", 1)[0])

    print(f"staged {args.run} at {dest}; resume it with the driver "
          f"(--output-dir {dest}/capture --restart-checkpoint {dest}/{name} "
          "--restart-epoch-break --restart-epoch-reason rank_count_change "
          "--checkpoint-interval <steps, or the continuation writes no "
          "checkpoint>), see docs/RREA_RERUN_GUIDE.md#restart")


def cmd_push_restart(args: argparse.Namespace) -> None:
    """Send a locally-continued run back to the cluster, completely.

    The same checkpoint-plus-stream artifact set used by pull-restart travels
    in the opposite direction.

    The local copy is left untouched, so a failed or cancelled cluster
    submission costs nothing -- decide afterwards which side is authoritative,
    and do not step both.
    """
    source_run = Path(args.local_run).expanduser()
    capture = source_run / "capture"
    if not (capture / "command.json").is_file():
        raise SystemExit(
            f"{capture}/command.json is missing; a capture that never "
            "recorded its command cannot be restarted")

    from run_rrea_profiled_video_capture import resolve_restart_checkpoint
    # Checkpoints sit beside the capture (OLIVIA layout) or inside it (the
    # local driver default).  A pulled run has both: the pulled one beside,
    # the local continuation's inside -- so search both and take the newest.
    found = []
    for root in (source_run, capture):
        try:
            found.append(resolve_restart_checkpoint(
                root, args.checkpoint if args.checkpoint == "auto"
                else str(root / args.checkpoint)))
        except SystemExit:
            pass
    if not found:
        raise SystemExit(
            f"no COMPLETE checkpoint ({args.checkpoint}) under {source_run}")
    chosen = max(found, key=lambda d: _step(d.name))

    dest = f"{BASE}/runs/{args.run}"
    _refuse_older(_step(_newest_complete_checkpoint(dest, "auto", missing_ok=True)),
                  chosen.name, dest)
    # One remote mkdir covers every target: rsync creates the checkpoint
    # directory itself, and rrea_video is the only nested capture parent.
    ssh(["mkdir", "-p", f"{dest}/capture/rrea_video"])
    plan = _restart_plan(
        lambda f: (capture / f).is_file(),
        (f"{chosen.as_posix()}/", f"{dest}/{chosen.name}/"),
        capture.as_posix(), f"{dest}/capture", str(source_run))
    for source, target in plan:
        _rsync(source, LOGIN + ":" + target)

    print(f"pushed {source_run} to {dest} (local copy untouched); continue it "
          "with submit_profiled_video.sh RUN_TAG=<run without 'scratch_'> "
          "--restart-checkpoint auto, see docs/RREA_RERUN_GUIDE.md#restart")


def run_local_shell(script: str) -> None:
    """Run a shell snippet on the Linux side, wherever this tool is running.

    On Windows the mux socket, rsync and the destination filesystem all live
    inside WSL, so the snippet has to execute there; on Linux it is just bash.
    """
    argv = in_wsl(["bash", "-c", script])
    if subprocess.run(argv).returncode != 0:
        raise SystemExit("transfer failed; re-run to resume where it stopped")


def watch(job_id: str, interval: int = 30, tail: int = 60) -> None:
    while True:
        state = text(["sacct", "-j", job_id, "-X", "-n", "-o", "State"])
        if state and "PENDING" not in state and "RUNNING" not in state:
            break
        print(f"  {job_id}: {state or 'submitted'}", flush=True)
        time.sleep(interval)
    print(f"STATE={state}")
    log = text(["bash", "-c",
                f"ls {BASE}/logs/*{job_id}*.out {BASE}/*{job_id}*.out "
                "2>/dev/null | head -1"])
    if log:
        print(f"LOG={log}")
        print(text(["tail", "-n", str(tail), log]))
    if "COMPLETED" not in state:
        raise SystemExit(1)


def cmd_watch(args: argparse.Namespace) -> None:
    watch(args.job_id, args.interval, args.tail)


def cmd_status(args: argparse.Namespace) -> None:
    """One-shot snapshot of jobs and their capture progress when available.

    Shows Slurm state, log/stderr tails and, when the log echoes OUT=<run dir>
    (the CPU capture sbatch does; slurm_rrea_gpu.sbatch does not), the tail of
    OUT/capture/rrea_reduced.csv. One remote round trip.
    """
    ids = args.job_ids
    script = f"""set -u
sacct -j {",".join(ids)} -X --format=JobID%12,JobName%22,State%12,Elapsed,End
squeue -j {",".join(ids)} --format='%.10i %.8T %.20S %.10M %R' 2>/dev/null
outs=""
for j in {" ".join(ids)}; do
    log=$(ls {BASE}/logs/*"$j"*.out {BASE}/*"$j"*.out 2>/dev/null | head -1)
    [ -n "$log" ] || continue
    echo "=== job $j log tail: $log ==="
    tail -n {args.tail} "$log"
    err="${{log%.out}}.err"
    [ -s "$err" ] && {{ echo "=== job $j stderr tail ==="; tail -n 20 "$err"; }}
    outs="$outs $(sed -n 's/^OUT=//p' "$log" | head -1)"
done
for out in $(printf '%s\\n' $outs | sort -u); do
    csv="$out/capture/rrea_reduced.csv"
    if [ -s "$csv" ]; then
        echo "=== capture progress: $csv ==="
        {{ head -1 "$csv"; tail -n 2 "$csv"; }} | cut -d, -f1-6
        echo "rows=$(wc -l < "$csv")"
    fi
done
exit 0
"""
    print(text(["bash", "-s"], stdin=script.encode()))


def cmd_cancel(args: argparse.Namespace) -> None:
    """scancel the jobs, then show the queue so the effect is visible."""
    out = text(["scancel", *args.job_ids])
    print(out or f"cancelled: {' '.join(args.job_ids)}")
    print(text(["squeue", "-u", "dsarria",
                "--format=%.10i %.25j %.8T %.10M %R"]))


def cmd_quota(args: argparse.Namespace) -> None:
    """Billing hours + disk/inode quota; the mandatory pre-submission check.

    dusage misbehaves under an inherited Python environment, so it runs with
    the Python/conda variables scrubbed.
    """
    print(text(["cost"]))
    print(text(["env", "-u", "PYTHONPATH", "-u", "PYTHONHOME",
                "-u", "CONDA_PREFIX", "-u", "CONDA_DEFAULT_ENV",
                "-u", "VIRTUAL_ENV", "dusage"]))


def head_archive() -> tuple[str, bytes]:
    """Archive committed HEAD with the embedded source-commit marker."""
    commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True,
                            text=True, check=True).stdout.strip()
    if subprocess.run(["git", "status", "--porcelain"], capture_output=True,
                      text=True, check=True).stdout.strip():
        print("warning: working tree dirty; archiving committed HEAD only",
              file=sys.stderr)
    tar = subprocess.run(
        ["git", "archive", "--format=tar", "HEAD"],
        capture_output=True, check=True).stdout
    payload = commit.encode()
    buffer = io.BytesIO(tar)
    with tarfile.open(fileobj=buffer, mode="a") as archive:
        marker = tarfile.TarInfo("CODEX_SOURCE_COMMIT")
        marker.size = len(payload)
        marker.mode = 0o644
        archive.addfile(marker, io.BytesIO(payload))
    return commit, buffer.getvalue()


def pinned_submodule(treeish: str, path: str) -> tuple[str, str]:
    """Return the fork URL and gitlink commit from one tree."""
    modules_text = subprocess.run(
        ["git", "show", f"{treeish}:.gitmodules"],
        capture_output=True, text=True, check=True).stdout
    modules = configparser.ConfigParser()
    modules.read_string(modules_text)
    fields = subprocess.run(
        ["git", "ls-tree", treeish, "--", path],
        capture_output=True, text=True, check=True).stdout.split()
    if len(fields) < 3 or fields[0] != "160000" or len(fields[2]) != 40:
        raise SystemExit(f"{path} is not a pinned submodule in committed HEAD")
    return modules[f'submodule "{path}"']["url"], fields[2]


def cmd_sync(args: argparse.Namespace) -> None:
    """Update the cluster repo copy (repo_amrex_latest) to committed HEAD.

    The tracked production tables travel with the source archive; they have no
    separate transfer step.  Files of the previous sync that this commit no
    longer tracks are removed; anything else in the copy is left alone.
    """
    commit, tar = head_archive()
    repo = f"{BASE}/repo_amrex_latest"
    script = f"""set -euo pipefail
export LC_ALL=C
tmp=$(mktemp /tmp/rrea_sync_XXXXXX.tar)
gzip -dc > "$tmp"
mkdir -p {repo}
cd {repo}
tar -tf "$tmp" | grep -v '/$' | sort > .rrea_sync_manifest.new
[[ ! -f .rrea_sync_manifest ]] \
|| comm -23 .rrea_sync_manifest .rrea_sync_manifest.new | xargs -r -d '\\n' rm -f --
tar -xf "$tmp"
mv .rrea_sync_manifest.new .rrea_sync_manifest
rm -f "$tmp"
"""
    text(["bash", "-c", script], stdin=gzip.compress(tar, 6))
    print(f"repo_amrex_latest -> {commit}")


def cmd_build(args: argparse.Namespace) -> None:
    commit, tar = head_archive()
    warpx_url, warpx_commit = pinned_submodule(commit, WARPX_SUBMODULE)
    amrex_url, amrex_commit = pinned_submodule(commit, AMREX_SUBMODULE)
    up = f"{BASE}/uploads/{commit}"
    warpx_src = f"{BASE}/upstream_git/davsar89-WarpX-{warpx_commit[:12]}"
    amrex_src = f"{BASE}/upstream_git/davsar89-AMReX-{amrex_commit[:12]}"
    # The pinned commit itself is fetched (a branch tip may have moved past
    # it); the build job checks that both checkouts are clean and pinned.
    fetch = ("git -C {0} rev-parse -q --verify HEAD >/dev/null 2>&1 || {{ git init -q {0} "
             "&& git -C {0} fetch -q --depth 1 {1} {2} && git -C {0} checkout -q FETCH_HEAD; }}")
    script = f"""set -euo pipefail
{fetch.format(warpx_src, shlex.quote(warpx_url), warpx_commit)}
{fetch.format(amrex_src, shlex.quote(amrex_url), amrex_commit)}
mkdir -p {up}
gzip -dc > {up}/rrea_source.tar
cd {BASE}
tar -xOf {up}/rrea_source.tar cluster/olivia/slurm_build_warpx_lto_only.sbatch \
| sbatch --parsable --export=ALL,\
RREA_SOURCE_ARCHIVE={up}/rrea_source.tar,\
WARPX_SRC={warpx_src},\
AMREX_SRC={amrex_src},\
EXPECTED_WARPX_COMMIT={warpx_commit},\
EXPECTED_AMREX_COMMIT={amrex_commit},\
RREA_INSTALL_PARENT={BASE}/opt"""
    job_id = text(["bash", "-c", script],
                  stdin=gzip.compress(tar, 6)).splitlines()[-1]
    print(f"commit={commit}")
    print(f"job={job_id}")
    if args.watch:
        watch(job_id)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("run", help="run a remote command")
    p.add_argument("command")
    p.set_defaults(fn=cmd_run)

    p = sub.add_parser("script", help="pipe a local script to remote bash -s")
    p.add_argument("file")
    p.add_argument("args", nargs=argparse.REMAINDER,
                   help="forwarded verbatim (options too) to the remote script as $1..")
    p.set_defaults(fn=cmd_script)

    p = sub.add_parser("jobs", help="queue + recent job history")
    p.add_argument("--days", type=int, default=2)
    p.set_defaults(fn=cmd_jobs)

    p = sub.add_parser("push", help="upload a file, gzip over the pipe")
    p.add_argument("local")
    p.add_argument("remote")
    p.set_defaults(fn=cmd_push)

    p = sub.add_parser("pull", help="download a file, gzip over the pipe")
    p.add_argument("remote")
    p.add_argument("local")
    p.set_defaults(fn=cmd_pull)

    p = sub.add_parser(
        "pull-capture",
        help="fetch a capture's compact analysis CSVs for local figures")
    p.add_argument("captures", nargs="*", help="capture directory names")
    p.add_argument(
        "--dest", type=Path,
        default=ROOT / "tmp" / "olivia_captures")
    p.add_argument("--list", action="store_true",
                   help="list the available captures and exit")
    p.set_defaults(fn=cmd_pull_capture)

    p = sub.add_parser(
        "pull-restart",
        help="fetch a checkpoint AND every artifact the driver needs to "
             "resume it here (including the frame stream)")
    p.add_argument("run", help="run name under runs/")
    p.add_argument("checkpoint", nargs="?", default="auto",
                   help="chk000000 name, or 'auto' for the newest COMPLETE one")
    p.add_argument(
        "--dest", default="~/rrea_runs",
        help="LINUX staging root (the run continues under a Linux MPI build, "
             "so keep it off /mnt/c); default ~/rrea_runs")
    p.set_defaults(fn=cmd_pull_restart)

    p = sub.add_parser(
        "push-restart",
        help="send a locally-continued run back to the cluster, complete "
             "enough to restart there")
    p.add_argument(
        "local_run",
        help="run dir holding chk*/ and capture/. It is read directly, so on "
             "Windows run this command itself inside WSL "
             "(wsl -e python3 scripts/olivia.py push-restart ...) -- the run "
             "lives on the Linux filesystem, not a drive letter")
    p.add_argument("run", help="destination run name under runs/")
    p.add_argument("checkpoint", nargs="?", default="auto",
                   help="chk000000 name, or 'auto' for the newest COMPLETE one")
    p.set_defaults(fn=cmd_push_restart)

    p = sub.add_parser("watch", help="poll a Slurm job until done, tail its log")
    p.add_argument("job_id")
    p.add_argument("--interval", type=int, default=30)
    p.add_argument("--tail", type=int, default=60)
    p.set_defaults(fn=cmd_watch)

    p = sub.add_parser(
        "status", help="one-shot job state + log tails + capture progress")
    p.add_argument("job_ids", nargs="+")
    p.add_argument("--tail", type=int, default=15)
    p.set_defaults(fn=cmd_status)

    p = sub.add_parser("cancel", help="scancel jobs, then show the queue")
    p.add_argument("job_ids", nargs="+")
    p.set_defaults(fn=cmd_cancel)

    p = sub.add_parser(
        "quota", help="cost + dusage; the mandatory pre-submission check")
    p.set_defaults(fn=cmd_quota)

    p = sub.add_parser(
        "sync", help="update the cluster repo copy to committed HEAD")
    p.set_defaults(fn=cmd_sync)


    p = sub.add_parser("build", help="archive HEAD, upload, submit the build")
    p.add_argument("--watch", action="store_true")
    p.set_defaults(fn=cmd_build)
    return parser


def main() -> int:
    args = build_parser().parse_args()
    ensure_socket()
    args.fn(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
