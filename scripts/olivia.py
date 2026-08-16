"""The one helper for OLIVIA remote work over the persistent mux socket.

Every session task -- running commands, checking Slurm, moving files, building
the engine -- goes through this tool; do not hand-write per-task ssh/scp
scripts.  Authentication comes exclusively from the pre-established
ControlMaster socket (open it from the POWERSHELL tool first, see SOCKET_HELP);
this tool never handles credentials.  All transfers are gzip-compressed in the
stream because the link is slow.

    python scripts/olivia.py jobs                 # queue + recent history
    python scripts/olivia.py run "sacct -j 123"   # one remote command
    python scripts/olivia.py script steps.sh      # local script via bash -s
    python scripts/olivia.py push local remote    # compressed upload
    python scripts/olivia.py pull remote local    # compressed download
    python scripts/olivia.py pull-capture NAME  # figure CSVs of a capture
    python scripts/olivia.py watch 1635159        # poll a job, tail its log
    python scripts/olivia.py status 1635398 ...   # state + logs + run progress
    python scripts/olivia.py cancel 1635398 ...   # scancel + remaining queue
    python scripts/olivia.py quota                # cost + dusage (clean env)
    python scripts/olivia.py sync                 # repo_amrex_latest <- HEAD
    python scripts/olivia.py push-tables          # the bundle, which sync omits
    python scripts/olivia.py build [--watch]      # archive HEAD -> sbatch

Chained production captures submit through the versioned remote-side script
(`script cluster/olivia/submit_profiled_video_chain.sh KEY=VALUE...`); the
recipe lives in docs/RREA_RERUN_GUIDE.md.  Run `quota` before submitting.

`build` archives committed HEAD (never the working tree) with the embedded
CODEX_SOURCE_COMMIT marker, uploads it, verifies the digest remotely, extracts
to sources/rrea_cd_<sha>/, and submits the pinned-upstream build sbatch.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import os
import shlex
import subprocess
import sys
import tarfile
import time
from pathlib import Path

SOCKET = "/tmp/codex_olivia_dsarria_mux"
LOGIN = "dsarria@olivia.sigma2.no"
sys.path.insert(0, str(Path(__file__).resolve().parent))
import rrea_run_support  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
BASE = "/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke"
TABLE_BUNDLE = "rrea_transport_tables/schema6/production"
WARPX_SRC = f"{BASE}/upstream_git/WarpX-26.06-8f3ee117692d"
AMREX_SRC = f"{BASE}/upstream_git/AMReX-26.06-bf15fdce5209"
SOCKET_HELP = (
    "OLIVIA control socket is not live and could not be reopened "
    "automatically.  Open it from a Windows-side shell (never git-bash -- it "
    "rewrites the socket path and reports a live socket as dead); the env var "
    "must be set INSIDE WSL because Windows environment does not cross the "
    "WSL boundary:\n"
    "  wsl -e env OLIVIA_TOTP_AUTOMATED=1 bash scripts/olivia_open_socket.sh")


def ssh(args: list[str], *, stdin: bytes | None = None,
        check: bool = True) -> subprocess.CompletedProcess:
    """One remote command over the shared socket, arguments as a list.

    ssh joins its command words with spaces and the remote shell re-splits
    them, so each argument is quoted here to keep list semantics end to end.
    """
    base = ["ssh", "-S", SOCKET, "-o", "ProxyCommand=false",
            "-o", "BatchMode=yes", LOGIN]
    if sys.platform == "win32":
        base = ["wsl", "-e", *base]
    proc = subprocess.run(base + [" ".join(shlex.quote(a) for a in args)],
                          input=stdin, capture_output=True)
    if check and proc.returncode != 0:
        sys.stderr.write(proc.stderr.decode("utf-8", "replace")[-2000:])
        raise SystemExit(
            f"remote command failed ({proc.returncode}): {' '.join(args)[:200]}")
    return proc


def text(args: list[str], *, stdin: bytes | None = None) -> str:
    return ssh(args, stdin=stdin).stdout.decode("utf-8", "replace").strip()


def socket_is_live() -> bool:
    return ssh(["true"], check=False).returncode == 0


def ensure_socket() -> None:
    """Reopen the mux socket automatically when it has dropped.

    Runs the opener in the session-authorized automated-TOTP mode (the opener
    exits 0 immediately when the socket is already usable). Must be invoked
    from a Windows-side process, never git-bash, so the WSL socket path
    survives untranslated.
    """
    if socket_is_live():
        return
    opener = Path(__file__).resolve().with_name("olivia_open_socket.sh")
    # The automated-TOTP flag must be set inside WSL: Windows-side environment
    # does not cross the WSL boundary, and without it the opener blocks
    # forever on an interactive TOTP prompt.
    cmd = ["env", "OLIVIA_TOTP_AUTOMATED=1", "bash", opener.name]
    if sys.platform == "win32":
        cmd = ["wsl", "-e", *cmd]
    try:
        opened = subprocess.run(cmd, cwd=opener.parent,
                                timeout=240).returncode == 0
    except subprocess.TimeoutExpired:
        opened = False
    if not (opened and socket_is_live()):
        raise SystemExit(SOCKET_HELP)


def cmd_run(args: argparse.Namespace) -> None:
    print(text(["bash", "-c", args.command]))


MANIFEST_SHA_KEY = "PROFILED_INTERACTION_MANIFEST_SHA256"


def cmd_script(args: argparse.Namespace) -> None:
    # Every capture and campaign submission comes through here and must pin the
    # manifest digest, so this is the one choke point where a stale bundle can
    # be refused while it is still free to refuse.  `=auto` resolves to the
    # verified digest, so nobody hand-copies 64 hex characters from a stale
    # source and thereby proves only that the cluster agrees with itself.
    forwarded = []
    for arg in args.args:
        key, sep, value = arg.partition("=")
        if sep and key == MANIFEST_SHA_KEY:
            current = require_current_tables()
            if value not in (current, "auto"):
                raise SystemExit(
                    f"{MANIFEST_SHA_KEY}={value} is not the current bundle "
                    f"({current}); pass =auto instead of a copied digest")
            arg = f"{key}={current}"
        forwarded.append(arg)
    with open(args.file, "rb") as handle:
        # Strip CR before piping: remote bash reads this on stdin, so a CRLF
        # working copy makes `set -euo pipefail` arrive as `pipefail\r` and
        # die with "invalid option name" -- 20 lines before anything runs.
        # .gitattributes pins the tree to eol=lf and git normalises on commit,
        # so the committed script and the synced cluster copy are always fine;
        # only a locally rewritten file on Windows can carry CRs here, and it
        # looks CLEAN to `git status` because text=auto normalises on read.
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


# Exactly what compute_rrea_optical_emissions.optical_series reads.
CAPTURE_ANALYSIS_FILES = (
    "rrea_reduced.csv",
    "rrea_video/particle_moments.csv",
    "rrea_video/video_capture_metadata.json",
)
# Side-cars the FIGURES read that not every capture has: current_profile.csv
# is absent from pre-B3 runs, and photon_band_series.csv exists only after
# extract_rrea_band_series.py has been run on the capture host.  They
# were left out because a missing file fails the remote tar outright, so both
# had to be fetched by hand with `pull` -- a step easy to forget, and the
# figure then silently draws a panel's worth of nothing.  Probe, then fetch
# whichever exist.
CAPTURE_OPTIONAL_FILES = (
    "rrea_video/current_profile.csv",
    "rrea_video/photon_band_series.csv",
    "rrea_video/electron_band_series.csv",
)


def cmd_pull_capture(args: argparse.Namespace) -> None:
    """Pull captures' compact analysis files so figures redraw without a rerun.

    Only these few small files per capture are read by the plotting
    scripts; the large per-step mesh trees are never touched.  One remote
    tar stream per capture, gzipped on the remote side (rrea_reduced.csv is
    tens of MB of text and compresses ~10x on this slow link).  Fixed remote
    argument list: capture names cannot be interpolated into a shell command,
    and the optional side-cars are selected by probing, not by letting a
    shell glob decide.
    """
    if args.list:
        print(ssh(["ls", f"{BASE}/runs"]).stdout.decode("utf-8", "replace"))
        return
    for capture in args.captures:
        # The launcher writes into a capture/ subdirectory, but some older
        # runs kept the CSVs at the run root; accept either, never guess.
        remote_dir = None
        for candidate in (f"{BASE}/runs/{capture}/capture",
                          f"{BASE}/runs/{capture}"):
            probe = ssh(["test", "-f", f"{candidate}/rrea_reduced.csv"],
                        check=False)
            if probe.returncode == 0:
                remote_dir = candidate
                break
        if remote_dir is None:
            raise SystemExit(
                f"no rrea_reduced.csv under {BASE}/runs/{capture} (or its "
                f"capture/ subdirectory); check the name with --list")
        # `test -f` answers 1 for "absent"; ssh itself answers 255 when the
        # transport fails (dropped mux socket, unreachable host).  Treating
        # every nonzero code as "absent" would let a transient network fault
        # quietly produce a capture with no side-cars and a figure drawing a
        # panel's worth of nothing -- the exact failure this block prevents.
        present = []
        for name in CAPTURE_OPTIONAL_FILES:
            probe = ssh(["test", "-f", f"{remote_dir}/{name}"], check=False)
            if probe.returncode == 0:
                present.append(name)
            elif probe.returncode != 1:
                raise SystemExit(
                    f"{capture}: probing {name} failed with ssh exit "
                    f"{probe.returncode} (not a missing file); refusing to "
                    "pull a capture whose side-cars are unknown")
        for name in CAPTURE_OPTIONAL_FILES:
            if name not in present:
                print(f"{capture}: no {name} (not fetched)")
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
        archive = dest / "_fetch.tar.gz"
        archive.write_bytes(result.stdout)
        with tarfile.open(archive) as tar:
            tar.extractall(dest, filter="data")
        archive.unlink()
        missing = sorted(
            f for f in CAPTURE_ANALYSIS_FILES if not (dest / f).exists())
        if missing:
            raise SystemExit(f"{capture}: incomplete fetch, missing {missing}")
        size = sum((dest / f).stat().st_size for f in CAPTURE_ANALYSIS_FILES)
        print(f"{capture}: {size/1e6:.1f} MB uncompressed "
              f"({len(result.stdout)/1e6:.1f} MB transferred) -> {dest}")


def capture_progress(job_id: str) -> tuple[int, float] | None:
    """Latest (step, simulated time) of a capture job, from its reduced CSV."""
    script = f"""log=$(ls {BASE}/logs/*{job_id}*.out {BASE}/*{job_id}*.out 2>/dev/null | head -1)
[ -n "$log" ] || exit 0
out=$(sed -n 's/^OUT=//p' "$log" | head -1)
[ -n "$out" ] && [ -s "$out/capture/rrea_reduced.csv" ] || exit 0
tail -1 "$out/capture/rrea_reduced.csv" | cut -d, -f1,2"""
    line = text(["bash", "-s"], stdin=script.encode())
    try:
        step, time_s = line.split(",")[:2]
        return int(step), float(time_s)
    except ValueError:
        return None


def watch(job_id: str, interval: int = 30, tail: int = 60,
          until_time_s: float | None = None) -> None:
    while True:
        state = text(["sacct", "-j", job_id, "-X", "-n", "-o", "State"])
        if state and "PENDING" not in state and "RUNNING" not in state:
            break
        progress = capture_progress(job_id) if until_time_s is not None else None
        if progress is not None:
            step, time_s = progress
            print(f"  {job_id}: {state} step={step} t={time_s:.4g} s", flush=True)
            if time_s >= until_time_s:
                print(f"REACHED t={time_s:.4g} s >= {until_time_s:.4g} s")
                return
        else:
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
    watch(args.job_id, args.interval, args.tail, args.until_time_s)


def cmd_status(args: argparse.Namespace) -> None:
    """One-shot snapshot of jobs and, for capture legs, their run progress.

    Works for any sbatch whose log echoes an OUT=<run dir> line (all capture
    launchers do): shows Slurm state, log/stderr tails, and the tail of the
    run's reduced diagnostics CSV. One remote round trip.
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


def cmd_cat(args: argparse.Namespace) -> None:
    """Print remote files (absolute paths, or relative to BASE).

    The one primitive for run-dir inspection -- command.json, audits,
    logs -- instead of ad-hoc remote scripts.
    """
    for path in args.paths:
        remote = path if path.startswith("/") else f"{BASE}/{path}"
        print(text(["cat", remote]))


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


def head_archive() -> tuple[str, bytes, str]:
    """Archive committed HEAD with the embedded source-commit marker."""
    commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True,
                            text=True, check=True).stdout.strip()
    if subprocess.run(["git", "status", "--porcelain"], capture_output=True,
                      text=True, check=True).stdout.strip():
        print("warning: working tree dirty; archiving committed HEAD only",
              file=sys.stderr)
    tar = subprocess.run(
        ["git", "archive", "--format=tar",
         f"--add-virtual-file=CODEX_SOURCE_COMMIT:{commit}", "HEAD"],
        capture_output=True, check=True).stdout
    return commit, tar, hashlib.sha256(tar).hexdigest()


def cmd_sync(args: argparse.Namespace) -> None:
    """Update the cluster repo copy (repo_amrex_latest) to committed HEAD.

    Extract-over replaces only tracked files; the untracked frozen table
    bundle under repo_amrex_latest/rrea_transport_tables/ stays in place.
    """
    commit, tar, digest = head_archive()
    repo = f"{BASE}/repo_amrex_latest"
    script = f"""set -euo pipefail
tmp=$(mktemp /tmp/rrea_sync_XXXXXX.tar)
gzip -dc > "$tmp"
echo "{digest}  $tmp" | sha256sum -c - >&2
mkdir -p {repo}
tar -xf "$tmp" -C {repo}
rm -f "$tmp"
cat {repo}/CODEX_SOURCE_COMMIT"""
    marker = text(["bash", "-c", script],
                  stdin=gzip.compress(tar, 6)).splitlines()[-1]
    if marker != commit:
        raise SystemExit(f"sync marker mismatch: {marker} != {commit}")
    print(f"repo_amrex_latest -> {commit}")
    # sync is exactly where the illusion of freshness forms: it replaces the
    # tracked tree and leaves the untracked bundle alone, silently.  Say so.
    if remote_manifest_sha256() != local_manifest_sha256():
        print("cluster transport bundle is STALE and sync does not carry it; "
              "run: python scripts/olivia.py push-tables", file=sys.stderr)


def local_manifest_sha256() -> str:
    """This checkout's bundle digest, refused unless it is the tracked one.

    Comparing the laptop's bundle to the cluster's would only prove the two
    agree -- the same self-referential shape one layer up.  The tracked
    constant is the authority everywhere, so a local bundle that drifted from
    it never gets uploaded, never resolves `=auto`, and never satisfies a
    pre-submit gate.
    """
    digest = hashlib.sha256(
        (ROOT / TABLE_BUNDLE / "manifest.json").read_bytes()).hexdigest()
    if digest != rrea_run_support.DEFAULT_MANIFEST_SHA256:
        raise SystemExit(
            "this checkout's transport bundle is not the one it expects:\n"
            f"  tracked  {rrea_run_support.DEFAULT_MANIFEST_SHA256}\n"
            f"  on disk  {digest}\n"
            "install the matching bundle, or update DEFAULT_MANIFEST_SHA256 in "
            "scripts/rrea_run_support.py in the commit that installs a new one.")
    return digest


def remote_manifest_sha256() -> str:
    """The digest of the bundle the cluster would actually load, or 'missing'."""
    out = text(["bash", "-c",
                f"sha256sum {BASE}/repo_amrex_latest/{TABLE_BUNDLE}/manifest.json"
                f" 2>/dev/null || echo missing"])
    return out.split()[0] if out.split() else "missing"


def require_current_tables() -> str:
    """Refuse to submit anything while the cluster bundle is not this one.

    The bundle is untracked, and `sync` extracts a git archive over tracked
    files only -- so the cluster keeps whatever bundle it has across any
    number of commits, and did exactly that for an unknown span before
    2026-07-30.  Nothing downstream notices in time.  The native smokes
    validate whichever bundle they load, so a build against a stale one
    reports NATIVE_SMOKES_PASSED and means nothing; a capture pins a digest
    but only discovers the mismatch after it has been queued and charged.
    Both failures are recoverable only by spending again, so refuse here,
    before anything is submitted.
    """
    local = local_manifest_sha256()
    remote = remote_manifest_sha256()
    if remote != local:
        raise SystemExit(
            "cluster transport bundle is not this checkout's:\n"
            f"  local  {local}\n"
            f"  remote {remote}\n"
            "run: python scripts/olivia.py push-tables")
    return local


def cmd_push_tables(args: argparse.Namespace) -> None:
    """Upload the frozen table bundle, which git deliberately does not carry.

    `sync` extracts over tracked files only, so a regenerated bundle never
    reaches the cluster with it and the cluster silently keeps running the
    previous one.  Replace rather than extract-over: a bundle that dropped
    artifacts would otherwise keep the old ones beside the new manifest, and
    manifest.json being the sole inventory is the whole point.  The swap is
    gated on the manifest digest, so a truncated transfer leaves the working
    bundle untouched.
    """
    local = ROOT / TABLE_BUNDLE
    digest = local_manifest_sha256()
    if remote_manifest_sha256() == digest:
        print(f"cluster bundle already current: {digest}")
        return
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode="w") as archive:
        archive.add(local, arcname=".")
    payload = gzip.compress(buffer.getvalue(), 6)
    dest = f"{BASE}/repo_amrex_latest/{TABLE_BUNDLE}"
    print(f"{local}: {buffer.tell() / 1e6:.0f} MB -> {len(payload) / 1e6:.0f} MB gzipped")
    script = f"""set -euo pipefail
staging={dest}.incoming
rm -rf "$staging" && mkdir -p "$staging"
gzip -dc | tar -xf - -C "$staging"
echo "{digest}  $staging/manifest.json" | sha256sum -c - >&2
rm -rf {dest} && mv "$staging" {dest}
du -sh {dest}"""
    print(text(["bash", "-c", script], stdin=payload).strip())
    print(f"manifest.json {digest}")


def cmd_build(args: argparse.Namespace) -> None:
    # The build's smokes load RREA_SMOKE_TABLE_MANIFEST from the persistent
    # repo_amrex_latest copy, which sync never replaces.  Gate before submit.
    require_current_tables()
    commit, tar, digest = head_archive()
    up = f"{BASE}/uploads/{commit}"
    src = f"{BASE}/sources/rrea_cd_{commit}"
    script = f"""set -euo pipefail
mkdir -p {up} {src}
gzip -dc > {up}/rrea_source.tar
printf '%s\\n' {digest} > {up}/rrea_source.tar.sha256
echo "{digest}  {up}/rrea_source.tar" | sha256sum -c - >&2
tar -xf {up}/rrea_source.tar -C {src}
[ "$(cat {src}/CODEX_SOURCE_COMMIT)" = "{commit}" ] || {{ echo marker mismatch >&2; exit 1; }}
cd {BASE}
sbatch --parsable --export=ALL,\
RREA_SOURCE_ARCHIVE={up}/rrea_source.tar,\
RREA_SOURCE_ARCHIVE_SHA256_FILE={up}/rrea_source.tar.sha256,\
WARPX_SRC={WARPX_SRC},\
AMREX_SRC={AMREX_SRC},\
RREA_INSTALL_PARENT={BASE}/opt,\
RREA_SMOKE_TABLE_MANIFEST={BASE}/repo_amrex_latest/rrea_transport_tables/schema6/production/manifest.json \
{src}/cluster/olivia/slurm_build_warpx_lto_only.sbatch"""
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
    p.add_argument("args", nargs="*",
                   help="forwarded to the remote script as $1..")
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

    p = sub.add_parser("watch", help="poll a Slurm job until done, tail its log")
    p.add_argument("job_id")
    p.add_argument("--interval", type=int, default=30)
    p.add_argument("--tail", type=int, default=60)
    p.add_argument(
        "--until-time-s", type=float, default=None,
        help="also return once the job's capture passes this simulated time")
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
        "cat", help="print remote files (absolute, or relative to BASE)")
    p.add_argument("paths", nargs="+")
    p.set_defaults(fn=cmd_cat)

    p = sub.add_parser(
        "quota", help="cost + dusage; the mandatory pre-submission check")
    p.set_defaults(fn=cmd_quota)

    p = sub.add_parser(
        "sync", help="update the cluster repo copy to committed HEAD")
    p.set_defaults(fn=cmd_sync)

    p = sub.add_parser(
        "push-tables",
        help="upload the frozen table bundle; sync does not carry it")
    p.set_defaults(fn=cmd_push_tables)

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
