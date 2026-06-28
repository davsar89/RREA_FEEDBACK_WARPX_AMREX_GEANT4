# OLIVIA Command Workflow Notes

These notes capture the non-sensitive command patterns that worked from the
Windows/WSL workspace during the 2026-06-23 WarpX/Gourbin OLIVIA smoke work.
They are intentionally separate from `REMOTE_OLIVIA.md` and the ignored TOTP
guide. Do not add passwords, QR payloads, TOTP secrets, or live TOTP codes here.

## Read First

Before connecting to OLIVIA, also read:

```text
docs/OLIVIA_SSH_TOTP_GUIDE.md
docs/OLIVIA_CONNECTION_AND_2FA.md
REMOTE_OLIVIA.md
```

Use the sensitive local notes only to establish authentication. Use this file
for repeatable command shapes after the ControlMaster socket exists.

## Reliable Direct Commands

Once the ControlMaster socket is open at
`/tmp/codex_olivia_dsarria_mux`, prefer direct `wsl -e ssh` and
`wsl -e scp` commands from PowerShell:

```powershell
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes dsarria@olivia.sigma2.no hostname
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes dsarria@olivia.sigma2.no date
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes dsarria@olivia.sigma2.no squeue -j JOBID
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes dsarria@olivia.sigma2.no sacct -j JOBID --format=JobID,JobName,State,Elapsed,MaxRSS,ReqMem,AllocCPUS,NNodes,ExitCode -P
```

The WSL warning `Failed to mount D:\, see dmesg for more details` has appeared
during OLIVIA work and was harmless when the command itself succeeded.

## Patterns To Avoid

Avoid nested `wsl -e bash -lc` commands that contain remote quoted pipelines,
redirection, loops, or several `&&` steps. During Milestone C smoke work, this
kind of nesting mangled a source-copy command and printed remote environment
text instead of extracting the archive.

If a remote operation needs shell logic, write a small local script, copy it
with `scp`, and run that script on OLIVIA through the ControlMaster socket.
Keep login-node scripts light: file movement, source setup, `cost`, `sbatch`,
`squeue`, `sacct`, and log inspection only.

Avoid fancy `squeue -o ...` formatting through PowerShell/WSL unless it is
inside a copied remote script. Plain `squeue -j JOBID` was the reliable
monitoring form. The `sacct --format=... -P` form above worked as a direct
command.

## Askpass Encoding

Write temporary askpass/helper scripts as UTF-8 without BOM. A helper that
starts with a BOM can fail in surprising ways; in one session SSH tried to run a
Python askpass helper as a shell script because the first bytes were not `#!`.

If writing a helper from PowerShell, use a no-BOM encoding and verify the first
bytes are `23 21` before relying on it:

```powershell
[System.IO.File]::WriteAllText($tmpPath, $scriptText, [System.Text.UTF8Encoding]::new($false))
```

## Source Copy Recipe

Use `git archive HEAD` rather than `rsync` or copying the working tree. This
keeps ignored secrets, build outputs, and unrelated untracked root patch files
out of the OLIVIA copy.

```powershell
$commit = git rev-parse --short HEAD
$archive = "$env:TEMP\warpx_head_$commit.tar"
$remoteRoot = "/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke"
git archive --format=tar --output=$archive HEAD

wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes dsarria@olivia.sigma2.no mkdir -p "$remoteRoot/upload"
wsl -e scp -o ControlPath=/tmp/codex_olivia_dsarria_mux -o BatchMode=yes $archive "dsarria@olivia.sigma2.no:$remoteRoot/upload/warpx_head.tar"
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes dsarria@olivia.sigma2.no rm -rf "$remoteRoot/repo_amrex_latest.tmp"
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes dsarria@olivia.sigma2.no mkdir -p "$remoteRoot/repo_amrex_latest.tmp"
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes dsarria@olivia.sigma2.no tar -xf "$remoteRoot/upload/warpx_head.tar" -C "$remoteRoot/repo_amrex_latest.tmp"
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes dsarria@olivia.sigma2.no rm -rf "$remoteRoot/repo_amrex_latest"
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes dsarria@olivia.sigma2.no mv "$remoteRoot/repo_amrex_latest.tmp" "$remoteRoot/repo_amrex_latest"
```

For a source commit marker, write a local UTF-8 file and copy it instead of
using remote redirection:

```powershell
$commit = git rev-parse --short HEAD
$marker = "$env:TEMP\CODEX_SOURCE_COMMIT"
[System.IO.File]::WriteAllText($marker, "$commit`n", [System.Text.UTF8Encoding]::new($false))
wsl -e scp -o ControlPath=/tmp/codex_olivia_dsarria_mux -o BatchMode=yes $marker "dsarria@olivia.sigma2.no:$remoteRoot/repo_amrex_latest/CODEX_SOURCE_COMMIT"
```

## Cost Snapshot Recipe

Always run `cost` before meaningful Slurm submissions. For evidence, capture the
output locally, write a UTF-8 no-BOM snapshot, and copy it to OLIVIA. This avoids
fragile remote redirection through nested quotes.

```powershell
$remoteRoot = "/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke"
$costText = wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes dsarria@olivia.sigma2.no cost
$costPath = "$env:TEMP\olivia_cost_snapshot.txt"
[System.IO.File]::WriteAllText($costPath, ($costText -join "`n") + "`n", [System.Text.UTF8Encoding]::new($false))
wsl -e scp -o ControlPath=/tmp/codex_olivia_dsarria_mux -o BatchMode=yes $costPath "dsarria@olivia.sigma2.no:$remoteRoot/evidence/olivia_cost_snapshot.txt"
```

## Slurm Rules

Use Slurm for OLIVIA builds and simulations:

```powershell
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes dsarria@olivia.sigma2.no sbatch --parsable /path/to/job.sbatch
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes dsarria@olivia.sigma2.no squeue -j JOBID
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes dsarria@olivia.sigma2.no sacct -j JOBID --format=JobID,JobName,State,Elapsed,MaxRSS,ReqMem,AllocCPUS,NNodes,ExitCode -P
```

Do not run expensive WarpX builds or simulations as long foreground jobs on the
login node.
