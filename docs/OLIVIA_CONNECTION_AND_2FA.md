# Olivia Connection And 2FA Runbook

This file is for future local/Codex sessions that need to reconnect to Olivia,
monitor jobs, or submit the Geant4 stage-2 work. It intentionally does not
contain the Olivia password, decoded TOTP secret, or live 2FA codes.

## Local Secret Files

The local project directory currently contains these ignored files:

- `REMOVE_OLIVIA.md`: local Olivia login notes, including a `password:` line.
- `QR_olivia_ssh.jpg`: Google Authenticator export QR for the Olivia/NRIS TOTP.

These are ignored by `.gitignore` and must not be committed, uploaded to online
QR decoders, or included in shareable bundles.

Windows project path:

```powershell
F:\GEANT4\GTB_CORSIKA_GEANT4\two_stage_corsika_geant4_rrea
```

WSL path for the same directory:

```bash
/mnt/f/GEANT4/GTB_CORSIKA_GEANT4/two_stage_corsika_geant4_rrea
```

## Olivia Basics

```bash
OLIVIA_USER=dsarria
OLIVIA_HOST=olivia.sigma2.no
OLIVIA_LOGIN="${OLIVIA_USER}@${OLIVIA_HOST}"
OLIVIA_PROJECT=/cluster/projects/nn9526k/two_stage_corsika_geant4_rrea_e0_100
OLIVIA_ACCOUNT=nn9526k
G4_SETUP=/cluster/projects/nn9526k/GEANT4/geant4/geant4_install_10.07.p04/bin/geant4.sh
```

Use `/cluster/projects/nn9526k` for project data on Olivia.

## First-Time WSL Setup

Install a local QR decoder inside WSL:

```bash
sudo apt update
sudo apt install -y zbar-tools
```

Check that the QR can be decoded locally:

```bash
cd /mnt/f/GEANT4/GTB_CORSIKA_GEANT4/two_stage_corsika_geant4_rrea
zbarimg -q --raw QR_olivia_ssh.jpg | head -c 40
echo
```

Expected shape is usually:

```text
otpauth-migration://offline?data=...
```

Do not paste the full QR payload into chat or a public log.

## Noninteractive SSH Helper

This helper lets a future session open an SSH ControlMaster socket without
manually typing the static password or a 6-digit TOTP. It reads the local
ignored files and prints only the answer requested by SSH.

Important: classify `one-time`, `OATH`, `OTP`, etc. before generic `password`.
Olivia's 2FA prompt contains the phrase `One-time password`, so checking
`password` first returns the wrong secret.

From PowerShell, create the helper inside WSL:

```powershell
wsl -e bash -lc @'
set -euo pipefail
cat > /tmp/olivia_askpass.py <<'PY'
#!/usr/bin/env python3
import base64
import hashlib
import hmac
import os
import struct
import subprocess
import sys
import time
from pathlib import Path
from urllib.parse import parse_qs, urlparse

PROJECT = Path(os.environ.get(
    "OLIVIA_LOCAL_PROJECT",
    "/mnt/f/GEANT4/GTB_CORSIKA_GEANT4/two_stage_corsika_geant4_rrea",
))
PASSWORD_FILE = Path(os.environ.get("OLIVIA_PASSWORD_FILE", str(PROJECT / "REMOVE_OLIVIA.md")))
QR_FILE = Path(os.environ.get("OLIVIA_QR_FILE", str(PROJECT / "QR_olivia_ssh.jpg")))
LABEL_HINT = os.environ.get("OLIVIA_TOTP_LABEL_CONTAINS", "NRIS").lower()

def read_password():
    text = PASSWORD_FILE.read_text(encoding="utf-8", errors="replace")
    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        normalized = line.lstrip("-* ").strip().lower()
        if normalized.startswith("password"):
            key, sep, value = line.partition(":")
            if not sep:
                key, sep, value = line.partition("=")
            if sep and value.strip():
                return value.strip().strip("`\"'")
    raise SystemExit(f"No password line found in {PASSWORD_FILE}")

def read_varint(buf, i):
    result = 0
    shift = 0
    while True:
        b = buf[i]
        i += 1
        result |= (b & 0x7F) << shift
        if not (b & 0x80):
            return result, i
        shift += 7

def read_fields(buf):
    i = 0
    fields = []
    while i < len(buf):
        key, i = read_varint(buf, i)
        field_no = key >> 3
        wire_type = key & 7
        if wire_type == 0:
            value, i = read_varint(buf, i)
        elif wire_type == 1:
            value = buf[i:i + 8]
            i += 8
        elif wire_type == 2:
            length, i = read_varint(buf, i)
            value = buf[i:i + length]
            i += length
        elif wire_type == 5:
            value = buf[i:i + 4]
            i += 4
        else:
            raise ValueError(f"Unsupported protobuf wire type: {wire_type}")
        fields.append((field_no, wire_type, value))
    return fields

def parse_otp_parameters(blob):
    item = {
        "secret": None,
        "name": "",
        "issuer": "",
        "algorithm": 1,
        "digits": 1,
        "type": 2,
    }
    for field_no, wire_type, value in read_fields(blob):
        if field_no == 1:
            item["secret"] = value
        elif field_no == 2:
            item["name"] = value.decode("utf-8", errors="replace")
        elif field_no == 3:
            item["issuer"] = value.decode("utf-8", errors="replace")
        elif field_no == 4:
            item["algorithm"] = value
        elif field_no == 5:
            item["digits"] = value
        elif field_no == 6:
            item["type"] = value
    return item

def qr_text():
    return subprocess.check_output(
        ["zbarimg", "-q", "--raw", str(QR_FILE)],
        text=True,
        stderr=subprocess.DEVNULL,
    ).strip()

def base32_secret(secret_text):
    clean = secret_text.replace(" ", "").upper()
    clean += "=" * (-len(clean) % 8)
    return base64.b32decode(clean)

def totp_secret_from_qr():
    text = qr_text()
    start = text.find("otpauth")
    if start == -1:
        raise SystemExit("QR decode did not contain an otpauth URL")
    url = text[start:].split()[0]
    parsed = urlparse(url)

    if parsed.scheme == "otpauth" and parsed.netloc == "totp":
        qs = parse_qs(parsed.query)
        return base32_secret(qs["secret"][0]), 6, hashlib.sha1

    if parsed.scheme != "otpauth-migration":
        raise SystemExit(f"Unsupported OTP QR scheme: {parsed.scheme}")

    data = parse_qs(parsed.query)["data"][0]
    payload = base64.urlsafe_b64decode(data + "=" * (-len(data) % 4))
    candidates = []
    for field_no, wire_type, value in read_fields(payload):
        if field_no == 1:
            item = parse_otp_parameters(value)
            if item["type"] == 2 and item["secret"]:
                candidates.append(item)
    if not candidates:
        raise SystemExit("No TOTP account found in migration QR")

    selected = candidates[0]
    for item in candidates:
        label = f"{item.get('issuer', '')} {item.get('name', '')}".lower()
        if LABEL_HINT and LABEL_HINT in label:
            selected = item
            break

    algos = {
        0: hashlib.sha1,
        1: hashlib.sha1,
        2: hashlib.sha256,
        3: hashlib.sha512,
        4: hashlib.md5,
    }
    digit_counts = {0: 6, 1: 6, 2: 8}
    return (
        selected["secret"],
        digit_counts.get(selected["digits"], 6),
        algos.get(selected["algorithm"], hashlib.sha1),
    )

def hotp(secret, counter, digits, digest):
    msg = struct.pack(">Q", counter)
    hs = hmac.new(secret, msg, digest).digest()
    offset = hs[-1] & 0x0F
    code_int = (
        ((hs[offset] & 0x7F) << 24)
        | (hs[offset + 1] << 16)
        | (hs[offset + 2] << 8)
        | hs[offset + 3]
    )
    return str(code_int % (10 ** digits)).zfill(digits)

def totp():
    secret, digits, digest = totp_secret_from_qr()
    return hotp(secret, int(time.time()) // 30, digits, digest)

def main():
    prompt = " ".join(sys.argv[1:]).lower()
    if any(word in prompt for word in ("one-time", "oath", "otp", "totp", "verification", "authenticator", "token")):
        print(totp())
    elif "password" in prompt:
        print(read_password())
    else:
        print("")

if __name__ == "__main__":
    main()
PY
chmod 700 /tmp/olivia_askpass.py
'@
```

## Open A Reusable SSH Control Socket

Use a ControlMaster socket so subsequent commands do not repeatedly consume
new TOTP codes.

```powershell
wsl -e bash -lc @'
set -euo pipefail
sock=/tmp/codex_olivia_dsarria_mux
rm -f "$sock"
export SSH_ASKPASS=/tmp/olivia_askpass.py
export SSH_ASKPASS_REQUIRE=force
export DISPLAY=:0
setsid ssh -fN -M -S "$sock" \
  -o ControlPersist=8h \
  -o StrictHostKeyChecking=accept-new \
  -o PreferredAuthentications=keyboard-interactive,password \
  -o PubkeyAuthentication=no \
  dsarria@olivia.sigma2.no
echo "Opened $sock"
'@
```

If authentication fails, wait for the next 30-second TOTP window before
retrying. Reusing a just-used TOTP code can fail.

## Fast Path In Later Commands

Check whether the socket is alive:

```powershell
wsl -e bash -lc 'sock=/tmp/codex_olivia_dsarria_mux; ssh -S "$sock" -o BatchMode=yes dsarria@olivia.sigma2.no "hostname; date"'
```

Run a command on Olivia:

```powershell
wsl -e bash -lc 'sock=/tmp/codex_olivia_dsarria_mux; ssh -S "$sock" -o BatchMode=yes dsarria@olivia.sigma2.no "cd /cluster/projects/nn9526k/two_stage_corsika_geant4_rrea_e0_100 && pwd && ls"'
```

Close the socket:

```powershell
wsl -e bash -lc 'sock=/tmp/codex_olivia_dsarria_mux; ssh -S "$sock" -O exit dsarria@olivia.sigma2.no >/dev/null 2>&1 || true; rm -f "$sock"'
```

The WSL warning `Failed to mount D:\, see dmesg for more details` has appeared
during prior sessions and was harmless for the Olivia workflow.

## Slurm And Cost Checks

Always check allocation state before submitting expensive jobs:

```powershell
wsl -e bash -lc 'sock=/tmp/codex_olivia_dsarria_mux; ssh -S "$sock" dsarria@olivia.sigma2.no "cost"'
```

Useful queue/account commands:

```bash
squeue -u "$USER" -o '%i %T %M %D %R %j'
sacct -j JOBID --format=JobID,JobName%30,State,Elapsed,MaxRSS,ReqMem,AllocCPUS,NNodes,ExitCode -P
sstat -j JOBID_0.batch --format=JobID,AveRSS,MaxRSS,AveVMSize,MaxVMSize
scancel JOBID
```

Cost output fields to watch:

- `Available`: should stay comfortably positive.
- `Pending`: huge values mean queued jobs are reserving too much future budget.
- `Running`: current reservation pressure.

For this project, prefer one expensive Geant4 shard at a time unless there is
explicit budget/headroom to do more. The default E0=100 shard request should be
64 GB and 24 hours; use 128 GB only as a deliberate fallback after seeing a
shard approach the 64 GB limit.

## Project-Specific Remote Commands

Remote project:

```bash
cd /cluster/projects/nn9526k/two_stage_corsika_geant4_rrea_e0_100
source /cluster/projects/nn9526k/GEANT4/geant4/geant4_install_10.07.p04/bin/geant4.sh
```

Build script:

```bash
sbatch --export=ALL,G4_SETUP=/cluster/projects/nn9526k/GEANT4/geant4/geant4_install_10.07.p04/bin/geant4.sh \
  cluster/olivia/slurm_build_geant4.sh
```

Stage-2 E0=100 single-shard submission pattern:

```bash
sbatch \
  --array=0-0 \
  --time=24:00:00 \
  --mem=64G \
  --job-name=rrea-e100-s0-64g \
  --output=logs/stage2_e100_s0_64g_%A_%a.out \
  --error=logs/stage2_e100_s0_64g_%A_%a.err \
  --export=ALL,G4_SETUP=/cluster/projects/nn9526k/GEANT4/geant4/geant4_install_10.07.p04/bin/geant4.sh \
  cluster/olivia/slurm_stage2_e0_100_array.sh
```

If a future shard rises close to 64 GB RSS, cancel before OOM and resubmit that
same shard with `--mem=128G`. Do not make 128 GB the routine default; it
reserves substantially more billing hours while queued/running.

That script runs shard 0 as:

```bash
build/two_stage_rrea \
  --primary-csv output/stage2_sample_e0_100_100/sample_primaries_100_per_shower.csv \
  --output-dir output/stage2_sample_e0_100_100/geant4_shards/shard_00000_00999 \
  --e0-kv-m 100 \
  --skip-primaries 0 \
  --max-primaries 1000 \
  --particles-per-event 1 \
  --max-step-m 100 \
  --seed 20260730
```

Monitor shard 0:

```bash
cd /cluster/projects/nn9526k/two_stage_corsika_geant4_rrea_e0_100
tail -n 80 output/stage2_sample_e0_100_100/geant4_shards/shard_00000_00999/geant4.stdout.log
tail -n 80 output/stage2_sample_e0_100_100/geant4_shards/shard_00000_00999/geant4.stderr.log
cat output/stage2_sample_e0_100_100/geant4_shards/shard_00000_00999/rrea_summary.txt
```

Compact result files to fetch when a shard completes:

- `rrea_summary.txt`
- `rrea_by_primary.csv`
- `rrea_by_shower.csv`
- `rrea_aggregate_stats.csv`
- `rrea_distribution_stats.csv`
- `rrea_distribution_histograms.csv`
- `rrea_energy_slice_stats.csv`
- `rrea_threshold_profile.csv`

Avoid enabling or fetching per-electron CSVs for high-E0 runs unless explicitly
needed; the compact statistics files are designed to avoid disk blow-up.

## E0=100 Run Note

As of 2026-06-21, this E0=100 Olivia shard completed:

```text
job_id=1332654
array_task=0
memory_request=128G
time_limit=24:00:00
shard=shard_00000_00999
seed=20260730
state=COMPLETED
elapsed=03:41:48
max_rss=28581064K
```

Check whether this note is stale with:

```bash
squeue -j 1332654
sacct -j 1332654 --format=JobID,JobName%30,State,Elapsed,MaxRSS,ReqMem,ExitCode -P
```

Earlier 64G attempt `1332475` was intentionally cancelled after about 2.1 h at
approximately 26.6 GB RSS, before risking an avoidable memory-limit failure.
Because the completed 128G run peaked around 28.6 GB RSS, future same-style
shards should go back to 64G first to preserve quota.

## Security Checklist

- Keep `REMOVE_OLIVIA.md`, `QR_olivia_ssh.jpg`, decoded migration URLs, TOTP
  secrets, and live 6-digit codes out of git and chat logs.
- Use local QR decoding only.
- Remove temporary helper files when done if desired:

```bash
rm -f /tmp/olivia_askpass.py /tmp/codex_olivia_dsarria_mux
```

- Before sharing a bundle, verify:

```bash
git status --short
git check-ignore -v REMOVE_OLIVIA.md QR_olivia_ssh.jpg
```
