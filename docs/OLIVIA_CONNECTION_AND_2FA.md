# OLIVIA Connection and 2FA

This is the single canonical **connection** procedure for OLIVIA (Sigma2/NRIS)
from this WarpX/RREA workspace: host-key pinning, password + TOTP, socket
opening, liveness, reopening, and closing. Do not duplicate these instructions
in another guide. Everything you do **after** the socket exists
(sync, build, submit, monitor, `cost`/`dusage`, transfers) is in
`docs/OLIVIA_COMMAND_WORKFLOW_NOTES.md`. The sensitive local note is
`REMOTE_OLIVIA.md`.

No password, TOTP seed, live six-digit code, private key, or
credential-bearing URL belongs in this file, Git, a source archive, a terminal
transcript, or a Slurm log.

## Authentication method at a glance

OLIVIA login is **account password + a TOTP 2FA code** over keyboard-interactive
SSH. There is **no SSH private-key login**: the opener forces
`PubkeyAuthentication=no` and
`PreferredAuthentications=keyboard-interactive,password`, so no key pair is used,
generated, or needed. The only "key" in the login itself is the **TOTP seed**
inside your authenticator app.

The TOTP can be supplied three ways; the first is the default:

1. **Interactive code (default).** You type the current 6-digit code at the
   opener's prompt. Nothing secret is stored on disk.
2. **Base32 setup key** in the private `credentials.env` as
   `OLIVIA_TOTP_SECRET` (automated mode).
3. **Authenticator QR export** in the private `authenticator_qr.jpg`
   (automated mode).

The QR image and the Base32 setup key are two encodings of the *same* seed, not
separate methods; the setup key wins if both are present. Automated codes (2 and
3) run only with explicit authorization via `OLIVIA_TOTP_AUTOMATED=1`, because
holding both factors on one machine weakens 2FA separation. A human driving
interactively uses method 1; unattended agent sessions use the automated path
(user decision 2026-07-24). This paragraph is the single owner of that choice.

Do not confuse this with the **host-key pin** (`known_hosts`, below):
that authenticates *the server to you* and is not one of your login credentials.

## Local paths and ignored secret files

```text
Windows repo:  C:\Users\david\Desktop\rrea_warpx_amrex
WSL repo:      /mnt/c/Users/david/Desktop/rrea_warpx_amrex
SSH socket:    /tmp/codex_olivia_dsarria_mux
login:         dsarria@olivia.sigma2.no
private state: ~/.local/share/rrea_warpx_amrex/olivia
```

Reusable credentials and the host-key pin should live in that WSL-native
private state directory:

```text
credentials.env       account password; optional Base32 TOTP setup key
authenticator_qr.jpg  alternative authenticator export QR
known_hosts           out-of-band-verified server key
```

Use mode `0700` for the directory and `0600` for the files. The helpers prefer
these paths. Existing ignored checkout files (`olivia.env`,
`QR_olivia_ssh.jpg`, `REMOTE_OLIVIA.md`, `OLIVIA_SECRETS.enc`, and
`.olivia_known_hosts`) remain compatibility inputs, but Windows drvfs mode bits
are not an access-control boundary. None may be archived or committed.

## Authentication components (what the scripts do)

- `scripts/olivia_pin_hostkey.sh` — scans and prints candidate host keys for
  out-of-band comparison; writes the private `known_hosts` only after you
  accept.
- `scripts/olivia_open_socket.sh` — opens (or reuses) the ControlMaster socket
  with `StrictHostKeyChecking=yes` against the pin (no `accept-new`/TOFU
  fallback), password via the askpass, and the TOTP path selected as described
  under "Authentication method at a glance". It verifies a remote round trip
  before declaring the socket usable.
- `scripts/olivia_askpass.py` — `SSH_ASKPASS` helper: answers the password and
  OATH/OTP prompts from local ignored/private files only, never from a
  command line or transcript. The script is the authority on credential
  precedence, and the opener on how one-shot material is handed over, scrubbed,
  and removed after authentication.

## Authentication policy

1. OLIVIA access needs no per-action authorization (user decision 2026-07-24);
   stay reasonable with the shared allocation per `AGENTS.md`. Every security
   step below still applies in full.
2. Verify `olivia.sigma2.no` host-key fingerprints out of band against Sigma2's
   current official
   [fingerprint page](https://documentation.sigma2.no/getting_started/fingerprints.html).
   Do not rely on `ssh-keyscan` alone; stop on any mismatch.
3. Pin only the verified key with `scripts/olivia_pin_hostkey.sh`.
4. Require `StrictHostKeyChecking=yes`; the opener intentionally has no
   `accept-new` fallback.
5. Open exactly one ControlMaster socket with `scripts/olivia_open_socket.sh`.
6. No factor — seed, setup key, QR payload, or live code — is ever printed,
   logged, archived, or committed: interactive input stays silent and automated
   codes are computed in memory.

## Private WSL state for automated TOTP

Prepare the canonical state once from WSL. Do not paste real values into a
tracked file or a command transcript:

```bash
install -d -m 700 ~/.local/share/rrea_warpx_amrex/olivia
install -m 600 /path/to/local/credentials.env \
  ~/.local/share/rrea_warpx_amrex/olivia/credentials.env
install -m 600 /path/to/local/authenticator_qr.jpg \
  ~/.local/share/rrea_warpx_amrex/olivia/authenticator_qr.jpg
```

`credentials.env` has this format:

```text
OLIVIA_PASSWORD=<account password>
OLIVIA_TOTP_SECRET=<optional Base32 authenticator setup key>
```

If `OLIVIA_TOTP_SECRET` is omitted, the opener falls back to the authenticator
export `authenticator_qr.jpg`; this machine uses the QR. The real setup key and
QR payload never belong in documentation. QR automation requires `zbarimg`
(package `zbar-tools`, preferred) or Python OpenCV. Check the dependency without
decoding or printing the QR payload:

```powershell
wsl -e zbarimg --version
# If zbarimg is unavailable, this is the supported fallback:
wsl -e python3 -c "import cv2"
```

Explicit `OLIVIA_ENV_FILE`, `OLIVIA_QR_FILE`, `OLIVIA_KNOWN_HOSTS`, and
`OLIVIA_STATE_DIR` overrides remain available.

## Connect (this machine)

Both helpers can run from any current directory. Invoke their absolute WSL
paths from PowerShell (Git Bash path-mangles the WSL script path):

```powershell
# 1. Pin the host key (scan + print only; compare with the Sigma2 page, stop on mismatch)
wsl -e bash /mnt/c/Users/david/Desktop/rrea_warpx_amrex/scripts/olivia_pin_hostkey.sh

# 2a. Default: open one reusable socket and prompt for the TOTP
wsl -e bash /mnt/c/Users/david/Desktop/rrea_warpx_amrex/scripts/olivia_open_socket.sh

# 2b. Only after explicit authorization: use the ignored setup key or QR
wsl -e env OLIVIA_TOTP_AUTOMATED=1 bash /mnt/c/Users/david/Desktop/rrea_warpx_amrex/scripts/olivia_open_socket.sh
```

Authentication runs only when the socket is actually dead (at most once per
8 h `ControlPersist` window). Raw credential environment variables are scrubbed
before the daemonized master starts; only the requested askpass answer reaches
SSH. WSL clock drift breaks TOTP — if login fails, check WSL clock skew vs real UTC
(verify with .NET `UtcNow`, not PowerShell 5.1 `Get-Date -UFormat %s`, which is
off by the timezone offset), the `credentials.env` password, and the 30 s TOTP
window.

## Is the socket and remote session alive? / reopen

Run both checks. `ProxyCommand=false` makes the second command fail instead of
opening a fresh connection if the master disappears:

```powershell
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -O check dsarria@olivia.sigma2.no
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o ProxyCommand=false -o BatchMode=yes dsarria@olivia.sigma2.no hostname
```

Reopen with step 2 above (a `wsl --shutdown`, laptop suspend, or the 8 h
`ControlPersist` expiry drops the socket; WSL `/tmp` is also wiped on
`wsl --shutdown`, so the askpass is reinstalled by the opener).

## After connection

Once the verified socket exists, stop using this guide. Authorization scope,
read-only preflight, `cost`/`dusage`, transfers, Slurm build/run, monitoring,
and retrieval are documented only in `docs/OLIVIA_COMMAND_WORKFLOW_NOTES.md`.
A failed host-key check or unexpected authentication prompt remains a stop
condition.

## Close the socket (optional)

```powershell
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -O exit dsarria@olivia.sigma2.no
```

`ControlPersist` closes it after 8 h on its own; leaving it open avoids
consuming another TOTP. The opener removes its temporary askpass material
automatically after authentication.
