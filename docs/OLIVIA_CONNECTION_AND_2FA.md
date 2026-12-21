# OLIVIA Connection and 2FA

`olivia.py` picks the route from where it runs (`WHERE`: windows, wsl or
linux). Native Linux uses the `olivia` alias of `~/.ssh/config` (its own
ControlMaster, 8 h persist) and reopens an expired master itself with
`bash -ic 'ssh olivia true'`: the login needs `~/.bashrc`, which a
non-interactive shell does not load. Windows and WSL use the reusable socket
below. A master can stay alive but unresponsive after a network outage, and
`ConnectTimeout` does not bound its commands; once it is confirmed stalled and
no transfer is active, `ssh -O exit olivia` lets the helper reopen it.
Post-connection commands are in `docs/OLIVIA_COMMAND_WORKFLOW_NOTES.md`.

No password, TOTP seed, live six-digit code, private key, or
credential-bearing URL belongs in this file, Git, a source archive, a terminal
transcript, or a Slurm log.

## Authentication

Login is **account password + a TOTP code** over keyboard-interactive SSH. The
opener forces `PubkeyAuthentication=no` and
`PreferredAuthentications=keyboard-interactive,password`; no key pair is used.
The TOTP comes from one of:

1. **Interactive code (default):** typed at the opener's prompt; nothing
   secret is stored.
2. **Automated**, only with `OLIVIA_TOTP_AUTOMATED=1`, because holding both
   factors on one machine weakens 2FA: the Base32 setup key
   `OLIVIA_TOTP_SECRET` in `credentials.env`, else the authenticator export
   `authenticator_qr.jpg` (the same seed). `scripts/olivia.py` sets the flag
   when it reopens a dropped socket, so using it with stored factors
   authorizes that; direct opener calls stay interactive.

The host-key pin (`known_hosts`) authenticates the server to you; it is not a
login credential. Verify the `olivia.sigma2.no` fingerprints out of band
against Sigma2's
[fingerprint page](https://documentation.sigma2.no/getting_started/fingerprints.html)
before pinning; do not rely on `ssh-keyscan` alone, and stop on any mismatch.

- `scripts/olivia_pin_hostkey.sh` scans and prints candidate host keys and
  writes the private `known_hosts` only after you accept.
- `scripts/olivia_open_socket.sh` opens or reuses the ControlMaster with
  `StrictHostKeyChecking=yes` against the pin (no TOFU fallback) and verifies
  a remote round trip. It authenticates only when no usable socket exists,
  scrubs the credential variables before the master daemonizes, and removes
  its one-shot askpass material afterwards.
- `scripts/olivia_askpass.py` answers the password and OATH/OTP prompts from
  the private files only and owns the credential precedence.

## Paths and private state

```text
Linux repo:    /home/david/Desktop/rrea_warpx_amrex (native; no `wsl -e`)
Windows repo:  C:\Users\david\Desktop\rrea_warpx_amrex
WSL repo:      /mnt/c/Users/david/Desktop/rrea_warpx_amrex
SSH socket:    /tmp/codex_olivia_dsarria_mux (Windows/WSL; Linux: ~/.ssh/cm-*)
login:         dsarria@olivia.sigma2.no (Windows/WSL; Linux: alias `olivia`)
private state: ~/.local/share/rrea_warpx_amrex/olivia (WSL-native)
```

The private state holds `credentials.env`, `authenticator_qr.jpg` and
`known_hosts`, mode `0700` for the directory and `0600` for the files; the
helpers read only these paths or an explicit `OLIVIA_*_FILE`/
`OLIVIA_KNOWN_HOSTS` override. Windows drvfs mode bits are not an
access-control boundary, so no credential file belongs in the checkout;
`.gitignore` lists the old names (`olivia.env`, `QR_olivia_ssh.jpg`,
`OLIVIA_SECRETS.enc`, `REMOTE_OLIVIA.md`) only as a backstop. Prepare it once
from WSL, without pasting real values into a tracked file or a transcript:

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

QR automation needs `zbarimg` (package `zbar-tools`, preferred) or Python
OpenCV. Check without decoding the QR: `wsl -e zbarimg --version`, or else
`wsl -e python3 -c "import cv2"`.

## Connect from PowerShell

Set the checkout path once, then invoke the helpers from PowerShell (Git Bash
path-mangles the WSL script path):

```powershell
$project = "/mnt/c/Users/david/Desktop/rrea_warpx_amrex"

# 1. Pin the host key: compare with the Sigma2 page, type VERIFIED only on a match
wsl -e bash "$project/scripts/olivia_pin_hostkey.sh"

# 2a. Default: open one reusable socket and prompt for the TOTP
wsl -e bash "$project/scripts/olivia_open_socket.sh"

# 2b. Only after explicit authorization: use the ignored setup key or QR
wsl -e env OLIVIA_TOTP_AUTOMATED=1 bash "$project/scripts/olivia_open_socket.sh"
```

WSL clock drift breaks TOTP. If login fails, check the WSL clock against real
UTC (with .NET `UtcNow`, not PowerShell 5.1 `Get-Date -UFormat %s`, which is
off by the timezone offset), the `credentials.env` password and the 30 s TOTP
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

## Close the socket (optional)

```powershell
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -O exit dsarria@olivia.sigma2.no
```

`ControlPersist` closes it after 8 h on its own; leaving it open avoids
consuming another TOTP.
