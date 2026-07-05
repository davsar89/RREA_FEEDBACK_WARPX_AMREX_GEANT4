#!/usr/bin/env bash
# Open (or reuse) a reusable SSH ControlMaster socket to OLIVIA noninteractively.
#
# Run from the PowerShell tool (NOT git-bash — `wsl ssh` exits 255 there):
#   wsl -e bash -c "bash /mnt/f/WarpX/scripts/olivia_open_socket.sh"
#
# Requires scripts/olivia_askpass.py + local gitignored olivia.env (password)
# and QR_olivia_ssh.jpg (TOTP). See docs/OLIVIA_SSH_TOTP_GUIDE.md.
set -euo pipefail

PROJECT="${OLIVIA_LOCAL_PROJECT:-/mnt/f/WarpX}"
SOCK="${OLIVIA_SOCK:-/tmp/codex_olivia_dsarria_mux}"
LOGIN="${OLIVIA_LOGIN:-dsarria@olivia.sigma2.no}"
ASKPASS=/tmp/olivia_askpass.py

# Already alive? Nothing to do.
if ssh -S "$SOCK" -o BatchMode=yes -o ConnectTimeout=8 "$LOGIN" true 2>/dev/null; then
  echo "socket already alive: $SOCK"
  exit 0
fi

# Install askpass into /tmp (WSL /tmp is wiped on `wsl --shutdown`), strip CRLF.
cp "$PROJECT/scripts/olivia_askpass.py" "$ASKPASS"
sed -i 's/\r$//' "$ASKPASS"
chmod 700 "$ASKPASS"

rm -f "$SOCK"
export SSH_ASKPASS="$ASKPASS"
export SSH_ASKPASS_REQUIRE=force
export DISPLAY=:0
setsid ssh -fN -M -S "$SOCK" \
  -o ControlPersist=8h \
  -o StrictHostKeyChecking=accept-new \
  -o PreferredAuthentications=keyboard-interactive,password \
  -o PubkeyAuthentication=no \
  "$LOGIN"

sleep 6
if ssh -S "$SOCK" -o BatchMode=yes -o ConnectTimeout=10 "$LOGIN" "hostname" 2>/dev/null; then
  echo "socket opened: $SOCK"
else
  echo "FAILED to open socket. If auth was refused, check: (1) olivia.env password," \
       "(2) WSL clock skew vs real UTC, (3) wait for the next 30s TOTP window." >&2
  exit 1
fi
