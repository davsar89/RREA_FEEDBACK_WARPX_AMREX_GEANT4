#!/usr/bin/env python3
"""SSH_ASKPASS helper for noninteractive OLIVIA (Sigma2/NRIS) login.

SSH invokes this once per keyboard-interactive prompt with the prompt text as
argv. It classifies the prompt and prints exactly one line:

  * OATH / one-time / OTP / token prompts  -> a live 6-digit TOTP code, computed
    locally from the Google-Authenticator export QR (QR_olivia_ssh.jpg).
  * Password prompts                        -> the static account password.

It reads ONLY local, gitignored files and prints only the answer SSH asked for;
it never echoes secrets otherwise.

Secret sources (in precedence order):
  * Password: env var OLIVIA_PASSWORD, else the `OLIVIA_PASSWORD=` line of the
    env file (OLIVIA_ENV_FILE, default <project>/olivia.env), else a
    `password:` line in REMOTE_OLIVIA.md (legacy).
  * TOTP:     the otpauth-migration QR at QR_olivia_ssh.jpg (or OLIVIA_QR_FILE).

Classify OATH/OTP BEFORE password: OLIVIA's 2FA prompt is
`One-time password (OATH) for `dsarria':` and would otherwise match "password".

Install + use (from the PowerShell tool, NOT git-bash — `wsl ssh` exits 255
under git-bash):

    wsl bash -c "cp /mnt/f/WarpX/scripts/olivia_askpass.py /tmp/olivia_askpass.py \
      && sed -i 's/\\r$//' /tmp/olivia_askpass.py && chmod 700 /tmp/olivia_askpass.py"

Then open a ControlMaster socket with SSH_ASKPASS=/tmp/olivia_askpass.py,
SSH_ASKPASS_REQUIRE=force, DISPLAY=:0, via `setsid ssh -fN -M -S <sock> ...`.
See docs/OLIVIA_SSH_TOTP_GUIDE.md for the full recipe and gotchas
(WSL clock drift breaks TOTP; check skew with .NET UtcNow, NOT PowerShell
`Get-Date -UFormat %s` which is off by the timezone offset in 5.1).
"""
import base64
import hashlib
import hmac
import os
import shutil
import struct
import subprocess
import sys
import time
from pathlib import Path
from urllib.parse import parse_qs, urlparse

PROJECT = Path(os.environ.get("OLIVIA_LOCAL_PROJECT", "/mnt/f/WarpX"))
ENV_FILE = Path(os.environ.get("OLIVIA_ENV_FILE", str(PROJECT / "olivia.env")))
PASSWORD_FILE = Path(os.environ.get("OLIVIA_PASSWORD_FILE", str(PROJECT / "REMOTE_OLIVIA.md")))
QR_FILE = Path(os.environ.get("OLIVIA_QR_FILE", str(PROJECT / "QR_olivia_ssh.jpg")))
LABEL_HINT = os.environ.get("OLIVIA_TOTP_LABEL_CONTAINS", "NRIS").lower()


def _password_from_env_file():
    if not ENV_FILE.is_file():
        return None
    for raw in ENV_FILE.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        key, sep, value = line.partition("=")
        if sep and key.strip().upper() == "OLIVIA_PASSWORD" and value.strip():
            return value.strip().strip("`\"'")
    return None


def _password_from_legacy_md():
    if not PASSWORD_FILE.is_file():
        return None
    for raw in PASSWORD_FILE.read_text(encoding="utf-8", errors="replace").splitlines():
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
    return None


def read_password():
    for source in (
        os.environ.get("OLIVIA_PASSWORD"),
        _password_from_env_file(),
        _password_from_legacy_md(),
    ):
        if source:
            return source
    raise SystemExit(
        f"No password found: set OLIVIA_PASSWORD, add OLIVIA_PASSWORD= to {ENV_FILE}, "
        f"or a `password:` line in {PASSWORD_FILE}"
    )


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
    if shutil.which("zbarimg"):
        return subprocess.check_output(
            ["zbarimg", "-q", "--raw", str(QR_FILE)],
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
    try:
        import cv2
    except Exception as exc:
        raise SystemExit("Install zbar-tools or python3 OpenCV in WSL first") from exc
    img = cv2.imread(str(QR_FILE))
    text, _, _ = cv2.QRCodeDetector().detectAndDecode(img)
    if not text:
        raise SystemExit(f"Could not decode QR image {QR_FILE}")
    return text.strip()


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
    # Classify OATH/OTP BEFORE the generic "password" branch.
    if any(word in prompt for word in (
        "one-time",
        "oath",
        "otp",
        "totp",
        "verification",
        "authenticator",
        "token",
    )):
        print(totp())
    elif "password" in prompt:
        print(read_password())
    else:
        print("")


if __name__ == "__main__":
    main()
