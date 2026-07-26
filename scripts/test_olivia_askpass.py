from __future__ import annotations

import base64
import hashlib
import importlib.util
import os
import shutil
import subprocess
import textwrap
from pathlib import Path

import pytest


def _load_helper():
    path = Path(__file__).with_name("olivia_askpass.py")
    spec = importlib.util.spec_from_file_location("olivia_askpass_tested", path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _varint(value: int) -> bytes:
    encoded = bytearray()
    while True:
        byte = value & 0x7F
        value >>= 7
        encoded.append(byte | (0x80 if value else 0))
        if not value:
            return bytes(encoded)


def _varint_field(number: int, value: int) -> bytes:
    return _varint(number << 3) + _varint(value)


def _bytes_field(number: int, value: bytes) -> bytes:
    return _varint((number << 3) | 2) + _varint(len(value)) + value


def _otp_record(secret: bytes, name: str, issuer: str) -> bytes:
    return b"".join(
        (
            _bytes_field(1, secret),
            _bytes_field(2, name.encode()),
            _bytes_field(3, issuer.encode()),
            _varint_field(4, 1),  # SHA1
            _varint_field(5, 1),  # six digits
            _varint_field(6, 2),  # TOTP
        )
    )


def _migration_uri(
    records: list[bytes], *, batch_size: int = 1, batch_index: int = 0
) -> str:
    payload = b"".join(_bytes_field(1, record) for record in records)
    payload += _varint_field(2, 1)
    payload += _varint_field(3, batch_size)
    payload += _varint_field(4, batch_index)
    payload += _varint_field(5, 12345)
    data = base64.urlsafe_b64encode(payload).rstrip(b"=").decode()
    return f"otpauth-migration://offline?data={data}"


def test_public_rfc_hotp_vector() -> None:
    helper = _load_helper()
    assert (
        helper._hotp(b"12345678901234567890", 1, 8, hashlib.sha1)
        == "94287082"
    )


def test_plain_totp_uri_parameters(monkeypatch: pytest.MonkeyPatch) -> None:
    helper = _load_helper()
    monkeypatch.setattr(
        helper,
        "_qr_text",
        lambda: (
            "otpauth://totp/Test?"
            "secret=JBSWY3DPEHPK3PXP&algorithm=SHA256&digits=8&period=45"
        ),
    )
    secret, digits, digest, period = helper._totp_parameters_from_qr()
    assert secret
    assert digits == 8
    assert digest is hashlib.sha256
    assert period == 45


def test_setup_key_requires_opt_in_and_never_beats_manual_code(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    helper = _load_helper()
    monkeypatch.setenv(
        "OLIVIA_TOTP_SECRET", "GEZDGNBVGY3TQOJQGEZDGNBVGY3TQOJQ"
    )
    monkeypatch.delenv("OLIVIA_TOTP_CODE", raising=False)
    monkeypatch.delenv("OLIVIA_TOTP_AUTOMATED", raising=False)
    with pytest.raises(SystemExit, match="explicitly authorize"):
        helper.read_totp()

    monkeypatch.setenv("OLIVIA_TOTP_AUTOMATED", "1")
    monkeypatch.setattr(helper.time, "time", lambda: 60.0)
    assert helper.read_totp() == "359152"

    monkeypatch.setenv("OLIVIA_TOTP_CODE", "123456")
    monkeypatch.setenv("OLIVIA_TOTP_SECRET", "not-base32")
    assert helper.read_totp() == "123456"


def test_setup_key_can_come_from_local_env_file(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    helper = _load_helper()
    env_file = tmp_path / "olivia.env"
    env_file.write_text(
        "OLIVIA_TOTP_SECRET=GEZDGNBVGY3TQOJQGEZDGNBVGY3TQOJQ\n",
        encoding="utf-8",
    )
    monkeypatch.setenv("OLIVIA_ENV_FILE", str(env_file))
    monkeypatch.setenv("OLIVIA_TOTP_AUTOMATED", "1")
    monkeypatch.delenv("OLIVIA_TOTP_CODE", raising=False)
    monkeypatch.delenv("OLIVIA_TOTP_SECRET", raising=False)
    monkeypatch.setattr(helper.time, "time", lambda: 60.0)
    assert helper.read_totp() == "359152"


def test_wsl_native_state_precedes_project_fallback(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    helper = _load_helper()
    state = tmp_path / "state"
    project = tmp_path / "project"
    state.mkdir()
    project.mkdir()
    (state / "credentials.env").write_text(
        "OLIVIA_PASSWORD=state-password\n", encoding="utf-8"
    )
    (project / "olivia.env").write_text(
        "OLIVIA_PASSWORD=project-password\n", encoding="utf-8"
    )
    monkeypatch.setenv("OLIVIA_STATE_DIR", str(state))
    monkeypatch.setenv("OLIVIA_LOCAL_PROJECT", str(project))
    monkeypatch.delenv("OLIVIA_ENV_FILE", raising=False)
    monkeypatch.delenv("OLIVIA_PASSWORD", raising=False)
    assert helper.read_password() == "state-password"


def test_project_credential_remains_a_compatibility_fallback(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    helper = _load_helper()
    project = tmp_path / "project"
    project.mkdir()
    (project / "olivia.env").write_text(
        "OLIVIA_PASSWORD=project-password\n", encoding="utf-8"
    )
    monkeypatch.setenv("OLIVIA_STATE_DIR", str(tmp_path / "missing-state"))
    monkeypatch.setenv("OLIVIA_LOCAL_PROJECT", str(project))
    monkeypatch.delenv("OLIVIA_ENV_FILE", raising=False)
    monkeypatch.delenv("OLIVIA_PASSWORD", raising=False)
    assert helper.read_password() == "project-password"


def test_temporary_handoff_supplies_password_secret_and_manual_code(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    helper = _load_helper()
    credentials = tmp_path / "credentials"
    credentials.write_text(
        "OLIVIA_PASSWORD=synthetic-password\n"
        "OLIVIA_TOTP_SECRET=GEZDGNBVGY3TQOJQGEZDGNBVGY3TQOJQ\n",
        encoding="utf-8",
    )
    monkeypatch.setenv("OLIVIA_ASKPASS_CREDENTIAL_FILE", str(credentials))
    for name in ("OLIVIA_PASSWORD", "OLIVIA_TOTP_SECRET", "OLIVIA_TOTP_CODE"):
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setenv("OLIVIA_TOTP_AUTOMATED", "1")
    monkeypatch.setattr(helper.time, "time", lambda: 60.0)
    assert helper.read_password() == "synthetic-password"
    assert helper.read_totp() == "359152"

    credentials.write_text("OLIVIA_TOTP_CODE=123456\n", encoding="utf-8")
    assert helper.read_totp() == "123456"


def test_google_authenticator_migration_record() -> None:
    helper = _load_helper()
    secret = b"synthetic-secret"
    helper._qr_text = lambda: _migration_uri(
        [_otp_record(secret, "dsarria@nris.no", "NRIS")]
    )
    parsed_secret, digits, digest, period = helper._totp_parameters_from_qr()
    assert parsed_secret == secret
    assert digits == 6
    assert digest is hashlib.sha1
    assert period == 30


def test_google_authenticator_migration_fails_closed_on_ambiguity() -> None:
    helper = _load_helper()
    helper._qr_text = lambda: _migration_uri(
        [
            _otp_record(b"first", "first@example.test", "Example"),
            _otp_record(b"second", "second@example.test", "Example"),
        ]
    )
    with pytest.raises(SystemExit, match="multiple TOTP accounts"):
        helper._totp_parameters_from_qr()


def test_google_authenticator_migration_rejects_incomplete_batch() -> None:
    helper = _load_helper()
    helper._qr_text = lambda: _migration_uri(
        [_otp_record(b"first", "first@example.test", "NRIS")],
        batch_size=2,
    )
    with pytest.raises(SystemExit, match="migration record is invalid"):
        helper._totp_parameters_from_qr()


def test_malformed_migration_fields_fail_closed() -> None:
    helper = _load_helper()
    for payload in (b"\x80", b"\x0a\x05x"):
        with pytest.raises(ValueError):
            helper._read_fields(payload)


def test_socket_wrapper_scrubs_secrets_and_cleans_handoff(tmp_path: Path) -> None:
    bash = shutil.which("bash")
    if os.name == "nt":
        if shutil.which("wsl") is None:
            pytest.skip("WSL is required for the shell-wrapper test on Windows")
    elif bash is None:
        pytest.skip("bash is required for the shell-wrapper test")

    project = tmp_path / "project"
    scripts = project / "scripts"
    fake_bin = tmp_path / "fake-bin"
    scripts.mkdir(parents=True)
    fake_bin.mkdir()
    shutil.copy2(Path(__file__).with_name("olivia_askpass.py"), scripts)
    known_hosts = tmp_path / "known_hosts"
    known_hosts.write_text("synthetic pinned host key\n", encoding="utf-8")
    log_path = tmp_path / "fake_ssh.log"
    fake_ssh = fake_bin / "ssh"
    fake_ssh.write_text(
        textwrap.dedent(
            """\
            #!/usr/bin/env bash
            if [[ " $* " == *" -O check "* ]]; then exit 1; fi
            if [[ " $* " == *" -fN "* ]]; then
              [[ " $* " == *" ServerAliveInterval=30 "* ]] || exit 89
              [[ " $* " == *" ServerAliveCountMax=3 "* ]] || exit 88
              for name in OLIVIA_PASSWORD OLIVIA_TOTP_SECRET OLIVIA_TOTP_CODE; do
                if [[ -v "$name" ]]; then
                  echo "raw credential leaked: $name" >&2
                  exit 90
                fi
              done
              [[ -f "$OLIVIA_ASKPASS_CREDENTIAL_FILE" ]] || exit 91
              [[ "$(stat -c %a "$OLIVIA_ASKPASS_CREDENTIAL_FILE")" == 600 ]] || exit 92
              grep -q '^OLIVIA_PASSWORD=synthetic-password$' \
                "$OLIVIA_ASKPASS_CREDENTIAL_FILE" || exit 93
              grep -q '^OLIVIA_TOTP_SECRET=GEZDGNBVGY3TQOJQGEZDGNBVGY3TQOJQ$' \
                "$OLIVIA_ASKPASS_CREDENTIAL_FILE" || exit 94
              printf '%s\\n%s\\n' "$SSH_ASKPASS" \
                "$OLIVIA_ASKPASS_CREDENTIAL_FILE" >"$FAKE_SSH_LOG"
            fi
            exit 0
            """
        ),
        encoding="utf-8",
        newline="\n",
    )
    fake_sleep = fake_bin / "sleep"
    fake_sleep.write_text("#!/usr/bin/env bash\nexit 0\n", encoding="utf-8", newline="\n")
    fake_ssh.chmod(0o755)
    fake_sleep.chmod(0o755)

    opener = Path(__file__).with_name("olivia_open_socket.sh").resolve()
    path_values = {
        "OLIVIA_LOCAL_PROJECT": project.resolve(),
        "OLIVIA_KNOWN_HOSTS": known_hosts.resolve(),
        "OLIVIA_SOCK": (tmp_path / "socket").resolve(),
        "FAKE_SSH_LOG": log_path.resolve(),
    }
    common = {
        "OLIVIA_LOGIN": "synthetic@example.test",
        "OLIVIA_PASSWORD": "synthetic-password",
        "OLIVIA_TOTP_SECRET": "GEZDGNBVGY3TQOJQGEZDGNBVGY3TQOJQ",
        "OLIVIA_TOTP_AUTOMATED": "1",
    }

    if os.name == "nt":
        def wsl_path(path: Path) -> str:
            return subprocess.check_output(
                ["wsl", "-e", "wslpath", "-a", str(path)], text=True
            ).strip()

        linux_paths = {key: wsl_path(value) for key, value in path_values.items()}
        linux_path = f"{wsl_path(fake_bin.resolve())}:/usr/local/bin:/usr/bin:/bin"
        command = [
            "wsl",
            "-e",
            "env",
            *(f"{key}={value}" for key, value in {**linux_paths, **common}.items()),
            f"PATH={linux_path}",
            "bash",
            wsl_path(opener),
        ]
        result = subprocess.run(command, check=False, text=True, capture_output=True)
    else:
        environment = os.environ.copy()
        environment.update({key: str(value) for key, value in path_values.items()})
        environment.update(common)
        environment["PATH"] = f"{fake_bin.resolve()}:{environment['PATH']}"
        result = subprocess.run(
            [bash, str(opener)],
            check=False,
            text=True,
            capture_output=True,
            env=environment,
        )

    assert result.returncode == 0, result.stderr
    temporary_paths = log_path.read_text(encoding="utf-8").splitlines()
    assert len(temporary_paths) == 2
    if os.name == "nt":
        for path in temporary_paths:
            subprocess.run(["wsl", "-e", "test", "!", "-e", path], check=True)
    else:
        assert all(not Path(path).exists() for path in temporary_paths)
