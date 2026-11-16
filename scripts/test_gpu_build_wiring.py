"""Build/launcher wiring only; these are not AMReX or CUDA physics tests."""
from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
RUNNER = ROOT / "native_amrex_rrea/cmake/RunWarpXSmoke.cmake"


def run_smoke_wrapper(tmp_path: Path, cuda: bool, exit_code: int = 0, marker: bool = True):
    if os.name == "nt":
        pytest.skip("POSIX executable fixture; run under WSL/Linux")
    cmake = shutil.which("cmake")
    if cmake is None:
        pytest.skip("cmake is not installed")
    # Deliberate command-line recorder, not a mock numerical implementation.
    executable = tmp_path / "record_arguments.sh"
    executable.write_text(
        "#!/bin/sh\nprintf '%s\\n' \"$@\"\nprintf 'ARGUMENT_RECORD_PASS\\n'\n"
        f"exit {exit_code}\n",
        encoding="utf-8",
    )
    if not marker:
        executable.write_text(executable.read_text().replace("ARGUMENT_RECORD_PASS", "NO_MATCH"))
    executable.chmod(0o755)
    return subprocess.run(
        [cmake, f"-DWARPX_EXE={executable}", "-DINPUT=inputs",
         f"-DOUTPUT_DIR={tmp_path / 'output'}", f"-DWORKING_DIR={tmp_path}",
         "-DPASS_REGEX=ARGUMENT_RECORD_PASS", f"-DRREA_CUDA={'ON' if cuda else 'OFF'}",
         "-P", str(RUNNER)],
        capture_output=True, text=True, check=False,
    )


def test_native_failure_is_not_masked_by_a_pass_marker(tmp_path):
    result = run_smoke_wrapper(tmp_path, cuda=True, exit_code=7)
    assert result.returncode != 0
    assert "WarpX smoke exited 7" in result.stderr


def test_success_without_required_output_is_rejected(tmp_path):
    result = run_smoke_wrapper(tmp_path, cuda=True, marker=False)
    assert result.returncode != 0
    assert "ARGUMENT_RECORD_PASS" in result.stderr
