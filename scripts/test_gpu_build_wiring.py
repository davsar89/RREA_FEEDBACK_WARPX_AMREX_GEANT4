"""Build/launcher wiring only; these are not AMReX or CUDA physics tests."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from prepare_rrea_warpx_source import patch_top_cmake

ROOT = Path(__file__).resolve().parents[1]
RUNNER = ROOT / "native_amrex_rrea/cmake/RunWarpXSmoke.cmake"


@pytest.mark.parametrize("gpus", [None, 1, 2, 3, 4])
@pytest.mark.parametrize("mode, cpus, expected", [("run", None, 48), ("run", 20, 20),
                                                ("build", None, 12), ("exec", None, 12)])
@pytest.mark.skipif(os.name == "nt", reason="POSIX launcher test; run under WSL/Linux")
def test_olivia_gpu_submission_preserves_driver_arguments(tmp_path, gpus, mode, cpus, expected):
    recorder = tmp_path / "sbatch"
    recorder.write_text(
        '#!/usr/bin/env python3\nimport json, sys\nprint(json.dumps(sys.argv[1:]))\n')
    recorder.chmod(0o755)
    result = subprocess.run(
        ["bash", str(ROOT / "cluster/olivia/submit_gpu.sh"),
         f"BASE={tmp_path}", *([f"GPUS={gpus}"] if gpus else []), *([f"CPUS={cpus}"] if cpus else []),
         mode, "--extra-warpx-arg", "amr.n_cell=256 128"],
        env={**{k: v for k, v in os.environ.items() if k not in {"CPUS", "GPUS"}},
             "PATH": f"{tmp_path}:{os.environ['PATH']}"},
        capture_output=True, text=True, check=True)
    args = json.loads(result.stdout)
    assert "--partition=accel" in args and f"--gpus={gpus or 1}" in args
    assert f"--ntasks={gpus or 1}" in args and "--gpus-per-task=1" in args
    assert "--gpu-bind=single:1" in args
    assert f"--cpus-per-task={expected}" in args
    assert args[-3:] == [mode, "--extra-warpx-arg", "amr.n_cell=256 128"]


@pytest.mark.parametrize("cpus, override", [(None, False), (20, False), (32, True)])
@pytest.mark.skipif(os.name == "nt", reason="POSIX launcher test; run under WSL/Linux")
def test_gpu_run_uses_allocated_host_threads_and_forwards_overrides(tmp_path, cpus, override):
    for name, body in {"module": "exit 0", "uname": "echo aarch64", "nvidia-smi": "exit 0"}.items():
        command = tmp_path / name
        command.write_text("#!/bin/sh\n" + body + "\n")
        command.chmod(0o755)
    recorder = tmp_path / "python3"
    recorder.write_text(f"#!{sys.executable}\nimport json, os, sys\n"
                        "print(json.dumps([sys.argv[1:], os.environ['OMP_NUM_THREADS']]))\n")
    recorder.chmod(0o755)
    env = {k: v for k, v in os.environ.items() if k != "SLURM_CPUS_PER_TASK"}
    env.update(PATH=f"{tmp_path}:{os.environ['PATH']}", REPO_ROOT=str(tmp_path),
               GPU_WORK=str(tmp_path), GPUS="1", OMP_NUM_THREADS="8")
    if cpus is not None:
        env["SLURM_CPUS_PER_TASK"] = str(cpus)
    extra = ["--extra-warpx-arg", "rrea.kinetic_backend=gpu", "--transport-omp-threads", "7"] if override else []
    result = subprocess.run(["bash", str(ROOT / "cluster/olivia/slurm_rrea_gpu.sbatch"), "run", *extra],
                            env=env, capture_output=True, text=True, check=True)
    args, omp = json.loads(result.stdout)
    assert omp == "1" and args[args.index("--omp-threads")+1] == "1"
    assert args[args.index("--cpus-per-rank")+1] == str(cpus or 48)
    assert args[args.index("--transport-omp-threads")+1] == str(cpus or 48)
    assert "rrea.kinetic_backend=cpu" in args and "rrea.gpu_fluid=1" in args and "rrea.gpu_maxwell=1" in args
    if override:
        assert args[-len(extra):] == extra  # explicit driver settings follow the defaults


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


@pytest.mark.parametrize("cuda", [False, True])
def test_managed_memory_is_requested_before_cuda_initialization(tmp_path, cuda):
    result = run_smoke_wrapper(tmp_path, cuda)
    assert result.returncode == 0, result.stdout + result.stderr
    assert ("amrex.the_arena_is_managed=1" in result.stderr + result.stdout) is cuda


def test_native_failure_is_not_masked_by_a_pass_marker(tmp_path):
    result = run_smoke_wrapper(tmp_path, cuda=True, exit_code=7)
    assert result.returncode != 0
    assert "WarpX smoke exited 7" in result.stderr


def test_success_without_required_output_is_rejected(tmp_path):
    result = run_smoke_wrapper(tmp_path, cuda=True, marker=False)
    assert result.returncode != 0
    assert "ARGUMENT_RECORD_PASS" in result.stderr


def test_prepared_runtime_tests_receive_the_backend(tmp_path):
    cmake = tmp_path / "CMakeLists.txt"
    cmake.write_text(
        "add_subdirectory(Source/ablastr)\n"
        "foreach(D IN LISTS WarpX_DIMS)\n"
        "    add_subdirectory(Source/FieldSolver)\nendforeach()\n",
        encoding="utf-8",
    )
    patch_top_cmake(cmake)
    patch_top_cmake(cmake)  # refresh must not duplicate the production tests
    text = cmake.read_text(encoding="utf-8")
    assert text.count('"-DRREA_CUDA=${RREA_TEST_CUDA}"') == 3
    assert text.count("# BEGIN RREA PRODUCTION EXECUTABLE TEST") == 1
