#!/usr/bin/env python3
"""Prepare a source-built WarpX tree with the Gourbin RREA coupling overlay.

This script is intentionally deterministic and refuses to modify the pristine
upstream WarpX checkout.  It copies WarpX into a build source directory, copies
native_amrex_gourbin/warpx_overlay/Source/Gourbin into that tree, and applies
small CMake/source hooks so the custom conductivity-Poisson solve can replace
WarpX's default electrostatic Poisson update when gourbin.enable=1.
"""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path


BEGIN_MARKER = "# BEGIN GOURBIN AMREX OVERLAY"
END_MARKER = "# END GOURBIN AMREX OVERLAY"
CPP_BEGIN_MARKER = "// BEGIN GOURBIN RREA HOOK"
CPP_END_MARKER = "// END GOURBIN RREA HOOK"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--warpx-source", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--overlay-dir", required=True, type=Path)
    parser.add_argument(
        "--force",
        action="store_true",
        help="Remove an existing prepared output directory before copying.",
    )
    return parser.parse_args()


def resolve(path: Path) -> Path:
    return path.expanduser().resolve()


def copy_tree(src: Path, dst: Path, force: bool) -> None:
    if src == dst:
        raise SystemExit("Refusing to prepare Gourbin WarpX in-place")
    if dst.exists():
        if not force:
            raise SystemExit(f"{dst} already exists; pass --force to replace it")
        shutil.rmtree(dst)
    shutil.copytree(
        src,
        dst,
        symlinks=True,
        ignore_dangling_symlinks=True,
        ignore=shutil.ignore_patterns(
            ".git",
            "Docs",
            "Examples",
            "Tools",
            "build",
            "build-*",
            "_deps",
            "__pycache__",
            "*.pyc",
        ),
    )


def replace_once(path: Path, needle: str, replacement: str) -> None:
    text = path.read_text(encoding="utf-8")
    if replacement in text:
        return
    if needle not in text:
        raise SystemExit(f"Could not find patch needle in {path}: {needle!r}")
    path.write_text(text.replace(needle, replacement, 1), encoding="utf-8")


def patch_top_cmake(cmake_path: Path) -> None:
    text = cmake_path.read_text(encoding="utf-8")
    overlay_block = f"""{BEGIN_MARKER}
set(GOURBIN_AMREX_OVERLAY "" CACHE PATH "Path to native_amrex_gourbin overlay")
if(GOURBIN_AMREX_OVERLAY)
    set(GOURBIN_AMREX_BUILD_STANDALONE OFF CACHE BOOL "Build standalone Gourbin driver" FORCE)
    set(GOURBIN_AMREX_INSTALL OFF CACHE BOOL "Install standalone Gourbin package" FORCE)
    add_subdirectory(${{GOURBIN_AMREX_OVERLAY}} ${{CMAKE_BINARY_DIR}}/gourbin_amrex_overlay)
endif()
{END_MARKER}

"""
    if BEGIN_MARKER not in text:
        needle = "add_subdirectory(Source/ablastr)\n"
        replace_once(cmake_path, needle, overlay_block + needle)

    text = cmake_path.read_text(encoding="utf-8")
    source_block = f"""    {BEGIN_MARKER}
    if(GOURBIN_AMREX_OVERLAY)
        add_subdirectory(Source/Gourbin)
    endif()
    {END_MARKER}
"""
    if "add_subdirectory(Source/Gourbin)" not in text:
        needle = "    add_subdirectory(Source/FieldSolver)\n"
        replace_once(cmake_path, needle, needle + source_block)


def patch_space_charge_solver(path: Path) -> None:
    include_block = f"""#ifdef WARPX_GOURBIN_RREA
#include "GourbinWarpXCoupling.H"
#endif
"""
    replace_once(
        path,
        '#include "WarpX.H"\n',
        '#include "WarpX.H"\n\n' + include_block,
    )

    hook = f"""    {CPP_BEGIN_MARKER}
#ifdef WARPX_GOURBIN_RREA
    if (gourbin::warpx::GourbinWarpXCoupling::GetInstance().BeforeFieldSolve(
            *this, getdt(0), getistep(0), gett_new(0))) {{
        return;
    }}
#endif
    {CPP_END_MARKER}

"""
    if CPP_BEGIN_MARKER in path.read_text(encoding="utf-8"):
        return
    needle = "    m_electrostatic_solver->ComputeSpaceChargeField(\n"
    replace_once(path, needle, hook + needle)


def patch_evolve(path: Path) -> None:
    include_block = f"""#ifdef WARPX_GOURBIN_RREA
#include "GourbinWarpXCoupling.H"
#endif
"""
    replace_once(
        path,
        '#include "WarpX.H"\n',
        '#include "WarpX.H"\n\n' + include_block,
    )

    hook = f"""        {CPP_BEGIN_MARKER}
#ifdef WARPX_GOURBIN_RREA
        gourbin::warpx::GourbinWarpXCoupling::GetInstance().InjectScheduledSeeds(
            *this, step, cur_time, dt[0]);
#endif
        {CPP_END_MARKER}
"""
    if CPP_BEGIN_MARKER in path.read_text(encoding="utf-8"):
        return
    needle = '        ExecutePythonCallback("particleinjection");\n'
    replace_once(path, needle, needle + "\n" + hook)


def patch_checkpoint_writer(path: Path) -> None:
    include_block = f"""#ifdef WARPX_GOURBIN_RREA
#include "GourbinWarpXCoupling.H"
#endif
"""
    replace_once(
        path,
        '#include "WarpX.H"\n',
        '#include "WarpX.H"\n\n' + include_block,
    )

    hook = f"""    {CPP_BEGIN_MARKER}
#ifdef WARPX_GOURBIN_RREA
    gourbin::warpx::GourbinWarpXCoupling::GetInstance().WriteCheckpoint(checkpointname);
#endif
    {CPP_END_MARKER}

"""
    if CPP_BEGIN_MARKER in path.read_text(encoding="utf-8"):
        return
    needle = "    WriteReducedDiagsData(checkpointname);\n"
    replace_once(path, needle, needle + "\n" + hook)


def patch_checkpoint_reader(path: Path) -> None:
    include_block = f"""#ifdef WARPX_GOURBIN_RREA
#include "GourbinWarpXCoupling.H"
#endif
"""
    replace_once(
        path,
        '#include "WarpX.H"\n',
        '#include "WarpX.H"\n\n' + include_block,
    )

    hook = f"""    {CPP_BEGIN_MARKER}
#ifdef WARPX_GOURBIN_RREA
    gourbin::warpx::GourbinWarpXCoupling::GetInstance().ReadCheckpoint(restart_chkfile);
#endif
    {CPP_END_MARKER}

"""
    if CPP_BEGIN_MARKER in path.read_text(encoding="utf-8"):
        return
    needle = """    if (m_implicit_solver) {
        m_implicit_solver->Define(this, /*from_restart=*/true);
        m_implicit_solver->CreateParticleAttributes();
    }

}
"""
    replacement = """    if (m_implicit_solver) {
        m_implicit_solver->Define(this, /*from_restart=*/true);
        m_implicit_solver->CreateParticleAttributes();
    }

""" + hook + "}\n"
    replace_once(path, needle, replacement)


def copy_overlay(overlay_dir: Path, output_dir: Path) -> None:
    overlay_source = overlay_dir / "warpx_overlay" / "Source" / "Gourbin"
    if not overlay_source.is_dir():
        raise SystemExit(f"Missing Gourbin WarpX overlay source: {overlay_source}")
    target = output_dir / "Source" / "Gourbin"
    if target.exists():
        shutil.rmtree(target)
    shutil.copytree(overlay_source, target)


def main() -> None:
    args = parse_args()
    warpx_source = resolve(args.warpx_source)
    output_dir = resolve(args.output_dir)
    overlay_dir = resolve(args.overlay_dir)

    if not (warpx_source / "CMakeLists.txt").is_file():
        raise SystemExit(f"Not a WarpX source tree: {warpx_source}")
    if not (overlay_dir / "CMakeLists.txt").is_file():
        raise SystemExit(f"Not a native_amrex_gourbin overlay tree: {overlay_dir}")

    copy_tree(warpx_source, output_dir, args.force)
    copy_overlay(overlay_dir, output_dir)
    patch_top_cmake(output_dir / "CMakeLists.txt")
    patch_space_charge_solver(output_dir / "Source" / "FieldSolver" / "WarpXSolveFieldsES.cpp")
    patch_evolve(output_dir / "Source" / "Evolve" / "WarpXEvolve.cpp")
    patch_checkpoint_writer(
        output_dir / "Source" / "Diagnostics" / "FlushFormats" / "FlushFormatCheckpoint.cpp"
    )
    patch_checkpoint_reader(output_dir / "Source" / "Diagnostics" / "WarpXIO.cpp")

    print(f"Prepared Gourbin WarpX source: {output_dir}")
    print(f"Overlay source: {overlay_dir}")
    print("Configure with -DGOURBIN_AMREX_OVERLAY=<repo>/native_amrex_gourbin")


if __name__ == "__main__":
    main()
