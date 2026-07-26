#!/usr/bin/env python3
"""Prepare a source-built WarpX tree with the RREA coupling overlay.

This script is intentionally deterministic and refuses to modify the pristine
upstream WarpX checkout.  It copies WarpX into a build source directory, copies
native_amrex_rrea/warpx_overlay/Source/Rrea into that tree, and applies
small CMake/source hooks so the custom conductivity-Poisson solve can replace
WarpX's default electrostatic Poisson update when rrea.enable=1.
"""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path


BEGIN_MARKER = "# BEGIN RREA AMREX OVERLAY"
END_MARKER = "# END RREA AMREX OVERLAY"
CPP_BEGIN_MARKER = "// BEGIN RREA HOOK"
CPP_END_MARKER = "// END RREA HOOK"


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
        raise SystemExit("Refusing to prepare RREA WarpX in-place")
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
set(RREA_AMREX_OVERLAY "" CACHE PATH "Path to native_amrex_rrea overlay")
if(RREA_AMREX_OVERLAY)
    set(RREA_AMREX_INSTALL OFF CACHE BOOL "Install standalone RREA package" FORCE)
    add_subdirectory(${{RREA_AMREX_OVERLAY}} ${{CMAKE_BINARY_DIR}}/rrea_amrex_overlay)
endif()
{END_MARKER}

"""
    if BEGIN_MARKER not in text:
        needle = "add_subdirectory(Source/ablastr)\n"
        replace_once(cmake_path, needle, overlay_block + needle)

    text = cmake_path.read_text(encoding="utf-8")
    source_block = f"""    {BEGIN_MARKER}
    if(RREA_AMREX_OVERLAY)
        add_subdirectory(Source/Rrea)
    endif()
    {END_MARKER}
"""
    if "add_subdirectory(Source/Rrea)" not in text:
        needle = "    add_subdirectory(Source/FieldSolver)\n"
        replace_once(cmake_path, needle, needle + source_block)


def patch_space_charge_solver(path: Path) -> None:
    include_block = """#ifdef WARPX_RREA
#include "RreaWarpXCoupling.H"
#endif
"""
    replace_once(
        path,
        '#include "WarpX.H"\n',
        '#include "WarpX.H"\n\n' + include_block,
    )

    replace_once(
        path,
        "void WarpX::ComputeSpaceChargeField (bool const reset_fields)\n",
        "void WarpX::ComputeSpaceChargeField (\n"
        "    bool const reset_fields\n"
        "#ifdef WARPX_RREA\n"
        "    , rrea::warpx::SpaceChargeSolvePurpose const purpose\n"
        "#endif\n"
        ")\n",
    )

    hook = f"""    {CPP_BEGIN_MARKER}
#ifdef WARPX_RREA
    if (rrea::warpx::RreaWarpXCoupling::GetInstance().BeforeFieldSolve(
            *this, getdt(0), getistep(0), gett_new(0), purpose)) {{
        return;
    }}
#endif
    {CPP_END_MARKER}

"""
    if CPP_BEGIN_MARKER in path.read_text(encoding="utf-8"):
        replace_once(
            path,
            "            *this, getdt(0), getistep(0), gett_new(0))) {\n",
            "            *this, getdt(0), getistep(0), gett_new(0), purpose)) {\n",
        )
        return
    needle = "    m_electrostatic_solver->ComputeSpaceChargeField(\n"
    replace_once(path, needle, hook + needle)


def patch_evolve(path: Path) -> None:
    include_block = """#ifdef WARPX_RREA
#include "RreaWarpXCoupling.H"
#endif
"""
    replace_once(
        path,
        '#include "WarpX.H"\n',
        '#include "WarpX.H"\n\n' + include_block,
    )

    injection_hook = f"""        {CPP_BEGIN_MARKER}
#ifdef WARPX_RREA
        rrea::warpx::RreaWarpXCoupling::GetInstance().InjectScheduledSeeds(
            *this, step, cur_time, dt[0]);
#endif
        {CPP_END_MARKER}
"""
    text = path.read_text(encoding="utf-8")
    if "InjectScheduledSeeds(" not in text:
        needle = '        ExecutePythonCallback("particleinjection");\n'
        replace_once(path, needle, needle + "\n" + injection_hook)

    transport_hook = """#ifdef WARPX_RREA
        rrea::warpx::RreaWarpXCoupling::GetInstance().CaptureRreaPositionsBeforePush(
            *this, step);
#endif
        OneStep(cur_time, dt[0], step);
#ifdef WARPX_RREA
        rrea::warpx::RreaWarpXCoupling::GetInstance().AfterParticlePushBeforeBoundaries(
            *this, step, cur_time, dt[0]);
#endif
"""
    if "AfterParticlePushBeforeBoundaries(" not in path.read_text(encoding="utf-8"):
        replace_once(
            path,
            "        OneStep(cur_time, dt[0], step);\n",
            transport_hook,
        )

    replace_once(
        path,
        "                ComputeSpaceChargeField( reset_fields );\n",
        "#ifdef WARPX_RREA\n"
        "                ComputeSpaceChargeField(\n"
        "                    reset_fields,\n"
        "                    rrea::warpx::SpaceChargeSolvePurpose::Evolution );\n"
        "#else\n"
        "                ComputeSpaceChargeField( reset_fields );\n"
        "#endif\n",
    )

    # This ordering is a physics contract, not just a convenient insertion
    # point.  RREA must see the pushed chord while the escaping parent still
    # exists, and generic resampling must not run before the atomic secondary
    # groups have been committed.  Fail while preparing the source if a WarpX
    # update moves any of these anchors around the hooks.
    text = path.read_text(encoding="utf-8")
    ordered_markers = (
        "InjectScheduledSeeds(",
        "CaptureRreaPositionsBeforePush(",
        "        OneStep(cur_time, dt[0], step);",
        "AfterParticlePushBeforeBoundaries(",
        "        mypc->doResampling(",
        "        HandleParticlesAtBoundaries(step, cur_time, num_moved);",
        "                    rrea::warpx::SpaceChargeSolvePurpose::Evolution );",
    )
    positions = []
    for marker in ordered_markers:
        position = text.find(marker)
        if position < 0:
            raise SystemExit(
                f"Could not certify RREA evolution ordering in {path}: "
                f"missing {marker!r}"
            )
        positions.append(position)
    if positions != sorted(positions) or len(set(positions)) != len(positions):
        rendered = ", ".join(
            f"{marker!r}@{position}"
            for marker, position in zip(ordered_markers, positions, strict=False)
        )
        raise SystemExit(
            "RREA evolution ordering contract is not satisfied in "
            f"{path}: {rendered}"
        )


def patch_warpx_header(path: Path) -> None:
    declaration = """#ifdef WARPX_RREA
namespace rrea::warpx {
enum class SpaceChargeSolvePurpose;
}
#endif

"""
    replace_once(
        path,
        "class WARPX_EXPORT WarpX\n",
        declaration + "class WARPX_EXPORT WarpX\n",
    )
    replace_once(
        path,
        "    void ComputeSpaceChargeField (bool reset_fields);\n",
        "    void ComputeSpaceChargeField (\n"
        "        bool reset_fields\n"
        "#ifdef WARPX_RREA\n"
        "        , rrea::warpx::SpaceChargeSolvePurpose purpose\n"
        "#endif\n"
        "    );\n",
    )


def patch_initialization(path: Path) -> None:
    include_block = """#ifdef WARPX_RREA
#include "RreaWarpXCoupling.H"
#endif
"""
    replace_once(
        path,
        '#include "WarpX.H"\n',
        '#include "WarpX.H"\n\n' + include_block,
    )
    replace_once(
        path,
        "            ComputeSpaceChargeField(reset_fields);\n",
        "#ifdef WARPX_RREA\n"
        "            ComputeSpaceChargeField(\n"
        "                reset_fields,\n"
        "                rrea::warpx::SpaceChargeSolvePurpose::Initialization);\n"
        "#else\n"
        "            ComputeSpaceChargeField(reset_fields);\n"
        "#endif\n",
    )


def patch_checkpoint_writer(path: Path) -> None:
    include_block = """#ifdef WARPX_RREA
#include "RreaWarpXCoupling.H"
#endif
"""
    replace_once(
        path,
        '#include "WarpX.H"\n',
        '#include "WarpX.H"\n\n' + include_block,
    )

    hook = f"""    {CPP_BEGIN_MARKER}
#ifdef WARPX_RREA
    rrea::warpx::RreaWarpXCoupling::GetInstance().WriteCheckpoint(checkpointname);
#endif
    {CPP_END_MARKER}

"""
    if CPP_BEGIN_MARKER in path.read_text(encoding="utf-8"):
        return
    needle = "    WriteReducedDiagsData(checkpointname);\n"
    replace_once(path, needle, needle + "\n" + hook)


def patch_checkpoint_reader(path: Path) -> None:
    include_block = """#ifdef WARPX_RREA
#include "RreaWarpXCoupling.H"
#endif
"""
    replace_once(
        path,
        '#include "WarpX.H"\n',
        '#include "WarpX.H"\n\n' + include_block,
    )

    hook = f"""    {CPP_BEGIN_MARKER}
#ifdef WARPX_RREA
    rrea::warpx::RreaWarpXCoupling::GetInstance().ReadCheckpoint(restart_chkfile);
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
    overlay_source = overlay_dir / "warpx_overlay" / "Source" / "Rrea"
    if not overlay_source.is_dir():
        raise SystemExit(f"Missing RREA WarpX overlay source: {overlay_source}")
    target = output_dir / "Source" / "Rrea"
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
        raise SystemExit(f"Not a native_amrex_rrea overlay tree: {overlay_dir}")

    # --force removes output_dir recursively; never allow it to contain (or
    # live inside) an input tree, or the pristine sources would be deleted or
    # mutated.
    for label, source_root in (
        ("--warpx-source", warpx_source),
        ("--overlay-dir", overlay_dir),
    ):
        if output_dir == source_root or output_dir in source_root.parents:
            raise SystemExit(
                f"Refusing --output-dir {output_dir}: it contains the {label} tree"
            )
        if source_root in output_dir.parents:
            raise SystemExit(
                f"Refusing --output-dir {output_dir}: it is nested inside the {label} tree"
            )

    copy_tree(warpx_source, output_dir, args.force)
    copy_overlay(overlay_dir, output_dir)
    patch_top_cmake(output_dir / "CMakeLists.txt")
    patch_warpx_header(output_dir / "Source" / "WarpX.H")
    patch_space_charge_solver(output_dir / "Source" / "FieldSolver" / "WarpXSolveFieldsES.cpp")
    patch_evolve(output_dir / "Source" / "Evolve" / "WarpXEvolve.cpp")
    patch_initialization(output_dir / "Source" / "Initialization" / "WarpXInitData.cpp")
    patch_checkpoint_writer(
        output_dir / "Source" / "Diagnostics" / "FlushFormats" / "FlushFormatCheckpoint.cpp"
    )
    patch_checkpoint_reader(output_dir / "Source" / "Diagnostics" / "WarpXIO.cpp")

    print(f"Prepared RREA WarpX source: {output_dir}")
    print(f"Overlay source: {overlay_dir}")
    print("Configure with -DRREA_AMREX_OVERLAY=<repo>/native_amrex_rrea")


if __name__ == "__main__":
    main()
