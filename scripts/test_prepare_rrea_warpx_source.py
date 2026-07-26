#!/usr/bin/env python3
"""Regression tests for the fail-closed WarpX evolution hook ordering."""

from __future__ import annotations

import contextlib
import io
import tempfile
import unittest
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import prepare_rrea_warpx_source as prepare


SOURCE = '''#include "WarpX.H"

void WarpX::Evolve ()
{
        ExecutePythonCallback("particleinjection");
        OneStep(cur_time, dt[0], step);
        mypc->doResampling(Geom(), istep[0]+1, verbose_step);
        HandleParticlesAtBoundaries(step, cur_time, num_moved);
                ComputeSpaceChargeField( reset_fields );
}
'''


class EvolveHookOrderingTests(unittest.TestCase):
    def write_source(self, root: Path, text: str = SOURCE) -> Path:
        path = root / "WarpXEvolve.cpp"
        path.write_text(text, encoding="utf-8")
        return path

    def test_patch_places_transport_before_resampling_and_boundaries(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            path = self.write_source(Path(temp))
            prepare.patch_evolve(path)
            text = path.read_text(encoding="utf-8")
            markers = [
                "InjectScheduledSeeds(",
                "CaptureRreaPositionsBeforePush(",
                "OneStep(cur_time, dt[0], step);",
                "AfterParticlePushBeforeBoundaries(",
                "mypc->doResampling(",
                "HandleParticlesAtBoundaries(step, cur_time, num_moved);",
                "SpaceChargeSolvePurpose::Evolution",
            ]
            positions = [text.index(marker) for marker in markers]
            self.assertEqual(positions, sorted(positions))

            # Preparing an already-patched source remains deterministic.
            first = path.read_bytes()
            prepare.patch_evolve(path)
            self.assertEqual(path.read_bytes(), first)

    def test_patch_rejects_upstream_boundary_reordering(self) -> None:
        reordered = SOURCE.replace(
            "        OneStep(cur_time, dt[0], step);\n"
            "        mypc->doResampling(Geom(), istep[0]+1, verbose_step);\n"
            "        HandleParticlesAtBoundaries(step, cur_time, num_moved);\n",
            "        HandleParticlesAtBoundaries(step, cur_time, num_moved);\n"
            "        OneStep(cur_time, dt[0], step);\n"
            "        mypc->doResampling(Geom(), istep[0]+1, verbose_step);\n",
        )
        with tempfile.TemporaryDirectory() as temp:
            path = self.write_source(Path(temp), reordered)
            with self.assertRaisesRegex(SystemExit, "ordering contract"):
                prepare.patch_evolve(path)


WARPX_HEADER = """class WARPX_EXPORT WarpX
{
    void ComputeSpaceChargeField (bool reset_fields);
};
"""

FIELDS_ES_SOURCE = '''#include "WarpX.H"

void WarpX::ComputeSpaceChargeField (bool const reset_fields)
{
    m_electrostatic_solver->ComputeSpaceChargeField(
        reset_fields);
}
'''

INIT_SOURCE = '''#include "WarpX.H"

void WarpX::InitData ()
{
            ComputeSpaceChargeField(reset_fields);
}
'''

CHECKPOINT_SOURCE = '''#include "WarpX.H"

void FlushFormatCheckpoint::WriteToFile ()
{
    WriteReducedDiagsData(checkpointname);
}
'''

IO_SOURCE = '''#include "WarpX.H"

void WarpX::InitFromCheckpoint ()
{
    if (m_implicit_solver) {
        m_implicit_solver->Define(this, /*from_restart=*/true);
        m_implicit_solver->CreateParticleAttributes();
    }

}
'''

TOP_CMAKE = """project(WarpX)
add_subdirectory(Source/ablastr)
if(WarpX_FLUID)
    add_subdirectory(Source/FieldSolver)
endif()
"""


class ContainmentGuardTests(unittest.TestCase):
    """--force must never be able to delete or mutate an input tree."""

    def make_warpx_tree(self, root: Path) -> Path:
        source = root / "warpx-src"
        (source / "Source" / "FieldSolver").mkdir(parents=True)
        (source / "Source" / "Evolve").mkdir(parents=True)
        (source / "Source" / "Initialization").mkdir(parents=True)
        (source / "Source" / "Diagnostics" / "FlushFormats").mkdir(parents=True)
        (source / "Examples").mkdir()
        (source / "CMakeLists.txt").write_text(TOP_CMAKE, encoding="utf-8")
        (source / "Source" / "WarpX.H").write_text(WARPX_HEADER, encoding="utf-8")
        (source / "Source" / "FieldSolver" / "WarpXSolveFieldsES.cpp").write_text(
            FIELDS_ES_SOURCE, encoding="utf-8"
        )
        (source / "Source" / "Evolve" / "WarpXEvolve.cpp").write_text(
            SOURCE, encoding="utf-8"
        )
        (source / "Source" / "Initialization" / "WarpXInitData.cpp").write_text(
            INIT_SOURCE, encoding="utf-8"
        )
        (
            source / "Source" / "Diagnostics" / "FlushFormats"
            / "FlushFormatCheckpoint.cpp"
        ).write_text(CHECKPOINT_SOURCE, encoding="utf-8")
        (source / "Source" / "Diagnostics" / "WarpXIO.cpp").write_text(
            IO_SOURCE, encoding="utf-8"
        )
        (source / "sentinel.txt").write_text("pristine\n", encoding="utf-8")
        (source / "Examples" / "CMakeLists.txt").write_text(
            "# WarpX application sources must survive preparation.\n",
            encoding="utf-8",
        )
        return source

    def make_overlay_tree(self, root: Path) -> Path:
        overlay = root / "overlay"
        (overlay / "warpx_overlay" / "Source" / "Rrea").mkdir(parents=True)
        (overlay / "CMakeLists.txt").write_text(
            "project(RreaAmrexFieldSolver)\n", encoding="utf-8"
        )
        (overlay / "warpx_overlay" / "Source" / "Rrea" / "RreaRng.H").write_text(
            "// overlay marker\n", encoding="utf-8"
        )
        (overlay / "sentinel.txt").write_text("pristine\n", encoding="utf-8")
        return overlay

    def run_main(self, warpx: Path, overlay: Path, output: Path) -> None:
        argv = [
            "prepare_rrea_warpx_source.py",
            "--warpx-source", str(warpx),
            "--output-dir", str(output),
            "--overlay-dir", str(overlay),
            "--force",
        ]
        original = sys.argv
        sys.argv = argv
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                prepare.main()
        finally:
            sys.argv = original

    def assert_refused(self, warpx: Path, overlay: Path, output: Path) -> None:
        with self.assertRaisesRegex(SystemExit, "Refusing --output-dir"):
            self.run_main(warpx, overlay, output)

    def test_output_containing_or_inside_inputs_is_refused_without_deletion(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            warpx = self.make_warpx_tree(root)
            overlay = self.make_overlay_tree(root)

            # Output equal to, containing, or inside the WarpX tree.
            self.assert_refused(warpx, overlay, warpx)
            self.assert_refused(warpx, overlay, root)
            self.assert_refused(warpx, overlay, warpx / "Source")
            # Output containing or inside the overlay tree.
            self.assert_refused(warpx, overlay, overlay)
            self.assert_refused(warpx, overlay, overlay / "warpx_overlay")

            # The guard fired before any copy or removal: both inputs intact.
            self.assertEqual(
                (warpx / "sentinel.txt").read_text(encoding="utf-8"), "pristine\n"
            )
            self.assertEqual(
                (overlay / "sentinel.txt").read_text(encoding="utf-8"), "pristine\n"
            )
            self.assertTrue((warpx / "Source" / "WarpX.H").is_file())
            self.assertTrue(
                (overlay / "warpx_overlay" / "Source" / "Rrea" / "RreaRng.H").is_file()
            )

    def test_disjoint_output_prepares_and_inputs_stay_pristine(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            warpx = self.make_warpx_tree(root)
            overlay = self.make_overlay_tree(root)
            output = root / "prepared"

            self.run_main(warpx, overlay, output)
            self.assertTrue((output / "Source" / "Rrea" / "RreaRng.H").is_file())
            self.assertTrue((output / "Examples" / "CMakeLists.txt").is_file())
            patched_cmake = (output / "CMakeLists.txt").read_text(encoding="utf-8")
            self.assertIn("BEGIN RREA AMREX OVERLAY", patched_cmake)
            evolve = (output / "Source" / "Evolve" / "WarpXEvolve.cpp").read_text(
                encoding="utf-8"
            )
            self.assertIn("AfterParticlePushBeforeBoundaries(", evolve)

            # Inputs untouched by the full prepare.
            self.assertNotIn(
                "RREA",
                (warpx / "CMakeLists.txt").read_text(encoding="utf-8"),
            )
            self.assertEqual(
                (warpx / "sentinel.txt").read_text(encoding="utf-8"), "pristine\n"
            )

            # A --force re-run replaces the output and still spares the inputs.
            self.run_main(warpx, overlay, output)
            self.assertTrue((output / "Source" / "Rrea" / "RreaRng.H").is_file())
            self.assertEqual(
                (warpx / "sentinel.txt").read_text(encoding="utf-8"), "pristine\n"
            )


if __name__ == "__main__":
    unittest.main()
