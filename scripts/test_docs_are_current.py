"""Guards that keep the doc set honest without anyone re-reading it.

Documentation drifted three times in one day (2026-08-02): a policy cited a
manifest tool that has never existed, AGENTS.md pinned a panel count that
changed that morning, and a runbook pointed monitoring at the wrong run
directory.  Each was found by hand, twice by an agent audit.  These checks
turn the mechanically checkable part of that job into a test, so the same
class of error fails in CI instead of in a reader's hands.

SCOPE, stated narrowly on purpose: this catches DANGLING FILE REFERENCES, an
incomplete index, a transcribed suite count, and a value restated in the same
paragraph that names the constant owning it.  It does NOT judge prose, and it
does NOT catch a bare transcribed altitude, rank count or run directory that
cites no owner -- those need a human or an agent.  Of the three drifts above it
would have caught the first only.  Do not read a green run as "the docs are
correct": on 2026-08-10 this suite was fully green while the architecture guide
was a week stale on the physics.
"""

from __future__ import annotations

import re
import subprocess
from pathlib import Path, PurePosixPath

import pytest

ROOT = Path(__file__).resolve().parent.parent

DOCS = (
    "AGENTS.md",
    "CLAUDE.md",
    "README.md",
    "docs/README.md",
    "docs/RREA_RERUN_GUIDE.md",
    "docs/OLIVIA_CONNECTION_AND_2FA.md",
    "docs/OLIVIA_COMMAND_WORKFLOW_NOTES.md",
    "docs/RREA_WARPX_AMREX_ARCHITECTURE_GUIDE.tex",
    "native_amrex_rrea/README.md",
    "EFIELD_profile/README.md",
)

# A reference may legitimately name something that is not a tracked file.  Each
# entry states WHY, so the list cannot quietly become a place to silence real
# breakage.
REFERENCE_EXEMPTIONS = {
    # Output-file suffixes, not paths.
    ".optical.csv": "suffix of a generated companion CSV",
    ".waveform.csv": "suffix of a generated companion CSV",
    # Pristine WarpX 26.06 sources, patched by the overlay at prepare time and
    # never vendored here.
    "FlushFormatCheckpoint.cpp": "upstream WarpX source",
    "Source/Evolve/WarpXEvolve.cpp": "upstream WarpX source",
    "Source/FieldSolver/WarpXSolveFieldsES.cpp": "upstream WarpX source",
    "Source/Initialization/WarpXInitData.cpp": "upstream WarpX source",
    "Source/WarpX.H": "upstream WarpX source",
    "WarpXEvolve.cpp": "upstream WarpX source",
    "WarpXIO.cpp": "upstream WarpX source",
    # Generated capture output. Named by the docs, produced by a run, never
    # tracked -- so resolving these against the working tree only passes on a
    # machine that happens to hold a pulled capture.
    "rrea_reduced.csv": "generated capture output",
    "particle_moments.csv": "generated capture output",
    "current_profile.csv": "generated capture output",
    "manifest.json": "ships with the gitignored transport bundle",
    # Operator's own notes, deliberately gitignored (.gitignore:19).
    "REMOTE_OLIVIA.md": "gitignored operator notes, not a repo document",
    # Untracked but explicitly PROTECTED by AGENTS.md, "Repository policy".
    "scripts/build_code_bundle.py": "protected untracked artifact",
}

_REFERENCE = re.compile(
    r"(?:\\path\{|`|\\code\{)"
    r"([A-Za-z0-9_./-]+\.(?:py|sh|sbatch|json|csv|tex|md|H|cpp))"
    r"[`}]"
)


def _referenced_paths(doc: str) -> set[str]:
    text = (ROOT / doc).read_text(encoding="utf-8", errors="replace")
    return {
        name for name in _REFERENCE.findall(text)
        if not name.startswith(("http", "/cluster"))
    }


def _tracked_files() -> tuple[str, ...]:
    """Every tracked path, as git sees it.

    Resolving against the WORKING TREE instead would pass on any machine that
    happens to hold generated output or gitignored notes -- which is how the
    first version of this test was green by accident, while a fresh clone
    would have failed it.
    """
    out = subprocess.run(["git", "ls-files"], cwd=ROOT,
                         capture_output=True, text=True, check=True).stdout
    return tuple(line.strip() for line in out.splitlines() if line.strip())


TRACKED = _tracked_files()


def _is_satisfied(name: str) -> bool:
    """True when a reference names a tracked file or an exempt one.

    Docs legitimately abbreviate: a bare basename, or a partial path such as
    warpx_overlay/Source/Rrea/RreaWarpXCoupling.cpp for a file that lives
    under native_amrex_rrea/.  Suffix matching accepts those and still
    rejects a name that matches nothing.
    """
    if name in REFERENCE_EXEMPTIONS or PurePosixPath(name).name in REFERENCE_EXEMPTIONS:
        return True
    return any(tracked == name or tracked.endswith("/" + name)
               for tracked in TRACKED)


@pytest.mark.parametrize("doc", DOCS)
def test_every_file_a_doc_names_is_tracked_or_exempt(doc: str) -> None:
    """A doc that points at a deleted or renamed file is worse than silent.

    This is exactly how `extract_rrea_photon_band_series.py` would have
    outlived its rename, and how AGENTS.md came to cite
    `rrea_table_generation/build_manifest.py`, which never existed.
    """
    dangling = sorted(
        name for name in _referenced_paths(doc) if not _is_satisfied(name)
    )
    assert not dangling, f"{doc} names files that are not tracked: {dangling}"


def test_reference_exemptions_are_all_still_used() -> None:
    """An exemption for a reference no longer made is dead weight."""
    referenced: set[str] = set()
    for doc in DOCS:
        referenced |= _referenced_paths(doc)
    referenced |= {PurePosixPath(name).name for name in referenced}
    unused = sorted(set(REFERENCE_EXEMPTIONS) - referenced)
    assert not unused, f"exemptions no longer referenced by any doc: {unused}"


def test_doc_index_lists_every_live_document() -> None:
    """docs/README.md is the index; an unlisted doc is an unfindable one."""
    index = (ROOT / "docs" / "README.md").read_text(encoding="utf-8")
    unlisted = [
        path.name for path in sorted((ROOT / "docs").iterdir())
        if path.suffix in (".md", ".tex")
        and path.name != "README.md"
        and path.name not in index
    ]
    assert not unlisted, f"docs/README.md does not list: {unlisted}"


# Counts that have a code owner and have already drifted: the suite total
# (304 -> 320 in one day) and the multiband figure's panel count (9 -> 10 in one
# morning, while AGENTS.md still pinned the old value). Matching only "NNN
# passed" would have caught neither -- no doc ever used that phrasing, and the
# drift that actually happened was a PANEL count.
_TRANSCRIBED_COUNT = re.compile(
    r"\b\d{3,}\s+(?:passed|tests? pass)"
    r"|\b(?:\d+|one|two|three|four|five|six|seven|eight|nine|ten)[- ]panel\b",
    re.IGNORECASE,
)


# Policy and index files must POINT at counts, never copy them. The
# architecture guide is exempt because describing a figure is its job -- it
# legitimately says the waveform CLI writes a three-panel figure -- and that
# prose is what an agent audit checks.
POINTER_ONLY_DOCS = ("AGENTS.md", "CLAUDE.md", "README.md", "docs/README.md")


@pytest.mark.parametrize("doc", POINTER_ONLY_DOCS)
def test_policy_docs_do_not_transcribe_a_count_they_do_not_own(doc: str) -> None:
    """Counts owned by code must be pointed at, never copied into policy.

    AGENTS.md pinned "frozen 9-panel multiband layout" and was stale the
    morning a tenth panel landed.
    """
    text = (ROOT / doc).read_text(encoding="utf-8", errors="replace")
    counts = _TRANSCRIBED_COUNT.findall(text)
    assert not counts, f"{doc} transcribes a count it does not own: {counts}"


def test_the_count_guard_would_catch_the_drift_that_happened() -> None:
    """Pin the guard against the real regressions, so it cannot go vacuous.

    Its first version matched only "NNN passed" and would have caught neither
    incident it cited as motivation.
    """
    assert _TRANSCRIBED_COUNT.findall("frozen 9-panel multiband layout")
    assert _TRANSCRIBED_COUNT.findall("a ten-panel figure")
    assert _TRANSCRIBED_COUNT.findall("320 passed, zero skips")
    assert not _TRANSCRIBED_COUNT.findall("the panels share one timeline")


# A passage that NAMES a constant as the owner of a value, and then states the
# value anyway, is the drift that cost the most on 2026-08-10: the architecture
# guide said slab altitudes "live once in BAND_SPECIES, which owns the values"
# and then transcribed 16 km -- stale since the constant moved to 15, and
# teaching readers that a fixed clipping bug was deliberate design.  Naming an
# owner is the good habit; restating what it owns in the same breath is the
# defect, and it is mechanically checkable where a bare number is not.
_OWNER_DECLARATION = re.compile(
    r"owns the values?|lives? once in|is the single owner", re.IGNORECASE)
# LaTeX writes "16\,km", so the pattern must match a LITERAL backslash: that is
# regex \\, i.e. r"\\," here. Writing r"\," would mean "escaped comma", match
# nothing, and fail OPEN -- worse than having no guard, which is why the
# companion test below pins it against the real text.
_VALUE_WITH_UNIT = re.compile(
    r"\d[\d.]*\s*(?:\\,)?\s*(?:km|kV/m|MeV|keV|eV|ns)\b")


@pytest.mark.parametrize("doc", DOCS)
def test_a_doc_that_names_an_owner_does_not_also_state_its_value(doc: str) -> None:
    """Cite the owner or state the value -- doing both is how they drift apart.

    Scoped per PARAGRAPH: the real defect split its owner clause and its number
    across semicolons, so a sentence-scoped check misses it entirely.
    """
    text = (ROOT / doc).read_text(encoding="utf-8", errors="replace")
    offenders = [
        " ".join(para.split())[:120]
        for para in re.split(r"\n\s*\n", text)
        if _OWNER_DECLARATION.search(para) and _VALUE_WITH_UNIT.search(para)
    ]
    assert not offenders, (
        f"{doc} names a constant as owner and states its value anyway: {offenders}")


def test_the_owner_guard_would_catch_the_slab_altitude_drift() -> None:
    """Pin this guard against the real text too, for the same reason.

    Both halves matter: the paragraph scoping (a semicolon split hides it) and
    the backslash escaping (a naive \\, pattern matches nothing at all).
    """
    drifted = (
        r"Slab altitudes live once in \code{BAND\_SPECIES}, which owns the "
        r"values; they differ on purpose, and at the time of writing are "
        r"photons at 16\,km\,MSL, the exact TOP of the profiled domain."
    )
    assert _OWNER_DECLARATION.search(drifted)
    assert _VALUE_WITH_UNIT.search(drifted)
    # The fix: keep the owner, drop the value.
    fixed = (
        r"Slab altitudes live once in \code{BAND\_SPECIES}, which owns the "
        r"values; they differ on purpose, and both sit strictly inside the "
        r"profiled altitude domain."
    )
    assert not _VALUE_WITH_UNIT.search(fixed)
    # And a paragraph that quotes a value WITHOUT claiming an owner is fine --
    # the guide legitimately does this everywhere.
    assert not _OWNER_DECLARATION.search(r"a Mie mean free path of $\sim$16\,m")
