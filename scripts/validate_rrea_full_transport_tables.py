#!/usr/bin/env python3
"""Repository-level wrapper for the RREA full-transport table validator."""
from __future__ import annotations

import runpy
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TARGET = ROOT / "rrea_transport_tables" / "scripts" / "validate_rrea_full_transport_tables.py"
runpy.run_path(str(TARGET), run_name="__main__")
