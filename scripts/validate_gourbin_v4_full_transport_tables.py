#!/usr/bin/env python3
"""Repository-level wrapper for the schema-4 Gourbin table validator."""
from __future__ import annotations

import runpy
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TARGET = ROOT / "gourbin_rrea_mc_pic_v4_full_transport_table_set" / "scripts" / "validate_gourbin_v4_full_transport_tables.py"
runpy.run_path(str(TARGET), run_name="__main__")
