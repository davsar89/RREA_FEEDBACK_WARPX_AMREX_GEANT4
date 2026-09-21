#!/usr/bin/env python3
"""Read the kinetic arena audit records and size the per-history pool.

`rrea.gpu_kinetic_arena_audit=1` makes every GPU kinetic batch print one
RREA_KINETIC_ARENA line. Two quantities are kept apart on purpose:

  max_bytes  hypothetical cumulative aligned demand per history, INCLUDING
             requests that spilled to the device heap. This is what a pool
             would have to hold to satisfy every request from the pool.
  pool_high  actual bump-pointer consumption, EXCLUDING spilled requests.

With `gpu_kinetic_arena_kib=0` the heap serves everything and both pool
figures are zero. With a capacity and spilling enabled, demand above capacity
is legitimate and shows up as a positive spill count rather than an abort.

REQUIRE_SPILL=1 demands that the spill branch actually executed; REQUIRE_SPILL=0
demands that it did not. A gate that passes at an adequate capacity with zero
spills does not validate the fallback -- only a forced spill does.

The demand is cumulative aligned allocation, not peak live allocation, and not
CUDA heap bytes including allocator metadata.

Usage: check_kinetic_arena_audit.py EXPECTED_STRIDE_BYTES LOG...
"""

import json
import os
from pathlib import Path
import sys

if len(sys.argv) < 3:
    raise SystemExit(
        "Usage: check_kinetic_arena_audit.py EXPECTED_STRIDE_BYTES LOG..."
    )

expected = int(sys.argv[1])
required = int(os.environ.get("REQUIRE_SPILL", "-1"))
if expected < 0 or required not in (-1, 0, 1):
    raise SystemExit("Invalid stride or REQUIRE_SPILL")

prefix = "RREA_KINETIC_ARENA "
keys = {
    "histories", "stride", "max_bytes", "requests", "bytes",
    "pool_high", "spills", "spill_bytes",
}
rows = []

for filename in sys.argv[2:]:
    found = 0
    for line in Path(filename).read_text().splitlines():
        if not line.startswith(prefix):
            continue
        row = json.loads(line[len(prefix):])
        if set(row) != keys:
            raise SystemExit("Unexpected audit schema")
        if any(type(row[k]) is not int or row[k] < 0 for k in keys):
            raise SystemExit("Invalid audit value")
        if row["histories"] == 0 or row["stride"] != expected:
            raise SystemExit("Wrong workload or allocator treatment")
        if not (
            row["max_bytes"] <= row["bytes"]
            <= row["histories"] * row["max_bytes"]
        ):
            raise SystemExit("Inconsistent demand accounting")
        if row["pool_high"] > expected or row["pool_high"] > row["max_bytes"]:
            raise SystemExit("Invalid actual pool usage")
        if row["spills"] > row["requests"] or row["spill_bytes"] > row["bytes"]:
            raise SystemExit("Invalid spill accounting")
        if (row["spills"] == 0) != (row["spill_bytes"] == 0):
            raise SystemExit("Inconsistent spill count/bytes")
        if expected == 0 and any(
            row[k] for k in ("pool_high", "spills", "spill_bytes")
        ):
            raise SystemExit("Heap-only arm reported pool activity")
        if (
            expected and row["spills"] == 0
            and row["pool_high"] != row["max_bytes"]
        ):
            raise SystemExit("Unspilled pool demand/usage mismatch")
        rows.append(row)
        found += 1
    if found == 0:
        raise SystemExit("No executed arena audit in " + filename)

spills = sum(r["spills"] for r in rows)
if required != -1 and bool(spills) != bool(required):
    raise SystemExit("Spill branch requirement not met")

high = max(r["max_bytes"] for r in rows)
requests = sum(r["requests"] for r in rows)
if high == 0 or requests == 0:
    raise SystemExit("No allocation workload exercised")

# An experimental 25% margin, rounded upward to KiB. The margin is not a proof
# that a longer history will fit; with spilling the protection is the fallback,
# and with arena_spill=0 it is the fail-closed capacity check.
kib = (5 * high + 4095) // 4096
print(json.dumps({
    "batches": len(rows),
    "histories": sum(r["histories"] for r in rows),
    "allocation_requests": requests,
    "max_monotonic_bytes_per_history": high,
    "pool_high": max(r["pool_high"] for r in rows),
    "spill_allocations": spills,
    "spill_bytes": sum(r["spill_bytes"] for r in rows),
    "suggested_arena_kib": kib,
    "pool_bytes_at_8192_slots": 8192 * kib * 1024,
}, indent=2))
