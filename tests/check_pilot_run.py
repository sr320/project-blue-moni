#!/usr/bin/env python3
"""Check a real pilot run on the fixtures (make real-run; CI).

    python3 tests/check_pilot_run.py results/test/TEST2026_FIXTURE_WGBS/pilot/TEST [--filtered]

The test profile pilots S1, a directional library, S3, the same reads
listed read 2 first, and S4, S1's reads deposited as two runs (700 and 800
pairs). The pilot must call S1 and S4 directional and S3 swapped, must read
S4's larger run, and must have read an M-bias table for each. With --filtered (a run with
--filter_non_conversion true) the same must hold, the filter must be recorded,
and every report must say what the filter removed.
"""
import csv
import json
import sys
from pathlib import Path

d = Path(sys.argv[1])
pilot = json.loads((d / "pilot.json").read_text())
filtered = "--filtered" in sys.argv[2:]
recorded = pilot["params"]["non_conversion_filter"]
assert bool(recorded) == filtered, f"non_conversion_filter recorded as {recorded!r}"
if filtered:
    for report in (d / "reports").glob("*.align_report.txt"):
        assert "Non-conversion filter:" in report.read_text(), f"{report.name}: no filter line"
kinds = {sid: s["library_type"] for sid, s in pilot["samples"].items()}
print(json.dumps(pilot["suggestion"], indent=2))
for sid, s in pilot["samples"].items():
    print(sid, s["library_type"], "; ".join(s["evidence"]))
assert kinds == {"S1": "directional", "S3": "complementary", "S4": "directional"}, kinds
s = pilot["suggestion"]
assert s["library_type"] == "directional" and s["bismark_mode_args"] == "" and s["swap_mates"] == ["S3"], s
with (d / "pilot.tsv").open() as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))
assert len(rows) == 9, len(rows)
rate = {(r["sample_id"], r["mode"]): float(r["mapping_pct"]) for r in rows}
assert rate[("S1", "directional")] > 50 and rate[("S1", "pbat")] < 5, rate
assert rate[("S3", "pbat")] > 50 and rate[("S3", "directional")] < 5, rate
s4_pairs = {int(r["pairs_or_reads"]) for r in rows if r["sample_id"] == "S4"}
assert all(700 < n <= 800 for n in s4_pairs), f"S4 pilot read {s4_pairs} pairs, not its larger run (800)"
with (d / "pilot_mbias.tsv").open() as fh:
    mbias = list(csv.DictReader(fh, delimiter="\t"))
assert {r["sample_id"] for r in mbias} == {"S1", "S3", "S4"}, "no M-bias rows for a pilot library"
assert {r["read"] for r in mbias} == {"1", "2"}
print("pilot run OK")
