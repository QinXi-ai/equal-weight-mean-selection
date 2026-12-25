"""Reconstruct the rational targets and check every compressed law in a family.

This module can be run on a clean Python installation. No optimizer is used.
Each key names one deterministic sequence of moment equations.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import redirect_stdout
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import sys
import time

if not __debug__:
    raise RuntimeError("Assertions are required. Remove -O and unset PYTHONOPTIMIZE.")

import baseline_replay as base
import projected_laws as proj
import projected_plan

ROOT = Path(__file__).resolve().parent
BASE = "shm_baseline_full1.jsonl"
BATCHES = tuple(range(1, 22))


def read(name):
    return json.loads((ROOT / name).read_bytes())


def baseline_records():
    with (ROOT / BASE).open(encoding="utf-8") as f:
        header, *entries, end = map(json.loads, f)
    assert end == {"complete": True, "records": 1029} and len(entries) == 1029
    plan = read("baseline_plan1.json")
    assert header["groups"] == plan["groups"] and header["code"] == plan["code"]
    assert len(header["code"]) == 73 and len(header["groups"]) == 42
    for name, expected in header["code"].items():
        assert base.digest(ROOT / name) == expected, name
    assert len(set(header["chosen"])) == 1029
    assert set(header["chosen"]) == set(plan["size"]) == {x["key"] for x in entries}
    assert set(header["chosen"]) == set().union(*map(set, header["groups"].values()))
    records = {}
    for entry in entries:
        k, record = entry["key"], entry["data"]
        record.pop("seconds")
        assert record["file"] == base.cat.file(k).relative_to(ROOT).as_posix()
        assert record["bytes"] == plan["size"][k] and record["output"]
        records[k] = (record["file"], record["bytes"], record["sha256"], record, None)
    assert sum(x[1] for x in records.values()) == 24825361260
    return records


def projected_records(batches=BATCHES):
    records = {}
    cells = set()
    for batch in batches:
        assert batch in BATCHES
        manifest = read(f"projected_cert{batch}.json")
        with (ROOT / f"projected_cert{batch}.csv").open(encoding="utf-8-sig", newline="") as f:
            table = list(csv.DictReader(f))
        for cell, line in zip(manifest, table, strict=True):
            d, n = cell["d"], cell["n"]
            assert line == {k: str(v) for k, v in cell.items() if k != "rows"}
            assert (d, n) not in cells
            cells.add((d, n))
            b, rows = proj.plan(d, n, projected_plan.TABLE[d, n])
            assert str(b) == cell["b"]
            for row, target in zip(rows, cell["rows"], strict=True):
                key = proj.key_for(d, n, b, row)
                assert key == target["key"] and key not in records
                rel = proj.path(key).relative_to(ROOT).as_posix()
                records[key] = (rel, target["size"], target["sha256"], target, (d, n, b, row))
            for k in ("size", "profiles", "laws", "atoms"):
                assert cell[k] == sum(r[k] for r in cell["rows"])
    if tuple(batches) == BATCHES:
        assert len(cells) == 58 and len(records) == 4511
        assert sum(x[1] for x in records.values()) == 11940421336
        assert sum(x[3]["laws"] for x in records.values()) == 15514680
        assert sum(x[3]["atoms"] for x in records.values()) == 358345861
    return records


def check_one(key, item):
    """Return only after exact arithmetic and the complete record agree."""
    name, size, digest, expected, args = item
    p = ROOT / name
    before = p.stat()
    assert before.st_size == size, key
    if args is None:
        got_key, got = base.work(key)
        assert got_key == key
        got.pop("seconds")
    else:
        try:
            with redirect_stdout(io.StringIO()):
                got = proj.run_row(*args)
        finally:
            proj.clear()
            proj.fast_low.entries.cache_clear()
    assert got == expected, (key, got, expected)
    assert got["sha256"] == digest
    after = p.stat()
    assert (before.st_size, before.st_mtime_ns) == (after.st_size, after.st_mtime_ns)
    return key, digest


def replay(records, jobs):
    start = time.monotonic()
    seen = set()
    total = 0
    with ProcessPoolExecutor(max_workers=jobs, initializer=base.init) as pool:
        pending = {pool.submit(check_one, k, records[k]): k
                   for k in sorted(records, key=lambda k: (-records[k][1], k))}
        for future in as_completed(pending):
            key, sha = future.result()
            assert pending[future] == key and key not in seen and sha == records[key][2]
            seen.add(key)
            total += records[key][1]
            if len(seen) <= 3 or len(seen) % 25 == 0 or len(seen) == len(records):
                print(f"Checked {len(seen)}/{len(records)} files, {total} bytes, "
                      f"{time.monotonic()-start:.1f} s", flush=True)
    assert seen == records.keys()
    print("PASS exact integer replay", len(seen), "files", total, "bytes", flush=True)


def main():
    os.chdir(ROOT)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("family", choices=("base", "projection", "all"))
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--batches", type=int, nargs="+")
    a = parser.parse_args()
    if a.jobs <= 0 or (a.batches and (a.family != "projection" or
            not set(a.batches) <= set(BATCHES) or len(a.batches) != len(set(a.batches)))):
        parser.error("Use positive --jobs and distinct --batches from 1 to 21 for projection.")
    if a.family in ("base", "all"):
        replay(baseline_records(), a.jobs)
    if a.family in ("projection", "all"):
        replay(projected_records(a.batches or BATCHES), a.jobs)


if __name__ == "__main__":
    main()
