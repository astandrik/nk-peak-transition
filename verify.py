"""Run every finite check and compare complete outputs, using the standard library."""

import hashlib
import json
import runpy
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CODE = ROOT / "checks"
DATA = ROOT / "expected"

if not __debug__:
    raise SystemExit("Do not use python -O. These tests require assertions.")


def integrity():
    hashes = (ROOT / "CHECKSUMS").read_text().splitlines()
    paths = []
    for row in hashes:
        digest, name = row.split("  ", 1)
        path = (ROOT / name).resolve()
        assert path.is_relative_to(ROOT) and path.is_file(), name
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest, name
        paths.append(name)
    actual = sorted(
        p.relative_to(ROOT).as_posix()
        for base in [CODE, DATA]
        for p in base.iterdir()
        if p.is_file() and p.suffix in {".py", ".json"}
    )
    assert sorted(paths) == sorted(actual + ["verify.py", "figures.py"])
    print(f"PASS integrity of {len(hashes)} programs and reference outputs", flush=True)


def load(name):
    return json.loads((DATA / (name + ".json")).read_text())


def standard(name, target=None):
    result = subprocess.check_output(
        [sys.executable, "-IB", str(CODE / (name + ".py"))], cwd=ROOT
    )
    actual = json.loads(result)
    assert actual == load(target or name), (name, actual)
    print(f"PASS {name} {actual}", flush=True)


def series(name, fields, totals):
    solve = runpy.run_path(str(CODE / (name + ".py")))["solve"]
    records = load(name)
    seen = set()
    for r in records:
        case = tuple(r[k] for k in fields)
        assert case not in seen
        seen.add(case)
        got = solve(case)
        assert got == r, (name, case, got, r)
    for key, total in totals.items():
        assert sum(r[key] for r in records) == total
    print(f"PASS {name} {len(seen)} cases {totals}", flush=True)


def cumulants():
    solve = runpy.run_path(str(CODE / "cumulants.py"))["solve"]
    cases = [(2, 7), (3, 6), (4, 5)]
    results = [solve(c) for c in cases]
    assert results == load("cumulants")
    assert results[1]["wrong_order"] == "-1/3"
    rows = [row for d in results for row in d["rows"]]
    assert sum(row["tuples"] for row in rows) == 112812
    assert sum(row["disconnected"] for row in rows) == 6007
    print(
        "PASS cumulants via full rank orders and joint events, including the -1/3 counterexample",
        flush=True,
    )


if __name__ == "__main__":
    if len(sys.argv) != 1:
        raise SystemExit("Usage: python3 -IB verify.py")
    integrity()
    standard("local")
    standard("affinity_check", "affinity")
    standard("exponents")
    standard("modules")
    standard("ring4")
    cumulants()
    series(
        "geometry",
        ["n", "r"],
        dict(
            pairs=122884,
            triples=123792,
            kept=836328,
            old_words_missed=20155,
            checks=246676,
        ),
    )
    series(
        "cover",
        ["n", "r", "mode"],
        dict(
            count=451504,
            meeting_tails=115571,
            both_types=323350,
            one_sided_failures=167037,
        ),
    )
    print("PASS all finite checks")
