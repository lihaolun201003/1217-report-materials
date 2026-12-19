"""Read-only integrity and consistency checks for the December 19 pause snapshot.

Run with Python 3.10+ and NumPy. Does not load the solver, dispatcher or queue.
"""
from pathlib import Path
from collections import Counter
import csv
import gzip
import hashlib
import json
import re
import sqlite3
import tempfile
import shutil
import numpy as np

ROOT = Path(__file__).resolve().parent
BOARDS = ROOT / "11_BOARD_EVALUATION"


def check(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def rows(path):
    with (ROOT / path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def data(path):
    return (ROOT / path).read_text(encoding="utf-8-sig")


def validate_files():
    seen = set()
    for entry in data("SHA256SUMS.txt").splitlines():
        digest, name = entry.split("  ", 1)
        path = ROOT / name
        check(path.resolve().is_relative_to(ROOT) and name not in seen, name)
        check(path.is_file() and sha(path) == digest, name)
        seen.add(name)
    for md in ROOT.rglob("*.md"):
        if md.relative_to(ROOT).as_posix() not in seen:
            continue
        for target in re.findall(r"\]\(([^)#]+)", data(md)):
            if not target.startswith(("http:", "https:", "mailto:")):
                link = (md.parent / target).resolve()
                check(link.is_relative_to(ROOT) and link.exists(), f"{md.name} -> {target}")
    print(f"Files and links OK ({len(seen)} checksums)")


def validate_ledgers():
    records = rows("EXPERIMENT_STATUS.csv")
    by_id = {r["id"]: r for r in records}
    process = Counter(r["process"] for r in records)
    check(len(records) == len(by_id) == 8952, "task IDs")
    check(process == dict(COMPLETED=3093, PAUSED=24, NOT_STARTED=5718,
                          FAILED=39, BLOCKED=78), process)
    for r in records:
        if r["started"]:
            check(r["started"] < "2026-12-19T21:10:06+08:00", "started after hold")
        if r["process"] == "PAUSED":
            check(not r["ended"] and not r["return_code"] and r["status"] == "PAUSED", r["id"])
    submitted = rows("16_RAW_EVIDENCE/started_jobs.csv")
    check(len(submitted) == 3156, "started IDs")
    check({r["id"] for r in submitted} == {r["id"] for r in records if r["started"]}, "receipt ledger")
    check(all(r["state"] == by_id[r["id"]]["process"] for r in submitted), "receipt states")
    native = rows("NATIVE_SIMULATION_LEDGER.csv")
    done = [r for r in native if r["process"] == "COMPLETED"]
    check(Counter(r["solver"] for r in done) == dict(FullWAVE=523, BeamPROP=517, FemSIM=51), "solver totals")
    check(sum(r["compute"] == "GPU confirmed" for r in done) == 408, "GPU evidence")
    check(sum(r["status"] == "CONVERGED" for r in done) == 12, "native gates")
    check(sum(r["status"] == "PARTIALLY_VALIDATED" for r in done) == 799, "native partial")
    check({r["id"] for r in rows("FAILED_CASES.csv")} ==
          {k for k, r in by_id.items() if r["process"] == "FAILED"}, "failures")
    historical = rows("00_HISTORICAL_AUDIT/current_mapping_947.csv")
    check(len(historical) == 947 and len({r["id"] for r in historical if r["id"]}) == 943, "historical count")
    check(Counter(r["run_status"] for r in historical) == dict(COMPLETED=145,
          PAUSED=10, NOT_STARTED=789, REUSED_HISTORICAL=3), "historical mapping")
    with gzip.open(ROOT / "16_RAW_EVIDENCE/evidence_sha256.csv.gz", "rt", encoding="utf-8-sig", newline="") as f:
        count = 0
        for r in csv.DictReader(f):
            check(r["id"] in by_id and re.fullmatch("[0-9a-f]{64}", r["sha256"]), r["id"])
            count += 1
    check(count == 70258, "archived digest index")
    print("Ledger OK (8952 tasks, 3093 completed, 1091 native, 408 GPU confirmed, 24 paused)")


def validate_matrices():
    coverage = rows("CROSSTALK_COVERAGE.csv")
    check(len(coverage) == len({r["board"] for r in coverage}) == 11, "board count")
    check({r["board"] for r in coverage} == {r["board"] for r in rows("BOARD_COMPARISON.csv")}, "layouts")
    near = partial = total = 0
    off = ~np.eye(1024, dtype=bool)
    fields = dict(near_100um="geometric_near", co_theory_mask="partial_co_theory",
                  co_theory_1db_sensitivity_screen="co_within_1db_sensitivity",
                  hybrid_odd_mask="hybrid_local_odd_pairs", stress_mask="stress_only_pairs",
                  absolute_native_valid="native_absolute_valid",
                  physical_engineering_valid="engineering_absolute_estimates")
    for r in coverage:
        tag = r["board"]
        p = BOARDS / r["matrix"]
        check(sha(p) == r["matrix_sha256"], f"{tag} source digest")
        with np.load(p, allow_pickle=False) as a:
            check(np.array_equal(a["route_ids"], np.arange(1, 1025)), tag + " routes")
            check(str(a["geometry_sha256"].item()) == r["layout_sha256"], tag + " geometry")
            for k, col in fields.items():
                mask = a[k]
                check(mask.dtype.kind == "b" and mask.shape == off.shape, f"{tag}/{k} shape")
                check(not np.any(mask[~off]) and int(mask.sum()) == int(r[col]), f"{tag}/{k} count")
            check(np.array_equal(a["unresolved_native_mask"], off), f"{tag} unresolved mask")
            for k in ["absolute_native_guided_power", "absolute_native_fund_power",
                      "physical_engineering_estimate_power"]:
                check(np.isnan(a[k][off]).all(), f"{tag}/{k}: missing must be NaN")
            check(int(r["ordered_off_diagonal"]) == off.sum(), tag + " denominator")
            total += int(off.sum())
            near += int(a["near_100um"].sum())
            partial += int(a["co_theory_mask"].sum())
    check((total, near, partial) == (11523072, 961808, 2264), "matrix coverage")
    print(f"11 matrices OK ({total} directed pairs, {near} near, {partial} partial, 0 native absolute)")


def validate_db():
    folder = ROOT / "10_OPTICAL_DATABASE_V4" / "RSoft_7um_1310nm_OpticalDB_v4.0"
    info = json.loads(data(folder / "release.json"))
    zipped = folder / "OpticalDB_v4.sqlite.gz"
    check(sha(zipped) == info["public_gzip_sha256"], "compressed database")
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "read_only.sqlite"
        with gzip.open(zipped, "rb") as fi, p.open("wb") as fo:
            shutil.copyfileobj(fi, fo)
        check(sha(p) == info["public_uncompressed_sha256"], "decompressed database")
        c = sqlite3.connect(p.as_uri() + "?mode=ro", uri=True)
        try:
            check(c.execute("PRAGMA integrity_check").fetchall() == [("ok",)], "DB integrity")
            tables = [x[0] for x in c.execute("SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'")]
            n = sum(c.execute('SELECT COUNT(*) FROM "' + t.replace('"', '""') + '"').fetchone()[0] for t in tables)
            check(len(tables) == info["public_physical_tables"] and n == info["public_physical_rows"], "DB counts")
            print(f"SQLite OK ({len(tables)} tables including catalog, {n} rows)")
        finally:
            c.close()


def validate_route():
    r = {(i["board"], i["tier"]): i for i in rows("07_COMPLETE_ROUTE_PROPAGATION/direct_610.csv")}
    for k, goal in [("total_db", -0.042034), ("guided_total_db", 0.004547)]:
        delta = float(r["O2", "F"][k]) - float(r["O0", "F"][k])
        check(abs(delta - goal) < 0.00000051, f"610 F/{k}")
    print("Route 610 OK (F, O2-O0, fundamental and guided)")


if __name__ == "__main__":
    validate_files()
    validate_ledgers()
    validate_matrices()
    validate_db()
    validate_route()
    print("PASS: offline release consistency. No simulation was started.")

