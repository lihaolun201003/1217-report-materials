"""Freeze or check the final payload and independently reconcile report tables."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "optical_database"
BASELINE = "dc79a23e8e169a40a6bcdd56e8f8a370a1ce0e72"
VERSION = "RSoft_7um_1310nm_OpticalDB_v1.0"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest() if hasattr(
            hashlib, "file_digest"
        ) else hashlib.sha256(stream.read()).hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def payload():
    return sorted(path for path in ROOT.rglob("*") if path.is_file()
                  and "__pycache__" not in path.parts
                  and path.suffix not in (".pyc", ".pyo")
                  and path.name not in ("MANIFEST.json", "SHA256SUMS.txt"))


def verify_figures(report):
    figures = read_json(ROOT / "figures/source_index.json")
    assert len(figures) >= 20
    for entry in figures:
        stem = entry["figure"]
        png = ROOT / "figures" / f"{stem}.png"
        with Image.open(png) as image:
            assert min(image.info["dpi"]) >= 300, stem
            image.verify()
        assert ET.parse(png.with_suffix(".svg")).getroot().tag.endswith("}svg")
        assert entry["sources"]
        for source in entry["sources"]:
            path = ROOT.parents[1] / source["path"]
            assert sha(path) == source["sha256"], str(path)
        assert f"figures/{stem}.png" in report, stem


def verify_report():
    report = (ROOT / "RSOFT_FINAL_REPORT.md").read_text(encoding="utf-8")
    assert len(re.findall(r"^## 第", report, re.MULTILINE)) == 13
    assert (ROOT / "RSOFT_FINAL_REPORT.docx").stat().st_size > 100000
    assert (ROOT / "RSOFT_FINAL_REPORT.pdf").read_bytes().startswith(b"%PDF-")
    assert read_json(DB / "database_manifest.json")["version"] == VERSION
    for record in rows(DB / "s_bend_loss_final.csv"):
        h, dx, fund, guided, uf, ug = [float(record[key]) for key in
            ("height_um", "dx_um", "lfund_db", "lguided_db",
             "observed_fund_uncertainty_db", "observed_guided_uncertainty_db")]
        assert uf <= 0.005 and ug <= 0.002
        assert f"| {h:g} | {dx:.4f} | {fund:.5f} | {guided:.5f} | {uf:.5f} / {ug:.5f} |" in report
    mismatch = rows(DB / "local_mode_mismatch.csv")
    assert len(mismatch) == 3
    for record in mismatch:
        assert f"| {float(record['mismatch_db']):.5f} |" in report
    crosstalk = rows(DB / "crossing_crosstalk_final.csv")
    assert len(crosstalk) == 84
    for record in crosstalk:
        if record["precision_state"] in ("C", "D", "E"):
            assert not record["value_db"]
        if float(record["angle_deg"]) == 90 and record["mode_scope"] == "fund":
            assert record["precision_state"] == "D" and float(record["resolution_db"]) < -88
    summary = read_json(ROOT / "board_results/board_summary.json")
    for zh, key in (("最小值", "min"), ("平均值", "mean"), ("中位数", "median"),
                    ("P95", "p95"), ("P99", "p99"), ("最大值", "max")):
        f, g = (summary[f"{scope}_loss"][key] for scope in ("fund", "guided"))
        assert f"| {zh} | {f:.4f} | {g:.4f} |" in report
    for scheme in rows(ROOT / "board_results/scheme_comparison.csv"):
        label = scheme["geometry"].replace("variable_radius", "可变半径")
        keys = ("min_angle_deg", "fund_loss_mean", "fund_loss_p95", "fund_loss_max", "guided_loss_mean")
        line = f"| {label} | {scheme['events']} | " + " | ".join(f"{float(scheme[key]):.4f}" for key in keys)
        assert line in report
    audit = read_json(ROOT / "evidence/native_run_summary.json")
    for row in audit["by_phase"]:
        phase = row["phase"]
        reuse = audit["cache_and_reuse"]["documented_distinct_inherited_successful_attempts_by_consuming_phase"][str(phase)]
        values = [row[key] for key in ("optical_solver_invocations", "optical_solver_success", "failed", "interrupted")]
        assert f"| Phase {phase} | " + " | ".join(map(str, values + [reuse])) + " |" in report
    verify_figures(report)


def freeze():
    records = {
        path.relative_to(ROOT).as_posix(): {"sha256": sha(path), "bytes": path.stat().st_size}
        for path in payload()
    }
    manifest = ROOT / "MANIFEST.json"
    manifest.write_text(json.dumps({
        "database_version": VERSION, "baseline_commit": BASELINE,
        "release_scope": "Historical RSoft Phases 1–4 and final read-only engineering archive",
        "files": records,
    }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    lines = [f"{data['sha256']}  {name}\n" for name, data in records.items()]
    lines.append(f"{sha(manifest)}  MANIFEST.json\n")
    (ROOT / "SHA256SUMS.txt").write_text("".join(lines), encoding="utf-8", newline="\n")


def verify_hashes():
    manifest = read_json(ROOT / "MANIFEST.json")
    assert manifest["database_version"] == VERSION
    records = manifest["files"]
    listed = dict(line.split("  ", 1)[::-1] for line in
                  (ROOT / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines())
    assert set(listed) == {*records, "MANIFEST.json"}
    assert set(records) == {path.relative_to(ROOT).as_posix() for path in payload()}
    for name, data in records.items():
        assert sha(ROOT / name) == data["sha256"] == listed[name], name
        assert (ROOT / name).stat().st_size == data["bytes"], name
    assert sha(ROOT / "MANIFEST.json") == listed["MANIFEST.json"]
    print(f"{len(records)} archived payload files verified.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze", action="store_true", help="regenerate release hashes after reconciliation")
    args = parser.parse_args()
    verify_report()
    if args.freeze:
        freeze()
    verify_hashes()
    print("Report data, provenance references, figure files and release hashes verified.")


if __name__ == "__main__":
    main()
