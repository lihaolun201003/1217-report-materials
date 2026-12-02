"""Independent arithmetic and custody checks for native bend and layer rows."""
import csv
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path
import hashlib
import json
import math

ROOT = Path(__file__).resolve().parent


def csv_records(name):
    with (ROOT/name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(2**20), b""):
            result.update(chunk)
    return result.hexdigest()


def verify():
    cases = read_json(ROOT/"native_plan.json")["cases"]
    chosen = {r["case_id"]: r for r in cases if r["family"] != "straight"}
    index = {r["case_id"]: r for r in csv_records("execution_index.csv")
             if r["case_id"] in chosen}
    rows = {r["case_id"]: r for r in csv_records("bend_layer_femsim_raw.csv")}
    summary = {(r["family"],r["scenario"]): r for r in csv_records("bend_layer_femsim_summary.csv")}
    passed = {name for name,row in index.items() if row["status"] in ("completed", "reused")}
    assert set(rows) == passed
    assert len(summary) == 19
    diffs = defaultdict(list)
    hashed = 0
    for name, raw in rows.items():
        cfg = chosen[name]
        idx = index[name]
        attempt = ROOT/idx["attempt_path"]
        manifest = read_json(attempt.parent/"success.json")
        meta = read_json(attempt/"execution.json")
        assert manifest["key"] == idx["key"] == meta["key"]
        assert meta["case"] == cfg and meta["status"] == "qualified_output"
        assert manifest["attempt"] == attempt.name
        assert manifest["files"]["design.ind"] == meta["design_sha256"]
        for filename in ("design.ind", "out.nef", "log.txt", "out.dataindex", "out_sz.m00"):
            assert digest(attempt/filename) == manifest["files"][filename]
            hashed += 1
        vals = {int(i):(Decimal(r), Decimal(im))
                for i,r,im in (line.split() for line in (attempt/"out.nef").read_text().splitlines() if line.strip())}
        assert set(vals) == set(range(8))
        if cfg["family"] == "bend":
            picks = [int(x) for x in raw["localized_modes"].split(";") if x]
            assert len(picks) in (0,1,2) and len(set(picks)) == len(picks)
            for k, mode in enumerate(picks):
                got = float(raw[f"raw_imag_{k}"])
                diffs["imag"].append(abs(got-float(vals[mode][1])))
            if len(picks) == 2:
                length_um = math.tau * cfg["radius_um"]/4
                expected_db = abs(float(max((abs(vals[i][1]) for i in picks)))) * math.tau/cfg["wavelength_um"] \
                              * length_um * 20 * math.log10(math.e)
                diffs["bend_db"].append(abs(expected_db-float(raw["local_arc_pml_envelope_db"])))
        else:
            real = sorted((p[0] for p in vals.values()), reverse=True)[:4]
            split = (real[0]+real[1]-real[2]-real[3])/2
            pol = max(real[0]-real[1], real[2]-real[3])
            diffs["split"].append(abs(float(split)-float(raw["real_n_splitting"])))
            diffs["pol"].append(abs(float(pol)-float(raw["pol_splitting"])))
    for (family, scenario), row in summary.items():
        models = [r for r in rows.values() if (r["family"],r["scenario"]) == (family,scenario)]
        assert len(models) == len([x for x in row["settings_available"].split(";") if x])
        assert row["directional_crosstalk"] == ""
        if family == "bend":
            assert row["grade"] in ("D", "E") and row["kappa_um_inv"] == ""
            if row["grade"] == "D":
                envelope = [float(x["local_arc_pml_envelope_db"]) for x in models
                            if x["local_arc_pml_envelope_db"]]
                assert envelope
                assert float(row["pml_envelope_db_min"]) == min(envelope)
                assert float(row["pml_envelope_db_max"]) == max(envelope)
        else:
            if row["grade"] != "B":
                assert row["kappa_um_inv"] == "" and row["modeled_parallel_power_at_reference_overlap"] == ""
            if row["grade"] == "B":
                assert len(models) == 3
                for model in models:
                    assert float(model["real_n_splitting"]) > 2*float(row["split_resolution_floor"])
                    assert float(model["top_modes_even"]) > .7 and float(model["lower_modes_odd"]) < -.7
                grid = next(x for x in models if x["level"] == "grid")
                kappa = (math.tau/2)*float(grid["real_n_splitting"])/float(grid["wavelength_um"])
                assert abs(kappa-float(row["kappa_um_inv"])) < 1e-16
                assert abs(math.sin(kappa*108750)**2-float(row["modeled_parallel_power_at_reference_overlap"])) < 1e-13
    err = {name: max(errors, default=0.) for name,errors in diffs.items()}
    assert all(error < 1e-12 for error in err.values())
    payload = dict(status="passed_independent_raw_arithmetic_and_masks",
                   n_planned=len(chosen), n_qualified=len(passed), n_file_hash_checks=hashed,
                   observed_solver_status=dict(Counter(r["status"] for r in index.values())),
                   max_absolute_differences=err,
                   n_summary_rows=len(summary), n_directional_values=0, v2_admitted_rows=0)
    (ROOT/"bend_layer_verification.json").write_text(json.dumps(payload,indent=2)+"\n", encoding="utf-8")
    print(json.dumps(payload))


if __name__ == "__main__":
    verify()
