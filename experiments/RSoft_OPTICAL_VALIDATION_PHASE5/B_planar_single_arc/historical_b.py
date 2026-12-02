"""Recompute historical Phase 1 single-arc monitor ratios and label limitations."""
import csv
import json
import math

import numpy as np

from native_b import ORIGINAL, ROOT, sha, write_json


def main():
    base = ORIGINAL / "03_bending_loss"
    table = base / "single_arc_propagation.csv"
    envelope = base / "bend_arc_loss_envelope.csv"
    with envelope.open(encoding="utf-8-sig", newline="") as stream:
        radiation = next(row for row in csv.DictReader(stream)
                         if float(row["radius_mm"]) == 15 and float(row["angle_deg"]) == 90)
    result = {"historical_table_sha256": sha(table), "envelope_table_sha256": sha(envelope),
              "historical_FemSIM_R15_90_radiation_envelope_D": radiation, "pairs": []}
    with table.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if float(row["radius_mm"]) < 15:
                continue
            case = row["case"]
            src = ORIGINAL / row["path"]
            cache = next((base/(case.removesuffix("_arc")+"_control")).glob("*/success.json"))
            ref = cache.parent / json.loads(cache.read_text())["attempt"]
            opts = {}
            for label, folder in (("arc", src), ("straight", ref)):
                p = np.loadtxt(folder / "out.mon", skiprows=5)
                opts[label] = {"source": folder.relative_to(ORIGINAL).as_posix(),
                               "monitor_sha256": sha(folder / "out.mon"),
                               "design_sha256": sha(folder / "design.ind"),
                               "first_z_fund_win_oddx_oddy": p[0,[0,1,2,4,5]].tolist(),
                               "last_z_fund_win_oddx_oddy": p[-1,[0,1,2,4,5]].tolist()}
            a, b = (opts[label]["last_z_fund_win_oddx_oddy"] for label in ("arc", "straight"))
            fund = -10*math.log10(a[1]/b[1])
            guided = -10*math.log10((a[1]+a[3]+a[4])/(b[1]+b[3]+b[4]))
            assert abs(fund-float(row["p00_extra_db"])) < 1e-12
            assert abs(guided-float(row["guided_extra_db"])) < 1e-12
            result["pairs"].append({"candidate": case, "angle_deg": float(row["angle_deg"]),
                                    "lead_um_each": 100, **opts, "historical_fundamental_db": fund,
                                    "historical_guided_db": guided, "evidence": "B historical pilot",
                                    "limits": "unmatched windows, output projection checks and convergence pending; lead length differs from Phase 5"})
    write_json(ROOT / "historical_inputs_audit.json", result)

if __name__ == "__main__":
    main()

