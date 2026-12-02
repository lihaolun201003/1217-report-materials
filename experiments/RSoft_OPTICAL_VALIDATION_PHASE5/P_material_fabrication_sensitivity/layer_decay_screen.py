"""Screen evanescent tail strength at the nominal layer center spacing."""
import csv
from collections import defaultdict
import math

from scipy.integrate import quad
from scipy.special import k0

from queue_p import ROOT, hash_file, read_json, write_csv, write_json

NCLAD = 1.5
LAYER_SPACING_UM = 50.


def calculate():
    plan = read_json(ROOT/"native_plan.json")["cases"]
    config = {x["case_id"]:x for x in plan if x["family"]=="straight"}
    modes = defaultdict(list)
    source = ROOT/"modal_raw.csv"
    with source.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["case_id"] in config:
                modes[row["case_id"]].append(float(row["neff_real"]))
    payload = []
    for case, c in config.items():
        ranked = sorted(modes[case], reverse=True)
        assert len(ranked) == 8
        neff = math.fsum(ranked[:2])/2
        gap = LAYER_SPACING_UM-c["height_um"]
        gamma = math.tau/c["wavelength_um"]*math.sqrt((neff-NCLAD)*(neff+NCLAD))
        z = gap*gamma
        factor = float(k0(z))
        checked = quad(lambda t: math.exp(-z*math.cosh(t)), 0., 6.,
                       epsabs=1e-24, epsrel=1e-11)[0]
        payload.append(dict(case_id=case, scenario=c["scenario"], tier=c["level"], wavelength_um=c["wavelength_um"],
                            delta_n=c["delta_n"], width_um=c["width_um"], height_um=c["height_um"],
                            layer_spacing_um=LAYER_SPACING_UM, axial_core_gap_um=gap, gamma_um_inv=gamma,
                            k0_tail_factor=factor, k0_quadrature=checked))
    nominal = {r["tier"]:r["k0_tail_factor"] for r in payload if r["scenario"]=="nominal"}
    grouped = defaultdict(list)
    for r in payload:
        r["tail_factor_ratio"] = r["k0_tail_factor"]/nominal[r["tier"]]
        r["relative_quadrature_error"] = abs(r["k0_tail_factor"]-r["k0_quadrature"])/r["k0_tail_factor"]
        grouped[r["scenario"]].append(r)
    assert len(payload)==51 and max(r["relative_quadrature_error"] for r in payload) < 1e-10
    summary = []
    for scenario, items in grouped.items():
        assert len(items)==3
        grid = next(r for r in items if r["tier"]=="grid")
        values = [r["tail_factor_ratio"] for r in items]
        summary.append(dict(scenario=scenario, gamma_um_inv=grid["gamma_um_inv"],
                            axial_core_gap_um=grid["axial_core_gap_um"], ratio_grid=grid["tail_factor_ratio"],
                            ratio_min=min(values), ratio_max=max(values), grade="B",
                            scope="scalar cladding decay factor only; common boundary amplitude assumed"))
    write_csv(ROOT/"layer_decay_raw.csv",payload[0].keys(),payload)
    write_csv(ROOT/"layer_decay_summary.csv",summary[0].keys(),summary)
    write_json(ROOT/"layer_decay_verification.json",dict(status="independent_K0_quadrature_and_FemSIM_three_tier_cut",
                numerical_configs=len(payload), scenarios=len(summary), native_modal_sha256=hash_file(source),
                max_rel_bessel_quadrature_error=max(r["relative_quadrature_error"] for r in payload),
                assumptions=["nondispersive cladding", "isotropic scalar K0 tail",
                             "unit multiplicative common boundary amplitude", "center spacing fixed at 50 um"],
                unavailable=["absolute overlap", "kappa", "directional crosstalk"],
                v2_admissions=0))


if __name__=="__main__":
    calculate()
