"""Reprocess frozen phasors with a physical spatial quadrature control."""
import json
import math

import numpy as np
from scipy.integrate import simpson

from runtime import ROOT, P3
import reduce_port_fields as phase3
from reduce_crossings import table
from summarize import csv_table


def main():
    phase3.ROOT = P3
    reference = phase3.reference()
    evidence = []
    for case in table(P3 / "01_fullwave_solver_audit/phasor_straight_reference_audit.csv"):
        path = P3 / case["source"]
        dt = phase3.native_timestep(path)
        for aperture in (6.5, 7.25, 8.0):
            for stagger in (0, 1):
                ports = []
                for index in (12, 13):
                    x, y, values = phase3.port_data(path, index, 0, False, case["half"] == "True")
                    values[2:] *= np.exp(-1j * math.pi * dt * stagger / 1.31)
                    amps, trapezoid, condition = phase3.project(reference, x, y, values, aperture)
                    ix, iy = abs(x) <= aperture, abs(y) <= aperture
                    ex, ey, hx, hy = values[:, iy][:, :, ix]
                    flux = (ex * hy.conj() - ey * hx.conj()).real / 2
                    integral = float(simpson(simpson(flux, x=x[ix], axis=1), x=y[iy]))
                    ports.append((trapezoid, integral, float(np.sum(abs(amps[:6])**2)),
                                  float(np.sum(abs(amps[6:])**2)), condition))
                ratios = [ports[1][i] / ports[0][i] for i in range(3)]
                evidence.append(dict(source=case["source"], angle_deg=case["angle_deg"],
                                     grid_um=case["grid_um"], half=case["half"], ct_um=case["ct_um"],
                                     aperture_um=aperture, magnetic_half_step_trial=stagger,
                                     native_flux_ratio=case["native_flux_ratio"],
                                     trapezoid_db=phase3.db(ratios[0]), simpson_db=phase3.db(ratios[1]),
                                     projected_forward_db=phase3.db(ratios[2]),
                                     backward_fraction=ports[1][3]/ports[0][2],
                                     projection_condition=ports[1][4]))
    output = ROOT / "01_power_normalization"
    csv_table(output / "straight_quadrature_audit.csv", evidence)
    primary = next(r for r in evidence if float(r["grid_um"]) == .1 and r["aperture_um"] == 8
                   and r["magnetic_half_step_trial"] == 1)
    (output / "assessment.json").write_text(json.dumps({
        "registered_phase3_control": primary,
        "absolute_guided_qualified": False,
        "reason": "Aperture, native-versus-complex flux and weak side-port background require independent closure",
        "paired_relative_guided_usable_as_engineering_scenario": True,
    }, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
