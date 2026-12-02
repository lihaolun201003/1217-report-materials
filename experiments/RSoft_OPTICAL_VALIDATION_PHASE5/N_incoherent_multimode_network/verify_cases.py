"""Independent closed forms and path regressions for the N solver."""
from math import isclose
import json

import numpy as np

from multimode_power_transfer import Edge, Network, Port, nominal_propagation


def fixtures():
    # A port symbol begins with its route, followed by a local plane.
    return [
        ("single_cross", [("As","At",.9),("As","Bt",.1)], "As", ["At","Bt"],
         [[.9,0],[0,.1],[0,0]]),
        ("double_cross", [("As","Aa",.9),("As","Ba",.1),("Aa","At",.9),
                          ("Aa","Bt",.1),("Ba","Bt",.9),("Ba","At",.1)], "As", ["At","Bt"],
         [[.9**2,0],[0,2*.9*.1],[.1**2,0]]),
        ("three_guides", [("As","At",.9),("As","Ba",.1),("Ba","Bt",.8),("Ba","Ct",.2)],
         "As", ["At","Bt","Ct"], [[.9,0,0],[0,.1*.8,0],[0,0,.1*.2]]),
        ("multimode_recapture", [("As","Aa",.75),("As","Aa:M1",.25),("Aa","At",1),
                                ("Aa:M1","At:M1",.6),("Aa:M1","Bt",.4)],
         "As", ["At","At:M1","Bt"], [[.75,.25*.6,0],[0,0,.25*.4],[0,0,0]]),
        ("no_crossing", [("As","Aa",.8),("Aa","At",.75)], "As", ["At"],
         [[.8*.75],[0],[0]]),
        ("no_coupling", [("As","Aa",.8),("Aa","At",.75),("Aa","Bt",0)], "As", ["At","Bt"],
         [[.8*.75,0],[0,0],[0,0]]),
        ("lossless", [("As","Aa",1),("Aa","At",1)], "As", ["At"], [[1],[0],[0]]),
        ("loss", [("As","Aa",.8),("Aa","At",.9),("Aa","Bt",.05)], "As", ["At","Bt"],
         [[.8*.9,0],[0,.8*.05],[0,0]]),
        ("converging_loop", [("As","Aa",1),("Aa","Ba",.5),("Ba","Aa",.5),("Aa","At",.5)],
         "As", ["At"], [[.5],[0],[.5*.25/(1-.25)]]),
        ("unknown_zero_and_independent", [("As","At",.6),("As","Ba",None),
                                         ("Ba","Bt",1),("Ba","Ct",0)],
         "As", ["At","Bt","Ct"], [[.6,0,0],[0,None,0],[0,0,0]]),
        ("unknown_multistage_only", [("As","Ct",.2),("As","Ba",None),("Ba","Ct",.3)],
         "As", ["Ct"], [[0],[.2],[None]]),
        ("forward_port_backwards_receiver", [("As","At",.9),("As","Ba-1",.1),
                                            ("Ba-1","Bt-1",.8),("As-1","Bt",None)],
         "As", ["At","Bt-1","Bt"], [[.9,0,0],[0,.08,0],[0,0,0]]),
        ("reverse_independent_missing", [("As","Ba-1",.1),("As-1","At-1",.85),
                                         ("As-1","Ba",None),("Ba","Bt",1)],
         "As-1", ["At-1","Bt"], [[.85,0],[0,None],[0,0]]),
        ("unknown_cycle", [("As","Aa",1),("Aa","Ba",None),("Ba","Aa",.9),("Aa","At",.5)],
         "As", ["At"], [[.5],[0],[None]]),
    ]


def port(symbol):
    identity, _, mode = symbol.partition(":")
    return Port(identity[0], identity[1:].removesuffix("-1"), -1 if identity.endswith("-1") else 1,
                "scalar3_fixed_pol", mode or "M0")


def edges(rows):
    return [Edge(port(a), port(b), value, int(a[0] != b[0])) for a, b, value in rows]


def enc(array):
    return [[None if not np.isfinite(x) else float(x) for x in row] for row in array]


def run(directory=None):
    results = []
    for name, links, source, sinks, expected in fixtures():
        net = Network(edges(links), [port(s) for s in sinks])
        out = net.solve(port(source))
        expected = np.asarray(expected, dtype=float)
        assert np.array_equal(out.valid, np.isfinite(expected)), name
        assert np.allclose(out.exact_power, expected, rtol=0, atol=2e-12, equal_nan=True), name
        assert out.numeric_status == "accepted_paths_converged", name
        assert out.accepted_only.sum() <= 1 + 2e-12, name
        if name == "lossless" or name in ("single_cross", "double_cross", "three_guides", "multimode_recapture"):
            assert isclose(out.complete_total.sum(), 1, abs_tol=2e-12), name
        if name == "loss":
            assert isclose(1 - out.exact_power.sum(), .24, abs_tol=2e-12)
        results.append({"case": name, "edges": links, "input": source, "outputs": sinks,
                        "expected": enc(expected), "observed": enc(out.exact_power),
                        "mask": out.valid.tolist(), "accepted_only": enc(out.accepted_only),
                        "coverage": "analytic_synthetic", "iterations": out.iterations,
                        "tail_bound": out.tail_bound})
    closed_links = [("As","Aa",1),("Aa","Ba",1),("Ba","Aa",1)]
    closed = Network(edges(closed_links), [port("At")]).solve(port("As"), max_steps=32)
    assert closed.numeric_status == "blocked_or_unconverged" and closed.tail_bound == 1
    results.append({"case": "closed_cycle", "coverage": "analytic_synthetic",
                    "edges": closed_links, "input": "As", "outputs": ["At"],
                    "iterations": closed.iterations, "unresolved_live_power": closed.tail_bound,
                    "observed_status": closed.numeric_status})
    assert isclose(float(nominal_propagation(100)), 10**(-.5/10), rel_tol=1e-14)
    errors = 0
    for trial in [edges([("As","At",.8),("As","Bt",.3)]),
                  edges([("As","At",-.1)]),
                  edges([("As","At",.2),("As","At",.2)]),
                  [Edge(port("As"), Port("A","t",1,"vector6_pending_EH","V0"),.2,0)]]:
        try:
            Network(trial, [port("At"), port("Bt")])
        except ValueError:
            errors += 1
    assert errors == 4
    # Prove a split distance does not charge the nominal coefficient twice.
    assert isclose(float(np.prod(nominal_propagation([37,63]))),
                   float(nominal_propagation(100)), rel_tol=1e-14)
    results.append({"case": "passivity_ownership_basis_and_propagation_guards",
                    "expected_rejections": 4, "observed_rejections": errors})
    if directory is not None:
        for row in results:
            path = directory / (row["case"] + ".json")
            tmp = path.with_suffix(".tmp")
            tmp.write_text(json.dumps(row, indent=2, allow_nan=False) + "\n", encoding="utf-8")
            tmp.replace(path)
    return results
