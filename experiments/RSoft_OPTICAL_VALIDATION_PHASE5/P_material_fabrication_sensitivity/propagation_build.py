"""Build propagation-only OFAT tables from the frozen Phase 5 A route lengths."""
import csv
import math
from collections import defaultdict
from pathlib import Path
from statistics import fmean, median

HERE = Path(__file__).resolve().parent
GEOMETRY = HERE.parent / "00_audit" / "REAL_GEOMETRY_REQUIREMENTS.csv"
NOMINAL = 0.05
SCENARIOS = (0.03, 0.04, NOMINAL, 0.06, 0.07)
EXPECTED = {
    "G4": 1024, "variable_radius": 1024, "G5": 1024, "G6": 1024, "G7": 1024,
    "512_E1": 512, "512_E2": 512, "512_E3": 512, "512_E4": 512,
}
SUMMARY_METRICS = ("min", "mean", "median", "p95", "max")


def read_routes():
    routes = defaultdict(dict)
    with GEOMETRY.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            if row["record_type"] != "route":
                continue
            scheme, route_id = row["scheme"], int(row["route_a"])
            length_mm = float(row["length_mm"])
            if route_id in routes[scheme] or not math.isfinite(length_mm) or length_mm <= 0:
                raise ValueError(f"Invalid route length or duplicate identity: {scheme} {route_id}")
            routes[scheme][route_id] = (length_mm, reader.line_num)
    observed = {scheme: sorted(entries) for scheme, entries in routes.items()}
    expected = {scheme: list(range(1, size + 1)) for scheme, size in EXPECTED.items()}
    if observed != expected:
        raise ValueError("Physical route roster differs from A acceptance")
    return routes


def stats(values):
    """p95 uses the linearly interpolated sample quantile at index (n - 1) * .95."""
    ordered = sorted(values)
    position = 0.95 * (len(ordered) - 1)
    lower = int(position)
    p95 = ordered[lower] + (ordered[lower + 1] - ordered[lower]) * (position - lower)
    return [ordered[0], fmean(values), median(values), p95, ordered[-1]]


def build():
    routes = read_routes()
    route_fields = (
        "scheme", "route_id", "A_geometry_line", "length_3d_mm", "alpha_db_cm",
        "propagation_loss_db", "delta_vs_nominal_db", "propagation_transmission_linear",
    )
    summary_fields = ["scheme", "alpha_db_cm", "n_routes"]
    for quantity in ("length_3d_mm", "propagation_db", "delta_vs_nominal_db"):
        summary_fields.extend(f"{quantity}_{metric}" for metric in SUMMARY_METRICS)
    raw_path = HERE / "propagation_per_route.csv"
    summary_path = HERE / "propagation_summary.csv"
    raw_temp = raw_path.with_suffix(".csv.tmp")
    summary_temp = summary_path.with_suffix(".csv.tmp")
    with raw_temp.open("w", encoding="utf-8", newline="") as raw_handle, \
         summary_temp.open("w", encoding="utf-8", newline="") as summary_handle:
        raw = csv.writer(raw_handle)
        summary = csv.writer(summary_handle)
        raw.writerow(route_fields)
        summary.writerow(summary_fields)
        for scheme in EXPECTED:
            entries = sorted(routes[scheme].items())
            lengths = [length for _, (length, _) in entries]
            length_stats = stats(lengths)
            for alpha in SCENARIOS:
                losses = []
                deltas = []
                for route_id, (length, source_line) in entries:
                    loss = alpha * length / 10.0
                    delta = (alpha - NOMINAL) * length / 10.0
                    losses.append(loss)
                    deltas.append(delta)
                    raw.writerow((scheme, route_id, source_line, length, alpha,
                                  loss, delta, 10.0 ** (-loss / 10.0)))
                summary.writerow([scheme, alpha, len(entries)]
                                 + length_stats + stats(losses) + stats(deltas))
    raw_temp.replace(raw_path)
    summary_temp.replace(summary_path)
    print(f"{sum(EXPECTED.values())} routes, {len(EXPECTED)} layouts, {len(SCENARIOS)} scenarios")


if __name__ == "__main__":
    build()
