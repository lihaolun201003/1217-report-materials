"""Export presentation-ready views of the audited final databases."""

import csv
import json
from pathlib import Path


FINAL = Path(__file__).resolve().parents[1]
DB = FINAL / "optical_database"
BOARD = FINAL / "board_results"


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        return list(csv.DictReader(file))


def write_table(filename, names, rows):
    with (FINAL / "tables" / filename).open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(names)
        writer.writerows(rows)


def select(filename, source, fields):
    write_table(filename, fields, ([row[field] for field in fields] for row in read_csv(source)))


def main():
    select("s_bend_loss.csv", DB / "s_bend_loss_final.csv",
           ("height_um", "arc_length_um", "dx_um", "dz_um", "lfund_db", "lguided_db",
            "observed_fund_uncertainty_db", "observed_guided_uncertainty_db", "precision_state", "source"))
    select("scheme_tradeoff.csv", BOARD / "scheme_comparison.csv",
           ("geometry", "events", "min_angle_deg", "fund_loss_mean", "fund_loss_p95",
            "fund_loss_max", "guided_loss_mean", "fund_mean_stress_lo_db", "fund_mean_stress_hi_db",
            "guided_mean_stress_lo_db", "guided_mean_stress_hi_db",
            "fund_xt_covered_events", "guided_xt_covered_events", "fund_worst_pair_covered_db",
            "guided_worst_pair_covered_db", "ranking_status"))
    select("directional_crossing_crosstalk.csv", DB / "crossing_crosstalk_final.csv",
           ("angle_deg", "direction", "mode_scope", "value_db", "resolution_db",
            "precision_state", "validity", "method", "source"))
    metrics = json.loads((BOARD / "verified_metrics.json").read_text(encoding="utf-8"))
    write_table("g4_loss_statistics.csv", ("scope", "statistic", "value_db"),
                ((scope, name, value) for scope, data in metrics["scopes"].items()
                 for name, value in data["summary"].items()))
    write_table("g4_loss_contributions.csv", ("scope", "sample", "term", "value_db"),
                ((scope, sample, term.removesuffix("_db"), value)
                 for scope, data in metrics["scopes"].items()
                 for sample, key in (("mean", "mean_terms_db"), ("worst_route", "worst_route_terms_db"))
                 for term, value in data[key].items()))


if __name__ == "__main__":
    main()
