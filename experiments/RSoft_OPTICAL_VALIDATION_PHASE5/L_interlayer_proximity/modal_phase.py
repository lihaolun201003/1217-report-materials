"""Frozen isolated-vector-mode phase gradients projected on a local receiver tangent."""
import csv
import math
from pathlib import Path

L = Path(__file__).resolve().parent
DB = L.parents[2] / "experiments/RSoft_FINAL/optical_database/mode_properties.csv"
EVENTS = {"G4.610.2:0.612.0:2.0", "512_E4.278.2:2.498.6:0.0",
          "512_E4.43.5:0.205.3:0.0", "G4.227.2:1.239.0:1.0",
          "512_E4.180.6:0.242.6:0.0", "512_E4.142.14:1.250.2:2.0"}

def main():
    with DB.open(encoding="utf-8-sig", newline="") as f:
        modes=[r for r in csv.DictReader(f) if r["basis"]=="full_vector" and r["baseline"]=="True"]
    assert len(modes)==6
    k0=2*math.pi/1.31
    beta_a=k0*float(modes[0]["effective_index"])
    seen=set()
    with (L/"board_proximity_events.csv").open(encoding="utf-8", newline="") as src, (L/"complex/modal_phase_projection.csv").open("w",encoding="utf-8",newline="") as out:
        w=csv.writer(out)
        w.writerow(["event_id","tangent_angle_deg","local_center_distance_um","incident_isolated_vector_state",
                    "receiver_isolated_vector_state","receiver_direction_vs_route","beta_A_per_um","beta_B_per_um",
                    "projected_signed_phase_mismatch_rad_per_um","local_pi_slip_length_um","applicability"])
        for r in csv.DictReader(src):
            eid=r["event_id"]
            if eid not in EVENTS: continue
            seen.add(eid)
            angle=float(r["signed_angle_deg"])
            cos=math.cos(math.radians(angle))
            for b in modes:
                beta_b=k0*float(b["effective_index"])
                for sign,name in ((1,"along_route_B"),(-1,"opposite_route_B")):
                    # Derivative of A minus B phase per um along the oriented receiver ray.
                    mismatch=sign*beta_a*cos-beta_b
                    w.writerow([eid,angle,r["center_distance_um"],0,b["mode_index"],name,beta_a,beta_b,
                                mismatch,math.pi/abs(mismatch) if abs(mismatch)>1e-12 else "",
                                "local straight-tangent diagnostic; no port power or effective interaction length"])
    assert seen==EVENTS, EVENTS-seen
    print(f"{len(seen)} actual events, {len(modes)} receiver states, both receiver directions")

if __name__=="__main__":
    main()
