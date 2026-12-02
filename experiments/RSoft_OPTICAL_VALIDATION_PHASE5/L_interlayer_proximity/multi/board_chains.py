"""Find co-directed, coincident-XY flat straight runs with >=3 distinct cores.
Every row is a maximal fixed primitive-membership interval for a connected
vertical chain. 100 um is the selected scalar-table support, not a physical threshold.
"""
import csv
import hashlib
import json
import os
from collections import defaultdict
from pathlib import Path
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from scipy.linalg import expm
from scipy.spatial import cKDTree

HERE=Path(__file__).resolve().parent
STAGE=HERE.parent
AUDIT=STAGE.parent/"00_audit/REAL_GEOMETRY_REQUIREMENTS.csv"
MODEL=STAGE/"fem/scalar/scalar_summary.csv"
ATOL_POS=1e-8 # mm; endpoint projection arithmetic tolerance
ATOL_DIR=1e-10
ZMAX=.100
COLS=["scheme","chain_id","route_ids_low_to_high","primitive_ids","direction_xy","from_xy_mm","to_xy_mm",
      "length_mm","heights_mm","adjacent_center_um","adjacent_edge_um","max_xy_mismatch_um","model_grade",
      "model_status","nominal_max_transfer","local_transfer_per_single_input","grid_window_scenario_max"]
def chain_scan(items):
    # Hash-free orientation / offset search includes near-neighbours across bin boundaries.
    feats=np.array([[*it["u"],it["offset"]] for it in items])/np.array([ATOL_DIR,ATOL_DIR,ATOL_POS])
    parents=list(range(len(items)))
    def root(i):
        while i!=parents[i]:
            parents[i]=parents[parents[i]]
            i=parents[i]
        return i
    for i,j in cKDTree(feats).query_pairs(1.,p=np.inf):
        parents[root(i)]=root(j)
    groups=defaultdict(list)
    for i,it in enumerate(items):
        groups[root(i)].append(it)
    for group in groups.values():
        if len(group)<3: continue
        anchor=group[0]
        o=anchor["a"];u=anchor["u"]; normal=np.array([-u[1],u[0]])
        ends=[]; look={}
        for r in group:
            a=float((r["a"]-o)@u);b=float((r["b"]-o)@u)
            assert b>a and max(abs((r["a"]-o)@normal),abs((r["b"]-o)@normal))<ATOL_POS*4
            r["axis_bounds"]=(a,b);key=r["key"];look[key]=r
            ends.extend([a,b])
        ends.sort(); snapped=[]
        for s in ends:
            if not snapped or s-snapped[-1]>ATOL_POS: snapped.append(s)
        events=defaultdict(list)
        for a,b in zip(snapped,snapped[1:]):
            mid=(a+b)/2
            active=sorted((r for r in group if r["axis_bounds"][0]<mid<r["axis_bounds"][1]),key=lambda r:(r["z"],r["key"]))
            chain=[]
            for it in [*active,None]:
                if it is None or (chain and it["z"]-chain[-1]["z"]>ZMAX+ATOL_POS):
                    if len({r["route"] for r in chain})>=3:
                        key=tuple(r["key"] for r in chain)
                        if events[key] and abs(a-events[key][-1][1])<=ATOL_POS: events[key][-1][1]=b
                        else: events[key].append([a,b])
                    chain=[]
                if it is not None:chain.append(it)
        for key,intervals in events.items():
            chain=[look[k] for k in key]
            for a,b in intervals:
                start=o+a*u;end=o+b*u
                mismatch=max(abs((point-it["a"])@np.array([-it["u"][1],it["u"][0]])) for it in chain for point in (start,end))
                yield chain,start,end,float(b-a),float(mismatch)
def power_summary(length,pitches,table,field):
    n=len(pitches)+1;H=np.zeros((n,n))
    for i,d in enumerate(pitches):
        H[i,i+1]=H[i+1,i]=float(table[d][field])
    transfer=abs(expm(-1j*H*length*1000))**2
    assert max(abs(transfer.sum(axis=0)-1))<1e-12
    np.fill_diagonal(transfer,0)
    return transfer.sum(axis=0).tolist()
def encode(data):
    return json.dumps(data,separators=(",",":"))
def main():
    schemes=defaultdict(list)
    counts=defaultdict(lambda:defaultdict(int))
    with AUDIT.open(encoding="utf-8-sig",newline="") as f:
        for row in csv.DictReader(f):
            if row["record_type"]!="line":continue
            name=row["scheme"];counts[name]["line_records"]+=1
            if not row["z_a_mm"] or not row["z_b_mm"]:continue
            z=float(row["z_a_mm"])
            if abs(z-float(row["z_b_mm"]))>ATOL_POS:continue
            p=json.loads(row["members"]);a=np.array(p["p0"]);b=np.array(p["p1"])
            norm=np.linalg.norm(b-a)
            if norm<ATOL_POS:continue
            u=(b-a)/norm;n=np.array([-u[1],u[0]])
            key=(int(row["route_a"]),row["segment_a"])
            schemes[name].append(dict(route=key[0],key=key,a=a,b=b,z=z,u=u,offset=float(n@a)))
            counts[name]["known_flat_lines"]+=1
    with MODEL.open(encoding="utf-8-sig",newline="") as f:
        table={float(r["center_spacing_um"]):r for r in csv.DictReader(f)}
    rows=[]; counter=0
    for name,items in schemes.items():
        for chain,start,end,length,mismatch in chain_scan(items):
            z=[r["z"] for r in chain]; pitches=np.diff(z)*1000
            ids=[r["route"] for r in chain]
            record=dict(scheme=name,chain_id=counter,route_ids_low_to_high=encode(ids),
                primitive_ids=encode([r["key"][1] for r in chain]),direction_xy=encode(chain[0]["u"].tolist()),
                from_xy_mm=encode(start.tolist()),to_xy_mm=encode(end.tolist()),length_mm=length,
                heights_mm=encode(z),adjacent_center_um=encode(pitches.tolist()),adjacent_edge_um=encode((pitches-7).tolist()),
                max_xy_mismatch_um=mismatch*1000,model_grade="E",model_status="overlap_or_unsupported_spacing")
            counter+=1;counts[name]["chain_intervals"]+=1
            eligible=all(round(d,6) in table and d>=7 for d in pitches) and len(ids)==len(set(ids))
            if eligible:
                grid=[round(float(d),6) for d in pitches]
                result=power_summary(length,grid,table,"scalar_kappa_um_inv")
                upper=power_summary(length,grid,table,"kappa_grid_window_max")
                record.update(model_grade="B", model_status="isolated co-directed nearest-neighbour scalar chain",
                    nominal_max_transfer=max(result),local_transfer_per_single_input=encode(result),
                    grid_window_scenario_max=max(upper))
                counts[name]["conditional_model_intervals"]+=1
            rows.append(record)
    tmp=HERE/"board_chains.tmp"
    with tmp.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,COLS); w.writeheader();w.writerows(rows)
    tmp.replace(HERE/"board_chains.csv")
    assert any(r["scheme"]=="G4" and r["route_ids_low_to_high"]=="[165,145,681,623]" and abs(r["length_mm"]-32.20218706417488)<1e-6 for r in rows)
    summary=dict(scopes=counts,input_hash=hashlib.sha256(AUDIT.read_bytes()).hexdigest(),model_hash=hashlib.sha256(MODEL.read_bytes()).hexdigest(),
        table_sha256=hashlib.sha256((HERE/"board_chains.csv").read_bytes()).hexdigest(),direction_tolerance=ATOL_DIR,
        xy_endpoint_tolerance_mm=4*ATOL_POS,maximum_adjacent_spacing_um=100,
        applicability="Distinct-route, co-directed, coincident-XY flat straight core chains. Split at membership changes and merge adjacent identical primitive sets. local conditional single fundamental input; other non-coplanar neighbours, higher modes, differential phases and coupling beyond adjacent sites excluded; do not add rows to obtain path or board power.")
    (HERE/"board_chains_verification.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    print(encode(counts))
if __name__=="__main__":main()

