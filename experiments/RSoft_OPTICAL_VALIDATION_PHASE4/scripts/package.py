"""Verify Phase 4 numerical invariants and archive native evidence."""
import argparse
from pathlib import Path
import shutil
from zipfile import ZipFile, ZIP_DEFLATED

import numpy as np

from runtime import ROOT
from reduce_crossings import table
from run_rsoft import digest, write_json


def validate(root):
    event=table(root/"crossing_event_mapping.csv")
    routes=table(root/"board_per_route_final.csv")
    angles=table(root/"crossing_database_final.csv")
    scheme=table(root/"scheme_comparison.csv")
    assert len(angles)==21 and len({r["angle_deg"] for r in angles})==21
    assert len(routes)==len({r["route_id"] for r in routes})==1024
    assert len(event)==len({(r["event_id"],r["source_route"]) for r in event})==2566
    assert len({tuple(sorted((r["source_route"],r["destination_route"]))) for r in event})==1221
    assert all(r["geometry_matches"]=="True" for r in scheme)
    assert [int(r["events"]) for r in scheme]==[1283,1266,4136,4578,4353]
    with np.load(root/"board_direct_crosstalk_matrix.npz") as matrix:
        with np.load(root/"board_crosstalk_validity_mask.npz") as masks:
            assert np.array_equal(matrix["route_ids"],masks["route_ids"])
            for s in ("fund","guided"):
                power,partial=matrix[f"{s}_power"],matrix[f"{s}_partial_power"]
                valid,cross,missing=[masks[f"{s}_{key}"] for key in ("valid","has_crossing","missing")]
                assert power.shape==(1024,1024) and np.array_equal(valid,np.isfinite(power))
                assert np.all(np.isnan(power[missing|~cross]))
                assert np.all(power[valid]>0) and np.array_equal(power[valid],partial[valid])
                assert masks[f"{s}_total_count"].sum()==2566 and not np.any(valid&missing)
                assert masks[f"{s}_missing_count"].sum()==sum(not r[f"{s}_xt_power_out"] for r in event)
            assert np.all(np.isnan(matrix["fund_crossing_plus_parallel_scenario"][masks["fund_missing"]]))
    for row in angles:
        for scope in ("fund","guided"):
            for port in ("P3","P4"):
                prefix=f"{scope}_{port}_"
                if row[prefix+"state"] in ("C","D","E"):
                    assert not row[prefix+"xt_db"]
    assert next(r for r in angles if float(r["angle_deg"])==90)["fund_P3_state"]=="D"
    print("Verified 21 angles, 2,566 directed events, five frozen schemes and NaN matrix semantics.")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkout",type=Path)
    args=parser.parse_args()
    validate(ROOT)
    (ROOT/".gitattributes").write_bytes(b"* -text\n")
    files={}
    raw=[]
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts or path.suffix in (".tmp",".lock") or path.name=="MANIFEST.json":
            continue
        name=path.relative_to(ROOT).as_posix()
        native_path=name.startswith("02_crossing_crosstalk/") and "/attempt-" in name
        published=(not native_path or path.suffix in (".ind",".json",".mon",".tmn",".log",".ptm",".dataindex")
                   or path.name=="log.txt")
        if not published:
            raw.append((path,name))
        files[name]=dict(bytes=path.stat().st_size,sha256=digest(path),published=published)
    archive=ROOT.parent/f"{ROOT.name}_RAW.zip"
    temporary=archive.with_suffix(".partial.zip")
    with ZipFile(temporary,"w",compression=ZIP_DEFLATED,compresslevel=1) as z:
        for path,name in raw:
            z.write(path,name)
    with ZipFile(temporary) as z:
        assert len(z.namelist())==len(raw) and z.testzip() is None
    temporary.replace(archive)
    manifest=dict(phase=4,reference_commit="bf64cb69f541ba3f602c322b0c00fcf11c4bca04",
                  raw_archive=dict(name=archive.name,bytes=archive.stat().st_size,sha256=digest(archive),members=len(raw)),
                  files=files)
    write_json(ROOT/"MANIFEST.json",manifest)
    if args.checkout:
        target=args.checkout/"experiments"/ROOT.name
        for name,meta in files.items():
            if meta["published"]:
                file=target/name
                file.parent.mkdir(parents=True,exist_ok=True)
                shutil.copyfile(ROOT/name,file)
                assert digest(file)==meta["sha256"]
        shutil.copyfile(ROOT/"MANIFEST.json",target/"MANIFEST.json")
        validate(target)


if __name__=="__main__":
    main()
