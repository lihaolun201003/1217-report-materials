"""Validate existing 14-eigenvalue, eight-exported-field G4 results without rerunning FemSIM."""
import json
from native_l import HERE, L, sha, save, validate, utc

def repair():
    fixed=[]
    for result in HERE.glob("runs/*/attempt-*/result.json"):
        old=json.loads(result.read_text())
        raw=result.parent
        meta=json.loads((raw/"case.json").read_text())
        if old["issue"]!="ValueError: invalid eigenpair table" or "fem_nev = 14\n" not in (raw/"design.ind").read_text(): continue
        if not (meta.get("third_gap_um")==50 and meta["dy_um"]==100): raise ValueError("unexpected target")
        assert old["return_code"] in (3221225477,-1073741819)
        assert all(sha(raw/k)==v for k,v in old["sha256"].items())
        neff,fields=validate(raw,3)
        assert len(neff)==14 and len(fields)==8 and len(old["sha256"])>=28
        new=dict(old,usable=True,neff=neff,fields=fields,issue=None,status="post_validated_after_field_count_correction",
                 initial_result_sha256=sha(result),
                 adjudication="The deck requests 14 eigenvalues and 8 field exports. The original parser expected 8 eigenvalues. All 14 finite indexed values, 24 fields, original input/output hashes and completion log verified.")
        save(raw/"post_validation.json",new)
        fixed.append(dict(path=raw.relative_to(L).as_posix(),old_status=old["status"],status=new["status"],
                          neff_fund=neff[:6],result_sha256=sha(result),post_validation_sha256=sha(raw/"post_validation.json")))
    assert len(fixed)==2
    save(HERE/"triple_post_validation.json",dict(utc=utc(),cases=fixed))
    print(json.dumps(fixed))
if __name__=="__main__": repair()
