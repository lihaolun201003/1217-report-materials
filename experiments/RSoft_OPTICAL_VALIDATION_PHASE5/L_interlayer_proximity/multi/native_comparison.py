"""Inspect Stage L FemSIM three-core spectra and their recorded field patterns."""
import json
import math

import numpy as np

def compare_native(stage, k0, pair_archive, sha):
    rows=[]
    for path in sorted((stage/"fem/runs").glob("*/*/case.json")):
        case=json.loads(path.read_text()); out=path.parent
        gap2=case.get("third_gap_um",0)
        if not gap2 or not (out/"result.json").exists():
            continue
        receipt=json.loads((out/"result.json").read_text())
        gap1=case["dy_um"]; h=case["grid_um"]; pad=case["center_to_wall_um"]
        record=dict(case=f"native_3core_{gap1:g}_{gap2:g}",record_type="native_supermode_spectrum",
                    grade="E",pitch_sequence_um=f"{gap1:g}|{gap2:g}",edge_gap_sequence_um=f"{gap1-7:g}|{gap2-7:g}",
                    mesh_um=h,margin_um=pad,source_case_dir=out.relative_to(stage).as_posix(),
                    input_sha256=case["input_key"],solver_status=receipt["status"],release_eligible="false")
        if not receipt["usable"] and not (out/"out.nef").is_file():
            record.update(solver_issue=receipt["issue"],applicability="failed attempt; no physical coefficient")
            rows.append(record)
            continue
        for file,digest in receipt["sha256"].items():
            assert sha(out/file)==digest
        all_eigen=np.loadtxt(out/"out.nef")
        assert all_eigen.shape in [(8,3),(14,3)] and np.all(np.isfinite(all_eigen)) and np.array_equal(all_eigen[:,0],np.arange(len(all_eigen)))
        assert np.all(abs(all_eigen[:,2])<1e-9) and np.all(np.diff(all_eigen[:,1])<=1e-8) and np.all(all_eigen[:6,1]>1.503)
        if not receipt["usable"]:
            assert "invalid eigenpair table" in receipt["issue"] and len(all_eigen)==14
            assert "fem sim  =" in (out/"log.txt").read_text()
            for i in range(8):
                for comp in ("ex","ey","sz"):
                    with (out/f"out_{comp}.m{i:02}").open() as f:
                        header=[next(f).split() for _ in range(4)]
                        field=np.loadtxt(f)
                    assert field.shape==(int(header[2][0]),int(header[3][0])) and np.isfinite(field).all()
                    assert abs(float(header[2][5])-all_eigen[i,1])<2e-8
            record.update(solver_status="offline validated 14 eigenvalues and 8 field-sets",initial_receipt_issue=receipt["issue"])
        record["raw_spectrum_sha256"]=sha(out/"out.nef")
        eigen=all_eigen[:6,1].reshape(3,2)
        levels=eigen.mean(axis=1); deltas=levels[:-1]-levels[1:]
        record.update(grade="D",native_neff_6=json.dumps(eigen.ravel().tolist()),
                      native_doublet_centroids=json.dumps(levels.tolist()),
                      raw_adjacent_delta_neff=json.dumps(deltas.tolist()),
                      native_delta_neff_floor=1.2e-7,applicability="printed fundamental-band spectrum; sub-resolution differences withheld")
        if gap1==gap2 and deltas.min()>1.2e-7:
            # Orthogonal source polarization combinations may rotate within a doublet.
            # Measure site signs in both transverse components of both partner fields.
            centers=np.array([-gap1,0,gap1])
            patterns=np.array([[.5,1/math.sqrt(2),.5],[1/math.sqrt(2),0,-1/math.sqrt(2)],[.5,-1/math.sqrt(2),.5]])
            align=[]; ratios=[]
            for doublet,expected in enumerate(patterns):
                signals=[]
                for mode in [2*doublet,2*doublet+1]:
                    for comp in ("ex","ey"):
                        with (out/f"out_{comp}.m{mode:02}").open() as f:
                            header=[next(f).split() for _ in range(4)]
                            x,y=[np.linspace(float(row[1]),float(row[2]),int(row[0])) for row in header[2:]]
                            amp=np.loadtxt(f)
                        signals.append([np.sum(amp*np.exp(-(x[:,None]**2+(y[None,:]-c)**2)/20)) for c in centers])
                _,s,vh=np.linalg.svd(signals)
                align.append(float(abs(vh[0]@expected))); ratios.append(float(s[1]/s[0]))
            assert min(align)>.95 and max(ratios)<.05
            inferred=k0*(levels[0]-levels[-1])/(2*math.sqrt(2))
            matches=[r for r in pair_archive if r["center_spacing_um"] and float(r["center_spacing_um"])==gap1 and
                     r["kappa_um_inv"] and (f"_g{h:g}_p{pad:g}" in r["case"])]
            pair_k=float(matches[0]["kappa_um_inv"]) if matches else None
            record.update(grade="B",kappa_from_triple_band_um_inv=inferred,kappa_pair_um_inv=pair_k,
                       triple_to_pair_ratio=(inferred/pair_k if pair_k else None),
                       field_pattern_alignment=json.dumps(align),polarization_doublet_shape_residual=json.dumps(ratios),
                       adjacent_gap_asymmetry=(deltas[0]-deltas[1])/deltas.mean(),
                       applicability="equal straight triplet; polarization-averaged fundamental doublet centroids; finite band and E-field site-pattern comparison")
        rows.append(record)
    return rows

