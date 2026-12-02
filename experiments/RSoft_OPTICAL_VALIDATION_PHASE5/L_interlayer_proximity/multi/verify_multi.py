"""Recompute Stage L5 candidates. First run board_chains.py and transition_three.py with Python 3.10+, numpy, scipy, mpmath, psutil.
Outputs are conditional single-polarization model powers. No RSoft license is used.
"""
from native_comparison import compare_native
import csv
import hashlib
import json
import math
import os
import platform
import time
from pathlib import Path
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import mpmath as mp
import numpy as np
import scipy
from scipy import sparse
from scipy.sparse.linalg import eigsh
from scipy.linalg import polar
from scipy.linalg import expm

HERE = Path(__file__).resolve().parent
STAGE = HERE.parent
EXP = STAGE.parent.parent
LAYOUT = EXP / "variable_bend_radius_1024/00_baseline_frozen/routes_l3d.json"
DB = EXP / "RSoft_FINAL/optical_database/interlayer_coupling.csv"
PAIR = DB.with_name("parallel_coupling.csv")
WAVELENGTH = 1.31
K0 = 2 * np.pi / WAVELENGTH
BEGIN = time.perf_counter()

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def writecsv(path, rows):
    fields = dict.fromkeys(k for row in rows for k in row)
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, list(fields))
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)

def dump(path, obj):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj, indent=2, allow_nan=False), encoding="utf-8")
    tmp.replace(path)

def load_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def cross_section(count, spacing, h, pad):
    # Cell-centred squares have exactly 7 x 7 um area on both grids.
    # Last grid cells see zero-valued Dirichlet ghost nodes.
    cached = HERE / ("fd_N%d_d%d_h%s_pad%d.json" % (count, spacing, h, pad))
    signature = hashlib.sha256((sha(Path(__file__)) + np.__version__ + scipy.__version__
                                + repr((count, spacing, h, pad))).encode()).hexdigest()
    if cached.exists():
        result = json.loads(cached.read_text())
        if result.get("signature") == signature:
            return result
    started = time.perf_counter()
    x = np.arange(-pad + h/2, pad, h)
    y = np.arange(-pad + h/2, (count-1)*spacing + pad, h)
    xx, yy = np.meshgrid(x, y)
    guide_y = np.arange(count)*spacing
    core = np.zeros_like(xx, dtype=bool)
    probes = []
    for yc in guide_y:
        core |= (abs(xx) < 3.5) & (abs(yy-yc) < 3.5)
        probes.append(np.exp(-(xx**2 + (yy-yc)**2)/20).ravel())
    assert core.sum() == count * round(7/h)**2
    def lap(size):
        return sparse.diags([1., -2., 1.], [-1, 0, 1], shape=(size,size), format="csc") / h**2
    op = sparse.kronsum(lap(x.size), lap(y.size), format="csc")
    potential = core.ravel() * (K0**2 * (1.5065**2 - 1.5000**2))
    op = op + sparse.diags(potential, format="csc")
    # Shift above the discrete spectrum. Fixed asymmetric start excites all parities.
    ev, vec = eigsh(op, k=count+1, sigma=potential.max()*1.02, which="LM",
                    tol=2e-12, v0=np.random.default_rng(455).normal(size=xx.size))
    order = np.argsort(ev)[::-1]
    ev, vec = ev[order], vec[:,order]
    residual = np.linalg.norm(op@vec - vec*ev, axis=0)
    beta = np.sqrt((1.5*K0)**2 + ev)
    # Orthonormal site amplitudes defined by projecting localized Gaussian seeds
    # onto the fundamental supermode band and taking its orthogonal polar factor.
    trial, _ = polar(np.array(probes).T)
    projection = trial.T @ vec[:,:count]
    modes, _ = polar(projection)
    offsets = beta[:count]-beta[:count].mean()
    H = modes @ np.diag(offsets) @ modes.T
    result = dict(signature=signature, count=count, pitch_um=spacing, h_um=h, pad_um=pad,
                  width_xy_um=[len(x)*h,len(y)*h], grid_shape=list(xx.shape),
                  n_eff=(beta/K0).tolist(), min_trial_projection_sv=float(np.linalg.svd(projection)[1].min()),
                  residual_max_um_inv2=float(residual.max()), H_um_inv=H.tolist(),
                  bandoff_to_next_beta_um_inv=float(beta[count-1]-beta[count]),
                  reference="top N scalar guided eigenmodes; orthonormal projected site basis",
                  polarization="scalar", wall_seconds=time.perf_counter()-started)
    assert result["min_trial_projection_sv"] > .93 and result["bandoff_to_next_beta_um_inv"] > .0001
    dump(cached,result)
    return result

def physical_controls():
    pair_data = load_csv(PAIR)
    rows = []
    for pitch, count in ((10,3),(15,3),(10,4)):
        saved = {}
        for h,pad in ((.5,18),(.5,24),(.25,24)):
            pair = cross_section(2,pitch,h,pad)
            native = [float(r["kappa_um_inv"]) for r in pair_data if r["center_spacing_um"] and
                      float(r["center_spacing_um"])==pitch and r["kappa_um_inv"]]
            k = K0*(pair["n_eff"][0]-pair["n_eff"][1])/2
            full = cross_section(count,pitch,h,pad)
            H = np.array(full["H_um_inv"])
            nearest = np.diag(np.full(count-1,k),1)+np.diag(np.full(count-1,k),-1)
            launch = 1
            for length in (1000.,5000.):
                output = expm(-1j*H*length)[:,launch]
                probs = abs(output)**2
                weights = abs(expm(-1j*nearest*length)[:,launch])**2
                finite = float(sum(np.delete(probs,launch)))
                joint = float(sum(np.delete(weights,launch)))
                pair_sum = 2*math.sin(k*length)**2
                unit_error = abs(probs.sum()-1)
                assert unit_error < 1e-10
                if count==3:
                    assert abs(joint-math.sin(math.sqrt(2)*k*length)**2)<1e-12
                saved[h,pad,length] = finite
                row = dict(case=f"uniform_{count}core_pitch{pitch}", record_type="scalar_cross_section_band_propagation",
                       grade="B", pitch_sequence_um="|".join([str(pitch)]*(count-1)),
                       edge_gap_sequence_um="|".join([str(pitch-7)]*(count-1)),
                       length_um=length, launch_site_zero_based=launch, mesh_um=h, margin_um=pad,
                       kappa_pair_um_inv=k, native_pair_kappa_min=min(native), native_pair_kappa_max=max(native),
                       native_vs_fd_fraction=k/np.mean(native)-1,
                       joint_scalar_power=finite, port_power=json.dumps(probs.tolist()),
                       port_amplitude_re_im=json.dumps([[v.real,v.imag] for v in output]),
                       nearest_matrix_power=joint, independent_pair_sum=pair_sum,
                       pair_sum_minus_joint=pair_sum-finite, matrix_minus_joint=joint-finite,
                       power_closure_error=unit_error, release_eligible="false",
                       applicability="ideal equal straight cores, co-propagating fundamental scalar band; site 1 launch; common phase removed")
                if h==.25:
                    row.update(mesh_change_abs_P=abs(finite-saved[.5,24,length]),
                               window_change_abs_P=abs(saved[.5,24,length]-saved[.5,18,length]))
                rows.append(row)
    return rows

def real_groups():
    routes={r["route_id"]:r for r in json.loads(LAYOUT.read_text(encoding="utf-8-sig"))["routes"]}
    geometry={}
    for rid,i,j in [(165,2,0),(145,2,2),(681,2,0),(623,2,4)]:
        part=routes[rid]["parts"][i]
        p=part["primitives"][j]
        a,b=p["p0"],p["p1"]
        assert part["kind"]=="flat" and p["kind"]=="line" and a[0]>b[0]
        assert abs(a[1]-6.375)<1e-9 and abs(b[1]-6.375)<1e-9
        geometry[rid]=dict(z_mm=part["z_mm"], from_xy_mm=a,to_xy_mm=b,part=i,primitive=j)
    groups=[(165,145,681),(165,145,681,623)]
    common = {g:(max(geometry[i]["to_xy_mm"][0] for i in g), min(geometry[i]["from_xy_mm"][0] for i in g)) for g in groups}
    # Partition the G4 interval at the fourth line's entry; avoid double counting.
    intervals = [(groups[0],common[groups[1]][1],common[groups[0]][1]),
                 (groups[1],*common[groups[1]])]
    db={float(r["spacing_um"]):r for r in load_csv(DB) if r["scalar_kappa_um_inv"]}
    updated_path=STAGE/"fem/scalar/scalar_summary.csv"
    if updated_path.exists():
        updated={float(r["center_spacing_um"]):r for r in load_csv(updated_path)}
        for d in (50,100):
            for out,field in (("L1_nominal","scalar_kappa_um_inv"),("L1_grid_window_low","kappa_grid_window_min"),("L1_grid_window_high","kappa_grid_window_max")):
                db[d][out]=updated[d][field]
    mp.mp.dps=85
    rows=[]
    for g,x0,x1 in intervals:
        pitch = [round((geometry[b]["z_mm"]-geometry[a]["z_mm"])*1000) for a,b in zip(g,g[1:])]
        assert x1>x0 and set(pitch)=={50,100}
        length=mp.mpf(str(x1-x0))*1000
        for field in ["scalar_kappa_um_inv","scalar_kappa_envelope_um_inv"]+(["L1_nominal","L1_grid_window_low","L1_grid_window_high"] if updated_path.exists() else []):
            k=[mp.mpf(db[d][field]) for d in pitch]
            H=mp.zeros(len(g)); launch=1
            for i,v in enumerate(k):
                H[i,i+1]=H[i+1,i]=v
            state=mp.expm(-1j*H*length)[:,launch]
            power=[abs(z)**2 for z in state]
            pjoint=sum(power[:launch]+power[launch+1:])
            psum=sum(mp.sin(H[i,launch]*length)**2 for i in range(len(g)) if i!=launch)
            assert abs(sum(power)-1)<mp.mpf("1e-78")
            rows.append(dict(case=f"G4_local_{len(g)}_core",record_type=("engineering_proxy" if field in ("scalar_kappa_um_inv","L1_nominal") else "coefficient_sensitivity"),grade="B" if field in ("scalar_kappa_um_inv","L1_nominal") else "D",
                       route_ids="|".join(map(str,g)),primitive_ids="|".join(str(geometry[r]["part"])+":"+str(geometry[r]["primitive"]) for r in g),
                       x_interval_mm=f"{x0:.14g}|{x1:.14g}",pitch_sequence_um="|".join(map(str,pitch)),edge_gap_sequence_um="|".join(str(d-7) for d in pitch),
                       source_coeff_field=field,kappa_sequence_um_inv="|".join(map(str,k)),length_um=float(length),
                       launch_site_zero_based=launch,port_power=json.dumps([float(p) for p in power]),
                       port_amplitude_re_im=json.dumps([[float(v.real),float(v.imag)] for v in state]),
                       nearest_matrix_power=float(pjoint),independent_pair_sum=float(psum),
                       pair_sum_minus_joint=float(psum-pjoint),power_closure_error=float(abs(sum(power)-1)),
                       release_eligible="false",applicability="G4 selected parallel subarray, matched scalar basic mode on route 145 at local input; nearest terms only, missing outer couplings; conditioned subinterval; no coherent stitching"))
    return rows,geometry

def main():
    rows=physical_controls()
    real,geom=real_groups()
    rows.extend(real)
    rows.extend(compare_native(STAGE,K0,load_csv(PAIR),sha))
    for chain in load_csv(HERE/"board_chains.csv"):
        rows.append(dict(case=f"chain_{chain['chain_id']}_{chain['scheme']}",record_type="board co-projected flat chain mapping",
            grade=chain["model_grade"],scheme=chain["scheme"],route_ids=chain["route_ids_low_to_high"],
            primitive_ids=chain["primitive_ids"],pitch_sequence_um=chain["adjacent_center_um"],
            edge_gap_sequence_um=chain["adjacent_edge_um"],length_um=1000*float(chain["length_mm"]),
            per_input_total_transfer=chain["local_transfer_per_single_input"],scenario_max_transfer=chain["grid_window_scenario_max"],
            release_eligible="false",applicability=chain["model_status"]+"; see multi/board_chains.csv, same source intervals as named G4 examples"))
    diagnostic=json.loads((HERE/"transition_three_summary.json").read_text())
    rows.append(dict(case="512_E4_498_278_280",record_type="joint finite scalar propagation of real transition with two neighbours",
        grade=diagnostic["evidence"],scheme="512_E4",route_ids="498|278|280",primitive_ids="5:0|2:2|2:2",
        length_um=diagnostic["length_um"],port_power_by_structure=json.dumps(diagnostic["port_power_matrix"]),
        source_paths=json.dumps(diagnostic["files"]),grid_window_step_change_db=json.dumps(diagnostic["coarse_fine_three_core_shift_db"]),
        release_eligible="false",applicability=diagnostic["scope"]))
    writecsv(STAGE/"multi_neighbour_coupling.csv",rows)
    dump(HERE/"verification.json",dict(solver="scalar finite difference + dense unitary propagation; mpmath 85 dps for weak coupling",
         python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__,threads=1,
         geometry=geom,source_sha256={str(p.relative_to(EXP)):sha(p) for p in (LAYOUT,DB,PAIR)},script_sha256=sha(Path(__file__)),native_comparison_sha256=sha(HERE/'native_comparison.py'),
         L1_coefficients_sha256=sha(STAGE/'fem/scalar/scalar_summary.csv') if (STAGE/'fem/scalar/scalar_summary.csv').exists() else None,
         result_sha256=sha(STAGE/"multi_neighbour_coupling.csv"),rows=len(rows), wall_seconds=time.perf_counter()-BEGIN,
         optical_scope="Isolated local input, shared phase removed, modal power normalized to one; no propagation loss; no absolute board crosstalk measured"))
    print("rows",len(rows),"wall seconds",round(time.perf_counter()-BEGIN,2))

if __name__=="__main__":
    main()

