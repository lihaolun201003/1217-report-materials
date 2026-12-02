"""Independent FullWAVE export, signed balance, and finite-aperture projection audits."""
import csv
import json
import math
import re
from pathlib import Path

import numpy as np
from scipy.integrate import simpson, trapezoid
from scipy.interpolate import RegularGridInterpolator

import queue_g as q

ROOT = q.ROOT
REPO = ROOT.parents[2]
ORIGINAL = REPO.parent / "\u4eff\u771f/RSoft_OPTICAL_VALIDATION_1024"
MODES = ORIGINAL / "01_mode_analysis/g0.25_p24/c97c680e237423a7/attempt-1796043080820355800"
PARITY_Y = np.array([-1, 1, -1, 1, -1, 1])
TANGENTIAL = [0, 1, 3, 4]


def table(name, rows):
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with (ROOT/name).open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def field(path):
    with path.open() as stream:
        p1, p2, axis1, axis2 = (stream.readline().strip() for _ in range(4))
        nx,x0,x1,unused,kind,*rest = axis1.split()
        ny,y0,y1,*tail = axis2.split()
        x = np.linspace(float(x0),float(x1),int(nx))
        y = np.linspace(float(y0),float(y1),int(ny))
        data = np.loadtxt(stream).reshape(len(x),len(y),-1).transpose(1,0,2)
    if "AMP_PHASE" in kind:
        z = data[...,0] * np.exp(1j*np.deg2rad(data[...,1]))
    elif "REAL_IMAG" in kind:
        z = data[...,0] + 1j*data[...,1]
    elif "OUTPUT_IMAG" in kind:
        z = 1j*data[...,0]
    elif "OUTPUT_REAL" in kind:
        z = data[...,0].astype(complex)
    else:
        raise ValueError(f"Unrecognized field encoding: {kind}")
    return x,y,z,[p1,p2,axis1,axis2]


def port(run, i):
    loaded = [field(run/f"out_m{i}_f1_{c}.dat") for c in q.COMPONENTS]
    x,y = loaded[0][:2]
    if any(not (np.array_equal(x,p[0]) and np.array_equal(y,p[1])) for p in loaded):
        raise ValueError(f"Different exported component grids at {run.name}/{i}")
    return x,y,np.stack([p[2] for p in loaded]),dict(zip(q.COMPONENTS,[p[3] for p in loaded]))


def signs(y,z):
    neg, pos = y< -1e-9, y>1e-9
    if np.all(y>=-1e-9):
        return np.concatenate((-y[pos][::-1],y)),np.concatenate(
            (PARITY_Y[:,None,None]*z[:,pos][:,::-1],z),axis=1), "positive_only_mirrored"
    if not np.allclose(y,-y[::-1]):
        return y,z,"asymmetric_export_coordinates"
    if np.linalg.norm(z[:,neg]) < 1e-8*np.linalg.norm(z[:,pos]):
        out = z.copy()
        out[:,neg] = (PARITY_Y[:,None,None]*z[:,::-1])[:,neg]
        return y,out,"negative_zero_padded_mirrored"
    return y,z,"both_halves_exported"


def flux(f):
    ex,ey,hx,hy = f
    return (ex*hy.conj()-ey*hx.conj()).real/2


def integrate(f,x,y):
    return float(trapezoid(trapezoid(f,x,axis=1),y))


def simps(f,x,y):
    return float(simpson(simpson(f,x=x,axis=1),x=y))


def weights(x,y):
    def axis(a):
        d=np.diff(a)
        return np.r_[d[0],d[:-1]+d[1:],d[-1]]/2
    return np.outer(axis(y),axis(x)).ravel()


def form(left,right,w):
    ex,ey,hx,hy = left.conj().transpose(1,0,2)
    fx,fy,gx,gy = right.transpose(1,2,0)
    return ((ex*w)@gy-(ey*w)@gx+(hy*w)@fx-(hx*w)@fy)/4


def vectors():
    reference=[]
    hashes={}
    for i in range(6):
        portions=[MODES/f"out_{q.COMPONENTS[k]}.m{i:02d}" for k in TANGENTIAL]
        fields=[field(p) for p in portions]
        x,y=fields[0][:2]
        if any(not (np.array_equal(x,p[0]) and np.array_equal(y,p[1])) for p in fields):
            raise ValueError("FemSIM grid inconsistent")
        reference.append(np.stack([p[2] for p in fields]))
        hashes.update({p.name:q.sha(p) for p in portions})
    m=np.stack(reference).reshape(6,4,-1)
    g=form(m,m,weights(x,y))
    unit=m/np.sqrt(g.diagonal().real)[:,None,None]
    interp=[RegularGridInterpolator((y,x),f.reshape(4,len(y),len(x)).transpose(1,2,0))
            for f in unit]
    return interp, hashes


def scalar_series(run):
    with (run/"out.tmn").open() as f:
        ids=[]
        for _ in range(3):
            ids.append([int(v) for v in f.readline().split(":",1)[1].split()])
        trace=np.loadtxt(f,ndmin=2)
    if trace.shape[1]!=len(ids[0])+1 or not np.all(np.diff(trace[:,0])>0):
        raise ValueError(f"Invalid trace shape or time grid at {run}")
    t = trace[:,0]
    mask={i:k for i,k in zip(ids[2],ids[1])}
    signals={i:(np.sign(z)*z*z if mask[i]==128 else z*z)
             for i,z in zip(ids[2],trace[:,1:].T)}
    return t,signals,mask


def window(t,z,end,period,count=8):
    start=end-count*period
    inside=(t>start)&(t<end)
    nodes=np.r_[start,t[inside],end]
    return float(trapezoid(np.interp(nodes,t,z),nodes)/(end-start))


def db(value):
    return float(10*np.log10(value)) if value is not None and value>0 else None


def pair(power):
    left,right = power
    return right/left if left>0 else None


def get_runs():
    for case in sorted((ROOT/"native").iterdir()):
        for manifest in sorted(case.glob("*/*/result.json"),reverse=True):
            data=json.loads(manifest.read_text())
            raw=manifest.parent
            if not data["success"]:
                continue
            meta=json.loads((raw/"case.json").read_text())
            if q.cache(raw.parent,meta)==raw:
                yield case.name,raw,meta,data
                break


def tapered_basis(interp,x,y):
    xx,yy=np.meshgrid(x,y)
    points=np.column_stack((yy.ravel(),xx.ravel()))
    b=np.array([f(points).T for f in interp])
    w=weights(x,y)
    gf=form(b,b,w)
    eigen,axis=np.linalg.eigh(gf)
    if min(eigen)<=0:
        raise ValueError("Finite-aperture forward Gram nonpositive")
    s=(axis/np.sqrt(eigen))@axis.conj().T
    ortho=np.einsum("ijk,il->ljk",b,s)
    both=np.concatenate((b,b.conj()*np.array([1,1,-1,-1])[None,:,None]))
    return w,gf,eigen,ortho,both


def modal(y,x,v,interp):
    w,gf,eigen,ortho,b=tapered_basis(interp,x,y)
    gram=form(b,b,w)
    f=v.reshape(1,4,-1)
    vdot=form(b,f,w).ravel()
    c=np.linalg.solve(gram,vdot)
    direct=np.linalg.solve(gf,vdot[:6])
    ortho_c=form(ortho,f,w).ravel()
    # Use forward coefficients of the bidirectional fit in the finite-aperture metric.
    pos=float(np.vdot(c[:6],gf@c[:6]).real)
    neg=float(-np.vdot(c[6:],gram[6:,6:]@c[6:]).real)
    fund_g=gf[:2,:2]
    amp=np.linalg.solve(fund_g,gf[:2]@c[:6])
    return dict(projected_fwd_6=pos,projected_back_6=neg,
                projected_fund_pair=float(np.vdot(amp,fund_g@amp).real),
                forward_only_gram_power=float(np.vdot(direct,gf@direct).real),
                orthogonalized_forward_only_power=float(np.vdot(ortho_c,ortho_c).real),
                naive_forward_overlap_sum=float(np.vdot(vdot[:6],vdot[:6]).real),
                gram_cond=float(np.linalg.cond(gram)),gram_positive_eig_min=float(min(eigen)),
                gram_positive_eig_max=float(max(eigen)),
                gram_offdiag_max=float(np.max(abs(gf-np.diag(gf.diagonal())))),
                gram_orthogonalized_identity_error=float(np.max(abs(form(ortho,ortho,w)-np.eye(6)))),
                gram_forward_backward_cross_max=float(np.max(abs(gram[:6,6:]))),
                forward_backward_coherent_cross=float(2*np.vdot(c[:6],gram[:6,6:]@c[6:]).real),
                coefficients_ri=json.dumps([[float(z.real),float(z.imag)] for z in c]))


def difference(a,b):
    return float(np.linalg.norm(a-b)/(np.linalg.norm(a)+1e-300))


def analyze():
    calibration, gram, balance, diagnostics=[],[],[],{}
    interp, hashes=vectors()
    bundles={}
    official_flux={}
    profiles={}
    for case,run,meta,result in get_runs():
        rel=run.relative_to(ROOT).as_posix()
        lam=meta["wavelength"]
        t,trace,masks=scalar_series(run)
        log=(run/"log.txt").read_text()
        dt=float(re.search(r"FDTD Auto Time Step = ([\d.eE+-]+)",log)[1])
        grid_info=re.search(r"NX=(\d+) NY=(\d+) NZ=(\d+), NT=(\d+)",log)
        late={i:window(t,z,t[-1],lam) for i,z in trace.items()}
        prior={i:window(t,z,t[-1]-8*lam,lam) for i,z in trace.items()}
        diag=dict(source=rel,actual_dt_ct_um=dt,actual_grid_N=[int(x) for x in grid_info.groups()],
                  phase_half_step_deg=180*dt/lam, trace_ct_min=float(t[0]),trace_ct_end=float(t[-1]),
                  trace_median_spacing_ct_um=float(np.median(np.diff(t))),
                  trace_ct_min_spacing=float(np.min(np.diff(t))),scalar_cindices=masks,
                  exported={}, field_offsets_spatial=None, field_timestamps_individual=None,
                  late_window_ct_um=[float(t[-1]-8*lam),float(t[-1])],
                  native_returncode=result["native_returncode"])
        diagnostics[case]=diag
        base=dict(case=case,source=rel,grid_um=meta["grid"],half=meta.get("half"),
                  wavelength_um=lam,ct_um=meta["stop"],grade="B",
                  calibrated_absolute=False)
        for i in meta["field_monitors"]:
            x,y,v,header=port(run,i)
            diag["exported"][i]=dict(headers=header,dimensions=[len(x),len(y)],
                                     ranges_um=[[float(x[0]),float(x[-1])],[float(y[0]),float(y[-1])]])
        if "monitors" not in meta:
            ids=meta["expected_monitors"]
            official_flux[case]=(late[ids[1]],late[ids[0]])
            calibration.append(dict(base,kind="native_tmn_source_export_control",source_power_request=meta.get("source_power_request"),
                                    flux_out=late[ids[1]],native_forward_overlap_out=late[ids[0]],
                                    native_flux_normalization=meta.get("p0_index","first launch")))
            continue
        m=meta["monitors"]
        in_p,out_p=late[m["in6"]],late[m["out6"]]
        native_ratio=pair((in_p,out_p))
        native_prev=pair((prior[m["in6"]],prior[m["out6"]]))
        bundles[case]=(in_p,out_p,meta,native_prev)
        calibration.append(dict(base,kind="native_tmn_power_and_overlap",
                                native_flux_normalization=meta.get("p0_index","first launch"),
                                flux_in=in_p,flux_out=out_p,output_input_ratio=native_ratio,
                                output_input_db=db(native_ratio),prior_window_ratio=native_prev,
                                flux_out_near=late[m["out2"]],flux_out_13um=late[m["out6_13"]],
                                flux_out_18um=late[m["out6_18"]],
                                native_forward_overlap_in=late[m["in_overlap"]],
                                native_forward_overlap_out=late[m["out_overlap"]],
                                native_reverse_overlap_in=late[m["in_reverse_overlap"]],
                                native_reverse_overlap_out=late[m["out_reverse_overlap"]]))
        if case.startswith("source_plane"):
            probe=trace[m["behind"]]
            above=np.flatnonzero(abs(probe) > .01 * max(abs(probe)))
            diag["source_plane_localization"]=dict(requested_z_um=meta["source_z"],
                probe_z_um=-11.6,probe_outward_net=late[m["behind"]],
                zminus_face_net=late[m["zm"]],through_net=out_p,
                probe_first_1pct_peak_ct_um=float(t[above[0]]) if len(above) else None)
            continue
        if "xp" in m:
            labels=("xp","xm","yp","ym","out6","zm")
            faces={k:late[m[k]] for k in labels}
            net=sum(faces.values())
            earlier=sum(prior[m[k]] for k in labels)
            balance.append(dict(base,kind="native_signed_net_faces",input_plane_net=in_p,
                                through_plane_net=out_p,zminus_out=faces["zm"],
                                xp_out=faces["xp"],xm_out=faces["xm"],yp_out=faces["yp"],ym_out=faces["ym"],
                                y_faces_total=faces["yp"]+faces["ym"],
                                six_face_residual=net,six_face_residual_over_input_net=net/in_p,
                                early_residual_over_input_net=earlier/prior[m["in6"]],
                                input_incident=None,reflection=None,guided_through=None,
                                branch_plus_guided=None if meta["crossing"] else 0,
                                branch_minus_guided=None if meta["crossing"] else 0,
                                radiation=None,absorption=0,
                                native_volume_out=late[m["closed"]] if "closed" in m else None,
                                native_volume_minus_faces_over_input=(late[m["closed"]]-net)/in_p if "closed" in m else None,
                                behind_source_plane_net=late[m["behind"]] if "behind" in m else None,
                                signed_reverse_plane_error=(faces["zm"]+in_p)/in_p))
        monitors=[m["in_fields"],m["out_fields"]]
        measured=[port(run,i)[:3] for i in monitors]
        x0,y0,v=measured[1]
        if case in {"straight_g024","straight_g024_half"}:
            yh,zh,layout=signs(y0,v) if meta["half"] else (y0,v,"full")
            profiles[case]=(x0,yh,zh,layout)
        xr,yr,reverse,_=port(run,m["rev_fields"])
        if np.allclose(x0,-xr[::-1]) and np.array_equal(y0,yr):
            expected_global=v[:,:,::-1]
            axis_sign=np.array([-1,1,-1,-1,1,-1])[:,None,None]
            diag["rotation_180_component_relative_errors"]={
                "global_basis_assuming_x_coordinate_flip":difference(reverse,expected_global),
                "local_vector_basis_assuming_x_coordinate_flip":difference(reverse,axis_sign*expected_global)}
        for aperture in (6.5,7.25,8.0):
            for step in (-1,0,1):
                powers=[]
                for label, (x,y,z) in zip(("in6","out6"),measured):
                    if meta["half"]:
                        y,z,mirror=signs(y,z)
                        diag["half_layout"]=mirror
                    kx,ky=abs(x)<=aperture+1e-9,abs(y)<=aperture+1e-9
                    x,y=x[kx],y[ky]
                    v=z[TANGENTIAL][:,ky][:,:,kx].copy()
                    v[2:]*=np.exp(1j*step*np.pi*dt/lam)
                    f=flux(v)
                    power=integrate(f,x,y)
                    sim=simps(f,x,y)
                    powers.append((power,sim))
                    if not meta["crossing"]:
                        row=modal(y,x,v,interp)
                        gram.append(dict(base,grade="D",kind="derived_unaligned_export_trial",port=label,
                                         aperture_um=aperture,actual_half_x_um=float(max(abs(x))),
                                         actual_half_y_um=float(max(abs(y))),h_half_step_trial=step,
                                         port_flux=power,**row))
                ratio=pair((powers[0][0],powers[1][0]))
                ratio_s=pair((powers[0][1],powers[1][1]))
                calibration.append(dict(base,grade="D",kind="derived_export_grid_flux_trial",
                                        aperture_um=aperture,h_half_step_trial=step,
                                        flux_in=powers[0][0],flux_out=powers[1][0],
                                        output_input_ratio=ratio,output_input_db=db(ratio),
                                        simpson_ratio=ratio_s,simpson_db=db(ratio_s)))
    if {"official_raw_power1","official_raw_power4"} <= official_flux.keys():
        p1,o1=official_flux["official_raw_power1"]
        p4,o4=official_flux["official_raw_power4"]
        calibration.append(dict(case="official_raw_power4",reference="official_raw_power1",
                                kind="native_source_scaling_control",flux_in=p1,flux_out=p4,
                                output_input_ratio=p4/p1,output_input_db=db(p4/p1),
                                overlap_power_scale=o4/o1,grade="B",calibrated_absolute=False))
    full_name,half_name="straight_g024","straight_g024_half"
    if {full_name,half_name} <= profiles.keys():
        x,y,full,_=profiles[full_name]
        xh,yh,half,layout=profiles[half_name]
        ax,ay=abs(x)<=min(7.25,max(abs(xh))),abs(y)<=min(7.25,max(abs(yh)))
        xx,yy=np.meshgrid(x[ax],y[ay])
        points=np.stack((yy,xx),axis=-1)
        if min(yh)<=yy.min() and max(yh)>=yy.max() and min(xh)<=xx.min() and max(xh)>=xx.max():
            h=RegularGridInterpolator((yh,xh),half.transpose(1,2,0))(points).transpose(2,0,1)
            f=full[:,ay][:,:,ax]
            scale=np.vdot(h,f)/np.vdot(h,h)
            diagnostics[half_name]["full_domain_comparison"] = dict(
                layout=layout, common_phase_alignment_deg=float(np.angle(scale,deg=True)),
                scale_amplitude=float(abs(scale)), relative_complex_l2=difference(f,h*scale),
                native_flux_ratio_full_over_half=(bundles[full_name][1]/bundles[half_name][1]),
                poynting_export_full_over_reconstructed_half=(
                    integrate(flux(f[TANGENTIAL]),x[ax],y[ay])/
                    integrate(flux(h[TANGENTIAL]),x[ax],y[ay])),
                interpretation="A common monitor grid and one fitted phase/amplitude for comparison only.")
    for name,(p0,p1,meta,prior_ratio) in bundles.items():
        if meta["crossing"]:
            ref='straight_box_g024' if 'box' in name else f"straight_g{round(100*meta['grid']):03d}"
            if ref not in bundles:
                continue
            r0,r1,_,prev_ref=bundles[ref]
            relative=(p1/p0)/(r1/r0)
            calibration.append(dict(case=name,reference=ref,kind="paired_native_window_flux_scenario",
                                    grid_um=meta["grid"],flux_in=p0,flux_out=p1,
                                    reference_flux_in=r0,reference_flux_out=r1,
                                    output_input_ratio=relative,output_input_db=db(relative),
                                    prior_window_ratio=prior_ratio/prev_ref,
                                    grade="D",calibrated_absolute=False))
    history=REPO/"experiments/RSoft_OPTICAL_VALIDATION_PHASE4/01_power_normalization/assessment.json"
    prior_result=json.loads(history.read_text())["registered_phase3_control"]
    calibration.append(dict(case="historical_phase4_g010_half",kind="archive_derived_straight_qualification",
        source=str(history.relative_to(REPO)),grid_um=.1,half=True,
        flux_in=None,flux_out=None,output_input_ratio=float(prior_result["native_flux_ratio"]),
        output_input_db=db(float(prior_result["native_flux_ratio"])),
        archived_export_grid_db=prior_result["simpson_db"],
        archived_forward_modal_ratio_db=prior_result["projected_forward_db"],grade="D",
        calibrated_absolute=False))
    table("absolute_power_calibration.csv",calibration)
    table("modal_gram_audit.csv",gram)
    table("closed_surface_power_balance.csv",balance)
    q.save(ROOT/"yee_sampling_diagnostics.json",dict(
        absolute_alignment_verified=False, release_rows=0, cases=diagnostics,
        reference_source=MODES.relative_to(ORIGINAL).as_posix(), reference_sha256=hashes,
        spatial_trial_policy="Only documented monitor output coordinates. Raw native Yee node coordinates and interpolation kernel missing.",
        time_trial_policy="Treat plus/minus/zero factors as sensitivity tests. Individual export timestamp and DFT shift metadata missing.",
        half_policy="Mirror only a known TM y-symmetry sector using polar E and axial H signs from section 6.C.3. Validate against full domain.",
        raw_balance_policy="Six signed face integrals in normalized native monitor units. Blank entries are unresolved physical channel powers."))
    print(json.dumps(dict(calibration=len(calibration),gram=len(gram),balance=len(balance),cases=list(diagnostics))))


if __name__=="__main__":
    analyze()

