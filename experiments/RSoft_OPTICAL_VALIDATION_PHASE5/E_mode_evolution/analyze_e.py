"""Recompute E measurements, keeping native, vector projections and scalar fields separate."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import re
import sys

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from scipy.linalg import expm
from scipy.interpolate import RectBivariateSpline
from scipy.signal import find_peaks

from native_e import ROOT, PHASE, ORIGINAL, SOURCE, RADIUS, PORT, BASIS, monitor, read, save, sha

D = PHASE / "D_curvature_transition" / "modal_transition_matrices"
B = PHASE / "B_planar_single_arc"
HEIGHTS = (50, 100, 200, 250, 300, 450, 700)
FLOOR = 1e-7
PROVENANCE = {}


def csv_save(name, rows):
    if not rows:
        return
    columns = list(dict.fromkeys(column for row in rows for column in row))
    output = ROOT / (name + ".csv")
    tmp = output.with_suffix(".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, columns)
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(output)


def arc_coordinates(z, h, gap=0):
    theta = math.acos(1 - h / (2*RADIUS))
    za = PORT + RADIUS*math.sin(theta)
    zb = za + gap*math.cos(theta)
    zc = zb + RADIUS*math.sin(theta)
    aa = np.arcsin(np.clip((z-PORT)/RADIUS, 0, math.sin(theta)))
    ab = np.arcsin(np.clip((zc-z)/RADIUS, 0, math.sin(theta)))
    sa = PORT+RADIUS*theta
    sb = sa+gap
    sc = sb+RADIUS*theta
    xa = h/2
    xb = xa+gap*math.sin(theta)
    xc = xb+h/2
    s = np.select([z < PORT, z < za, z < zb, z < zc],
                  [z, PORT+RADIUS*aa, sa+(z-za)/math.cos(theta), sc-RADIUS*ab], sc+z-zc)
    x = np.select([z < PORT, z < za, z < zb, z < zc],
                  [0, RADIUS*(1-np.cos(aa)), xa+(z-za)*math.tan(theta),
                   xc-RADIUS*(1-np.cos(ab))], xc)
    return s, x, (PORT, sa, sb, sc, sc+PORT)


def geometry_settings(path):
    text = path.read_text(encoding="ascii")
    values = dict(re.findall(r"(?m)^(\w+) = ([^\n]+)", text))
    fields = ("sim_tool", "dimension", "eim", "vector", "free_space_wavelength", "background_index",
              "delta", "width", "height", "grid_size", "grid_size_y", "boundary_min",
              "boundary_max", "boundary_min_y", "boundary_max_y", "alpha", "background_alpha",
              "step_size", "bc_type", "scheme", "pade_order", "pade_order_denominator")
    return {name: values[name] for name in fields}


def source_info(name, path, native=False):
    if native:
        marker = read(path.parent / "success.json")
        assert marker["attempt"] == path.name
        for n, digest in marker["hashes"].items():
            assert sha(path/n) == digest, (path, n)
        execution = read(path/"execution.json")
        params = execution["metadata"]
        location = str(path.relative_to(ROOT))
        solver = params["solver_sha256"]
        step = float(geometry_settings(path/"design.ind")["step_size"])
        monitor_step = 2
    else:
        marker = read(path.parent / "success.json")
        assert marker["attempt"] == path.name
        execution = read(path/"execution.json")
        params = execution["parameters"]
        assert sha(path/"design.ind") == params["input_sha256"]
        for n, digest in params["auxiliary_sha256"].items():
            assert sha(path/n) == digest, (path, n)
        for n, digest in marker["output_sha256"].items():
            assert sha(path/n) == digest, (path, n)
        location = str(path.relative_to(ORIGINAL))
        solver = params["solver_sha256"]
        step = float(geometry_settings(path/"design.ind")["step_size"])
        monitor_step = float(params["options"].get("monitor_step_size", step))
    PROVENANCE[name] = dict(root="Task E" if native else "designated native RSoft root",
                            path=location, solver="RSoft BeamPROP 2020.03", solver_sha256=solver,
                            configuration=geometry_settings(path/"design.ind"), monitor_step_um=monitor_step,
                            files={n: sha(path/n) for n in ("design.ind", *BASIS, "execution.json", "out.mon", "out.fld")})
    return step, monitor_step


def load_monitor(path, endpoint, tolerance):
    header = (path/"out.mon").read_text(encoding="ascii").splitlines()[:5]
    assert header[2].split(":")[1].split() == [
        "FILE_POWER", "TOTAL_POWER", "FILE_PHASE", "FILE_POWER",
        "FILE_POWER", "FILE_PHASE", "FILE_PHASE"]
    assert header[3].split(":")[1].split() == ["1", "0", "1", "1", "1", "1", "1"]
    assert header[4].split(":")[1].split() == ["0", "0", "0", "1", "2", "1", "2"]
    result = np.loadtxt(path/"out.mon", skiprows=5, ndmin=2)
    assert result.shape[1] == 8 and np.isfinite(result).all() and np.all(np.diff(result[:, 0]) > 0)
    assert np.min(result[:, [1, 2, 4, 5]]) >= 0
    assert abs(result[-1, 0]-endpoint) <= tolerance*1.1, (path, result[-1, 0], endpoint)
    return result


def rows_for(name, data, s, kind, h=None, gap=0):
    rows = []
    for row, ss in zip(data, s):
        z, p0, window, ph0, px, py, phx, phy = row
        guided = p0+px+py
        out = dict(case=name, kind=kind, height_um=h, gap_um=gap, z_um=z, s_um=ss,
                   window_axial=window, projected_sum=guided, window_minus_projected=window-guided,
                   launch_window_minus_window=data[0, 2]-window)
        for tag, p, phase in (("fund", p0, ph0), ("odd_plane", px, phx), ("odd_orth", py, phy)):
            a = math.sqrt(p)*np.exp(1j*np.deg2rad(phase))
            out.update({f"p_{tag}": p, f"phase_{tag}_native_deg": phase,
                        f"a_{tag}_native_re": a.real, f"a_{tag}_native_im": a.imag,
                        f"rel_{tag}_deg": (phase-ph0+180)%360-180 if p>=FLOOR and p0>=FLOOR else None})
        rows.append(out)
    return rows


def field_row(path, case, h, gap=0, straight=False):
    with (path/"out.fld").open(encoding="ascii") as handle:
        handle.readline()
        handle.readline()
        nx, xmin, xmax, plane, fld_format, *_ = handle.readline().split()
        ny, ymin, ymax = handle.readline().split()[:3]
        samples = np.loadtxt(handle)
    assert fld_format == "OUTPUT_AMP_PHASE_3D" and samples.size == 2*int(nx)*int(ny)
    p = samples.reshape(int(nx), int(ny), 2)[:, :, 0].T**2
    x = np.linspace(float(xmin), float(xmax), int(nx))
    y = np.linspace(float(ymin), float(ymax), int(ny))
    wx, wy = np.ones(len(x)), np.ones(len(y))
    wx[[0, -1]] = .5
    wy[[0, -1]] = .5
    p *= wx[None, :]*wy[:, None]
    z = float(plane)
    if straight:
        s, core = z, 0
    else:
        ss, xx, _ = arc_coordinates(np.array([z]), h, gap)
        s, core = ss[0], xx[0]
    mx = float(p.sum(axis=0)@x/p.sum())
    my = float(p.sum(axis=1)@y/p.sum())
    return dict(case=case, kind="native_scalar_axial_intensity_centroid",
                height_um=h, gap_um=gap, z_um=z, s_um=s, x_um=mx, y_um=my,
                core_x_um=core, dx_from_core_um=mx-core, raw_integral=p.sum()*(x[1]-x[0])*(y[1]-y[0]),
                field_sha256=sha(path/"out.fld"))


def peaks_for(name, data, s, sections, height, source):
    rows, stats = [], []
    for k, lo, hi in (("arc1", sections[0], sections[1]), ("arc2", sections[2], sections[3])):
        ids = np.flatnonzero((s > lo+15) & (s < hi-15))
        peaks = ids[find_peaks(data[ids, 4], prominence=.001,
                              distance=max(1, round(160/np.median(np.diff(s)))))[0]]
        for i, peak in enumerate(peaks):
            rows.append(dict(case=name, height_um=height, source=source, arc=k,
                             s_um=s[peak], p_odd=data[peak, 4],
                             spacing_um=s[peak]-s[peaks[i-1]] if i else None))
        distances = np.diff(s[peaks])
        if len(distances):
            stats.append((k, len(distances), float(np.median(distances))))
    return rows, stats


def history():
    with (SOURCE/"height_best_available.csv").open(encoding="utf-8-sig", newline="") as handle:
        choices = {int(r["rise_um"]): r for r in csv.DictReader(handle) if int(r["rise_um"]) in HEIGHTS}
    results, tracks, peaks, fields = [], [], [], []
    with (PHASE.parent/"RSoft_FINAL"/"optical_database"/"s_bend_loss_final.csv").open(
            encoding="utf-8-sig", newline="") as handle:
        frozen = list(csv.DictReader(handle))
    save(ROOT/"frozen_endpoint_reference.json", frozen)
    for h in HEIGHTS:
        common = SOURCE/f"h{h}_arc_a0_g0.5_z2_p20_projection"
        candidates = []
        for marker in common.glob("*/success.json"):
            attempt = marker.parent/read(marker)["attempt"]
            design = (attempt/"design.ind").read_text(encoding="ascii")
            if re.search(r"(?m)^\s*monitor_file = basis1\.dat\s*$", design) and (attempt/"along_path.csv").exists():
                candidates.append(attempt)
        if not candidates:
            raise FileNotFoundError(common)
        common = max(candidates, key=lambda path: path.name)
        best = ORIGINAL/choices[h]["path"]
        for level, path in (("common", common), ("archive_selected", best)):
            name = f"h{h}_{level}"
            step, mon_step = source_info(name, path)
            angle = math.acos(1 - h/(2*RADIUS))
            end = 2*PORT + 2*RADIUS*math.sin(angle)
            data = load_monitor(path, end, max(step, mon_step))
            s, _, sections = arc_coordinates(data[:, 0], h)
            rows = rows_for(name, data, s, "native_historical_scalar_monitors", h)
            tracks.extend(rows)
            field = field_row(path, name, h)
            fields.append(field)
            p, stats = peaks_for(name, data, s, sections, h, "native_historical")
            peaks.extend(p)
            results.append(rows[-1] | dict(arc_um=RADIUS*angle, physical_length_um=sections[-1],
                                          unsampled_port_tail_um=sections[-1]-s[-1],
                                          odd_peak_power=float(data[:,4].max()),
                                          median_arc1_spacing_um=next((t[2] for t in stats if t[0]=="arc1"),None),
                                          median_arc2_spacing_um=next((t[2] for t in stats if t[0]=="arc2"),None),
                                          archive_configurations=choices[h]["run_configurations"],
                                          archive_abs_finest_delta_l00_db=choices[h]["abs_finest_delta_from_baseline_db"]))
    for label in ("input", "first_arc_mid", "junction", "second_arc_mid", "output"):
        folder = SOURCE/f"field_h50_{label}"
        marker, = folder.glob("*/success.json")
        name = f"h50_field_{label}"
        path = marker.parent/read(marker)["attempt"]
        source_info(name, path)
        fields.append(field_row(path, name, 50))
    folder = SOURCE/"field_h50_xz"
    marker, = folder.glob("*/success.json")
    path = marker.parent/read(marker)["attempt"]
    source_info("h50_native_centerline_slices", path)
    for x_path in sorted(path.glob("out.[0-9][0-9][0-9]")):
        with x_path.open(encoding="ascii") as handle:
            handle.readline()
            n, lo, hi, z, kind, *_ = handle.readline().split()
            amp = np.loadtxt(handle)
        assert kind == "OUTPUT_AMPLITUDE" and amp.size == int(n)
        x = np.linspace(float(lo), float(hi), int(n))
        p = amp**2
        p[[0,-1]] *= .5
        s, core, _ = arc_coordinates(np.array([float(z)]), 50)
        centroid = float(p@x/p.sum())
        fields.append(dict(case="h50_native_centerline_slices", kind="native_scalar_x_line_intensity_centroid",
                           height_um=50, gap_um=0, z_um=float(z), s_um=s[0], x_um=centroid,
                           core_x_um=core[0], dx_from_core_um=centroid-core[0], field_sha256=sha(x_path)))
        PROVENANCE["h50_native_centerline_slices"]["files"][x_path.name] = sha(x_path)
    return results, tracks, peaks, fields


def native_gaps():
    if not (ROOT/"native_queue_summary.json").exists():
        return [], [], [], []
    jobs = read(ROOT/"native_plan.json")
    cases, data_by_case, fields, tracks, peaks = [], {}, [], [], []
    mixed, endpoint_checks = [], {}
    for path in sorted((ROOT/"native").glob("*/*/success.json")):
        name = path.parents[1].name
        if path.parent.name not in {jobs[name]["key"], jobs[name]["key"][:16]}:
            continue
        meta = jobs[name]
        work = path.parent/read(path)["attempt"]
        source_info(name, work, native=True)
        data = monitor(work/"out.mon", meta["endpoint_z_um"])
        g = meta["gap_um"]
        if meta["straight"]:
            s = data[:, 0]
            sections = None
        else:
            s, _, sections = arc_coordinates(data[:, 0], 50, g)
            p, _ = peaks_for(name, data, s, sections, 50, "native_gap")
            peaks.extend(p)
        data_by_case[name] = (data, s, sections)
        center = 0 if meta["straight"] else 50+g*math.sin(math.acos(1-50/(2*RADIUS)))
        endpoint_checks[name] = endpoint_fit(work, name, center)
        if meta["launch"] == 2:
            mixed.append(straight_phase_fit(name,data))
            PROVENANCE[name]["files"]["mix.dat"] = sha(work/"mix.dat")
        fields.append(field_row(work, name, 50, g, meta["straight"]))
        tracks.extend(rows_for(name, data, s, "native_gap_scalar_monitors", 50, g))
    for name, (data, s, sections) in data_by_case.items():
        if sections is None:
            continue
        m = jobs[name]
        ref_name = f"{m['tier']}_straight_L390_in{m['launch']}"
        if ref_name not in data_by_case:
            continue
        ref, rs, _ = data_by_case[ref_name]
        output = np.flatnonzero(s <= rs[-1]+1e-8)[-1]
        assert sections[-2] < s[output] <= sections[-1]+.01
        r = np.array([np.interp(s[output], rs, ref[:, j]) for j in (1, 2, 4, 5)])
        raw = data[output, [1, 2, 4, 5]]
        if m["launch"] == 0:
            assert data[0,1] > .90 and data[0,4] < .02
        else:
            assert data[0,1] < .02 and data[0,4] > .90
        endpoint_checks[name]["monitor_fund_fraction_of_retained"] = raw[0]/raw[[0,2,3]].sum()
        endpoint_checks[name]["monitor_odd_fraction_of_retained"] = raw[2]/raw[[0,2,3]].sum()
        gl, gr = raw[[0, 2, 3]].sum(), r[[0, 2, 3]].sum()
        primary = 0 if m["launch"] == 0 else 2
        slope, rms, entrance, exit_ = (None,)*4
        selected = ((s > sections[1]+15) & (s < sections[2]-15)
                    & (data[:, 1]>FLOOR) & (data[:, 4]>FLOOR))
        if selected.sum() >= 8:
            phase = np.unwrap(np.deg2rad(data[selected, 6]-data[selected, 3]))
            coeff = np.polyfit(s[selected]-sections[1], phase, 1)
            slope = float(coeff[0])
            rms = float(np.sqrt(np.mean((phase-np.polyval(coeff,s[selected]-sections[1]))**2)))
            entrance, exit_ = ((np.rad2deg(np.polyval(coeff,v))+180)%360-180
                                for v in (0,m["gap_um"]))
        cases.append(dict(case=name, reference=ref_name, tier=m["tier"], launch=m["launch"],
                          gap_um=m["gap_um"], s_out_um=s[output], arc_um=m["arc_um"],
                          last_monitor_s_um=s[-1], p_fund_input=data[0,1], p_odd_input=data[0,4],
                          ref_s_at_or_above_um=rs[np.searchsorted(rs,s[output]-1e-8)],
                          additional_s_offset_to_full_port_um=sections[-1]-s[output],
                          p_fund=raw[0], p_odd_plane=raw[2], p_odd_orth=raw[3],
                          projected_sum=gl, window=raw[1], window_minus_projected=raw[1]-gl,
                          ref_p_fund=r[0], ref_p_odd_plane=r[2], ref_p_odd_orth=r[3],
                          ref_projected_sum=gr, ref_window=r[1],
                          fundamental_deembed_db=-10*np.log10(raw[0]/r[0]) if m["launch"]==0 else None,
                          same_launch_deembed_db=-10*np.log10(raw[primary]/r[primary]),
                          projected_deembed_db=-10*np.log10(gl/gr),
                          window_deembed_db=-10*np.log10(raw[1]/r[1]),
                          gap_phase_slope_rad_um=slope, gap_phase_fit_rms_rad=rms,
                          gap_phase_entry_deg=entrance, gap_phase_exit_deg=exit_,
                          gap_beat_um=2*np.pi/abs(slope) if slope else None))
    csv_save("native_straight_mixed_beat", mixed)
    csv_save("native_independent_endpoint_fit", list(endpoint_checks.values()))
    return cases, tracks, peaks, fields


def straight_phase_fit(name, data):
    selected = ((data[:,0] >= 100) & (data[:,0] <= data[-1,0]-100)
                & (data[:,1] > .05) & (data[:,4] > .05))
    z = data[selected,0]
    phase = np.unwrap(np.deg2rad(data[selected,6]-data[selected,3]))
    if len(z)<20:
        raise ValueError(f"Insufficient mixed straight phase samples: {name}")
    slope, intercept = np.polyfit(z,phase,1)
    rms = np.sqrt(np.mean((phase - slope*z - intercept)**2))
    return dict(case=name, s_min_um=z[0], s_max_um=z[-1],
                fit_samples=len(z), p0_initial=data[0,1], odd_initial=data[0,4],
                phase_slope_rad_um=slope, beat_um=2*np.pi/abs(slope), phase_fit_rms_rad=rms)


def endpoint_fit(path, name, center):
    sys.path.insert(0, str(B))
    from field_check_b import field
    x, y, z, e = field(path/"out.fld")
    columns = []
    for mode in BASIS:
        bx, by, _, profile = field(path/mode)
        profile = RectBivariateSpline(by,bx,profile,kx=3,ky=3)(y,x-center)
        profile *= (abs(y[:,None])<=max(by))*(abs(x[None,:]-center)<=max(bx))
        columns.append(profile.ravel())
    A = np.column_stack(columns)
    fit, *_ = np.linalg.lstsq(A,e.ravel(),rcond=None)
    fit_power = abs(fit)**2
    projected = A@fit
    gram = A.conj().T@A
    return dict(case=name, field_z_um=z, field_gram_condition=np.linalg.cond(gram),
                field_projection_fraction=np.vdot(projected,projected).real/np.vdot(e,e).real,
                field_fund_fraction_of_retained=fit_power[0]/fit_power.sum(),
                field_odd_fraction_of_retained=fit_power[1]/fit_power.sum(),
                field_sha256=sha(path/"out.fld"))


def matrix(block):
    return np.array(block["real"]) + 1j*np.array(block["imag"])


def vector_projection():
    hashes = read(D/"sha256_index.json")
    def get(name):
        file = D/(name+".json")
        digest = sha(file)
        if name+".json" in hashes:
            assert digest == hashes[name+".json"], name
        PROVENANCE[f"D/{name}"] = dict(path=str(file.relative_to(PHASE)), sha256=digest)
        return read(file)

    info = get("basis_and_phase")
    handoff = get("E_HANDOFF")
    definitions = info["basis_definition"]
    k0 = info["k0_in_um_inv"]
    carrier = info["cladding_carrier_neff"]
    straight = definitions["S"]
    n = matrix(straight["neff"]).real
    beta = k0*np.diag(n)
    gram = matrix(straight["gram"]).conj()
    assert np.max(abs(gram[:2,2:])) < 1e-5
    prop = lambda length: expm(1j*k0*(n-carrier*np.eye(6))*length)
    beats, rows, coefficients = [], [], []
    for i, mode in enumerate(straight["canonical_order"]):
        dn = n[i,i]-n[0,0]
        dbeta = beta[i]-beta[0]
        beats.append(dict(mode=mode, native_index=straight["native_mode_order"][i],
                          neff=n[i,i], beta_rad_um=beta[i], delta_beta_from_Fx_rad_um=dbeta,
                          beat_from_Fx_um=2*np.pi/abs(dbeta) if abs(dn)>1e-10 else None))
    arc_lengths = []
    for h in HEIGHTS:
        length = RADIUS*math.acos(1-h/(2*RADIUS))
        arc_lengths.append((f"R15_S_h{h}", length))
    for route, value in handoff["real_route_reference_planes"].items():
        for segment in value["segments"]:
            arc_lengths.append((route+"/"+segment["segment"], segment["length_mm"]*1000))
    phase_comparisons = [
        dict(section=section, length_um=length, mode=b["mode"],
             straight_equivalent_cycles=length/b["beat_from_Fx_um"],
             straight_equivalent_relative_deg=(np.rad2deg(length*b["delta_beta_from_Fx_rad_um"])+180)%360-180)
        for section, length in arc_lengths for b in beats if b["beat_from_Fx_um"]]
    for src, dest in (("P15","M15"), ("P15","P15"), ("P15","M45"), ("P45","M15")):
        a = get(f"{src}_to_S")
        b = get(f"S_to_{dest}")
        c = get(f"{src}_to_{dest}")
        assert a["destination_order"] == b["source_order"] == straight["canonical_order"]
        A, B, C = [matrix(x["forward_projection"]).conj() for x in (a,b,c)]
        G = matrix(definitions[dest]["gram"]).conj()
        np.testing.assert_allclose(G, np.eye(2), atol=2e-8)
        for excitation in range(2):
            launch = np.eye(2,dtype=complex)[:,excitation]
            first = A@launch
            paths = [B[:,:2] @ first[:2], *[B[:, j]*first[j] for j in range(2,6)]]
            for j, path in enumerate(paths):
                coefficients.append(dict(sequence=f"{src}_S_{dest}", launch=a["source_order"][excitation],
                                         intermediate=("F_subspace" if j==0 else straight["canonical_order"][j+1]),
                                         destination_re=path.real.tolist(), destination_im=path.imag.tolist()))
            for length in sorted(set(range(0, 901, 5)) | {98,195,293,390}):
                state = prop(length)@first
                powers = lambda v: float(np.vdot(v,G@v).real)
                channels = [B[:,:2]@state[:2], *[B[:,j]*state[j] for j in range(2,6)]]
                full = B@state
                np.testing.assert_allclose(full,sum(channels),atol=1e-12)
                rows.append(dict(sequence=f"{src}_S_{dest}", launch=a["source_order"][excitation],
                                 gap_um=length, topology="two_straight_interfaces",
                                 output_F0=abs(full[0])**2, output_F1=abs(full[1])**2,
                                 output_F_coherent=powers(full),
                                 output_F_dephased=sum(powers(v) for v in channels),
                                 output_F_no_straight_H=powers(channels[0]),
                                 straight_retained_flux=float(np.vdot(state,gram@state).real),
                                 output_F_same_pol=abs(full[excitation])**2))
            if src != dest:
                direct = C@launch
                rows.append(dict(sequence=f"{src}_{dest}", launch=a["source_order"][excitation],
                                 gap_um=0, topology="single_direct_curvature_interface",
                                 output_F0=abs(direct[0])**2, output_F1=abs(direct[1])**2,
                                 output_F_coherent=float(np.vdot(direct,G@direct).real),
                                 output_F_same_pol=abs(direct[excitation])**2))
    save(ROOT/"vector_projection_coefficients.json", coefficients)
    csv_save("vector_straight_beat", beats)
    csv_save("straight_equivalent_arc_phase", phase_comparisons)
    csv_save("vector_gap_diagnostic", rows)
    return beats, rows


def archive_and_vector():
    hist, nums, peaks, fields = history()
    gap, gap_nums, gap_peaks, gap_fields = native_gaps()
    beats, vector = vector_projection()
    csv_save("native_history_endpoints", hist)
    csv_save("native_history_along_path", nums)
    csv_save("native_gap_outputs", gap)
    csv_save("native_gap_along_path", gap_nums)
    csv_save("native_odd_power_peaks", peaks+gap_peaks)
    csv_save("native_field_centroids", fields+gap_fields)
    save(ROOT/"source_hashes.json", PROVENANCE)
    print(f"Historical {len(hist)} profiles / {len(nums)} rows. Native paired {len(gap)} / {len(gap_nums)} rows. "
          f"Vector {len(beats)} modes / {len(vector)} outputs.", flush=True)


if __name__ == "__main__":
    archive_and_vector()

