"""Along-path continuation of the C scalar solver and controlled odd-channel ablation."""
import math
import os
from pathlib import Path
import sys
import time

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
import psutil
import scipy

from analyze_e import B, D, FLOOR, HEIGHTS, csv_save
from native_e import ROOT, PHASE, GIB, RADIUS, PORT, log, read, request, save, sha

sys.path.insert(0, str(B))
from local_b import Propagator, SETTINGS, contrast


class Engine(Propagator):
    def tick(self):
        self.steps += 1
        if self.steps % 48:
            return
        if request():
            raise RuntimeError(f"Scalar diagnostic interrupted: {request()}")
        if psutil.virtual_memory().available < GIB:
            raise RuntimeError("Scalar diagnostic paused by memory guard")
        if time.monotonic()-self.last_sample > 5:
            self.sample()

    def sample(self):
        proc = psutil.Process()
        log("resource_usage.csv", self.job, proc.pid, psutil.cpu_percent(),
            psutil.virtual_memory().available, proc.memory_info().rss, "")
        self.last_sample = time.monotonic()


def frame(engine, field):
    intens = abs(field)**2
    result = engine.measure(field)
    a = np.array(result["mode_amplitudes_re_im"])
    c = a[:,0] + 1j*a[:,1]
    p = result["mode_powers"]
    return dict(p_fund=p[0], p_odd_plane=p[1], p_odd_orth=p[2],
                a0_re=c[0].real, a0_im=c[0].imag, ax_re=c[1].real, ax_im=c[1].imag,
                ay_re=c[2].real, ay_im=c[2].imag,
                rel_odd_plane_deg=np.angle(c[1]*c[0].conj(), deg=True) if min(p[:2])>=FLOOR else None,
                rel_odd_orth_deg=np.angle(c[2]*c[0].conj(), deg=True) if min(p[0],p[2])>=FLOOR else None,
                guided=result["guided"], window=result["window"], window36=result["window_fixed_36um"],
                window_minus_projection=result["window"]-result["guided"], launch_minus_window=1-result["window"],
                centroid_x_um=intens.sum(axis=0)@engine.x/intens.sum(),
                centroid_y_um=intens.sum(axis=1)@engine.x/intens.sum())


def real_routes(engine):
    paths = read(D/"E_HANDOFF.json")["real_route_reference_planes"]
    profiles, checks = [], []
    for case in ("G4_r2_2p1_2p2","G4_r156_0p1_0p4"):
        engine.job = case
        source = (D/paths[case]["C_scalar_base"][0]).resolve()
        reference = read(source)
        params = reference["parameters"]
        key = sha(Path(__file__)) + sha(source) + sha(B/"local_b.py") + scipy.__version__ + np.__version__
        special = ROOT / f"{case}_scalar_profile.json"
        if special.exists():
            cached = read(special)
            if cached["key"] == key:
                profiles.extend(cached["rows"])
                checks.append(cached["check"])
                continue
        assert params["pitch_ds_halfwidth_capwidth_cappeak"] == list(SETTINGS["resolved_base"])
        assert params["versions"]["kernel_sha256"] == sha(B/"local_b.py")
        lead = params["lead_um_each"]
        sequence = [[lead,0], *params["sequence_um_um_inv"], [lead,0]]
        field = engine.modes[0].astype(complex)
        rows = [dict(case=case, segment="launch", s_um=-lead, curvature_um_inv=0, **frame(engine, field))]
        position = -lead
        errors = []
        blocks = 40
        log("execution_index.csv", case, "scalar_started", sha(source), "", "")
        engine.sample()
        for index, (length, kappa) in enumerate(sequence):
            expected = (reference["entrance"] if index==0 else reference["output"] if index==len(sequence)-1
                        else reference["junctions"][index-1])
            full = math.floor(length/engine.ds)
            for start in range(0, full, blocks):
                steps = min(blocks, full-start)
                field = engine.full_steps(field, steps, kappa)
                rows.append(dict(case=case, segment=index, s_um=position+(start+steps)*engine.ds,
                                 curvature_um_inv=kappa, **frame(engine, field)))
            remainder = length-full*engine.ds
            if remainder > 1e-10:
                field = engine.full_steps(field, 1, kappa, remainder)
                rows.append(dict(case=case, segment=index, s_um=position+length,
                                 curvature_um_inv=kappa, **frame(engine, field)))
            position += length
            got = engine.measure(field)
            errors.append(float(np.max(abs(np.array(got["mode_amplitudes_re_im"])-
                                           np.array(expected["mode_amplitudes_re_im"])))))
        if max(errors)>2e-9:
            raise ValueError(f"Scalar C phase replay mismatch for {case}: {errors}")
        check = dict(case=case, source=str(source.relative_to(PHASE)), source_sha256=sha(source),
                     kernel_sha256=sha(B/"local_b.py"), numpy=np.__version__, scipy=scipy.__version__,
                     max_complex_component_error=max(errors), sample_count=len(rows),
                     segment_end_component_errors=errors, straight_neff=engine.neff.tolist())
        save(special, dict(key=key, rows=rows, check=check))
        log("execution_index.csv", case, "scalar_completed", sha(source), "", sha(special))
        profiles.extend(rows)
        checks.append(check)
    csv_save("planar_scalar_along_path", profiles)
    save(ROOT/"planar_scalar_replay_verification.json", checks)


def sbend_profiles(engine):
    profiles = []
    key = (sha(Path(__file__)),sha(B/"local_b.py"),scipy.__version__,np.__version__)
    for height in HEIGHTS:
        case = f"scalar_S_h{height}"
        special = ROOT/f"{case}_profile.json"
        if special.exists():
            cached = read(special)
            if tuple(cached["key"]) == key:
                profiles.extend(cached["rows"])
                continue
        engine.job = case
        log("execution_index.csv", case, "scalar_started", key[0], "", "")
        engine.sample()
        arc = RADIUS*math.acos(1-height/(2*RADIUS))
        field = engine.modes[0].astype(complex)
        rows = [dict(case=case, height_um=height, segment="launch", s_um=0,
                     curvature_um_inv=0, **frame(engine,field))]
        s = 0.
        for segment, (length,kappa) in enumerate(((PORT,0),(arc,1/RADIUS),(arc,-1/RADIUS),(PORT,0))):
            full = math.floor(length/engine.ds)
            for j in range(0,full,16):
                count = min(16,full-j)
                field = engine.full_steps(field,count,kappa)
                rows.append(dict(case=case,height_um=height,segment=segment,
                                 s_um=s+(j+count)*engine.ds,curvature_um_inv=kappa,**frame(engine,field)))
            if length-full*engine.ds > 1e-10:
                field = engine.full_steps(field,1,kappa,length-full*engine.ds)
                rows.append(dict(case=case,height_um=height,segment=segment,s_um=s+length,
                                 curvature_um_inv=kappa,**frame(engine,field)))
            s += length
        save(special,dict(key=key,rows=rows))
        log("execution_index.csv",case,"scalar_completed",key[0],"",sha(special))
        profiles.extend(rows)
    csv_save("sbend_scalar_along_path",profiles)


def gap_controls(engine):
    rows = []
    def propagate(field, length, kappa):
        return engine.advance(field, length, kappa)

    odd = engine.modes[1]
    variants = (("R15_R15_H50",15000,15000,50,-1,(0,98,195,293,390),(0,1)),
                ("R15_R15_H100",15000,15000,100,-1,(0,195,390),(0,)),
                ("R15_R45",15000,45000,50,-1,(0,195,390),(0,)),
                ("R15_R15_same_turn",15000,15000,50,1,(0,195,390),(0,)))
    for case, r1, r2, h, sign, gaps, inputs in variants:
        key = (sha(Path(__file__)),sha(B/"local_b.py"),scipy.__version__,np.__version__)
        special = ROOT/f"{case}_scalar_control.json"
        if special.exists():
            cached = read(special)
            if tuple(cached["key"]) == key:
                rows.extend(cached["rows"])
                continue
        engine.job = case
        engine.sample()
        start = len(rows)
        log("execution_index.csv", case, "scalar_started", key[0], "", "")
        angle = math.acos(1-h/30000)
        for mode in inputs:
            up = engine.modes[mode].astype(complex)
            left = propagate(up,100,0)
            after1 = propagate(left,r1*angle,1/r1)
            for gap in gaps:
                state = propagate(after1,gap,0)
                odd_component = np.vdot(odd,state)*odd
                ref = engine.measure(propagate(up,200+(r1+r2)*angle+gap,0))
                def finish(value):
                    return engine.measure(propagate(propagate(value,r2*angle,sign/r2),100,0))
                full = finish(state)
                inverted = finish(state-2*odd_component)
                removed = finish(state-odd_component)
                powers = lambda data: np.array([*data["mode_powers"],data["guided"],data["window"]])
                c, i, r = map(powers,(full,inverted,removed))
                deph = (c+i)/2
                denominator = ref["mode_powers"][0]
                rows.append(dict(case=case, launch=("fund" if mode==0 else "odd_plane"),
                                 gap_um=gap, first_arc_um=r1*angle, second_arc_um=r2*angle,
                                 kappa1_um_inv=1/r1,kappa2_um_inv=sign/r2,
                                 input_at_gap_odd_power=float(np.vdot(odd_component,odd_component).real),
                                 coherent_fund=c[0], dephased_odd_only_fund=deph[0], removed_odd_fund=r[0],
                                 coherent_odd=c[1],dephased_odd_only_odd=deph[1], removed_odd_odd=r[1],
                                 coherent_guided=c[3], dephased_odd_only_guided=deph[3], removed_odd_guided=r[3],
                                 coherent_window=c[4], dephased_odd_only_window=deph[4], removed_odd_window=r[4],
                                 reference_fund=denominator,reference_odd=ref["mode_powers"][1],
                                 fundamental_deembed_db=contrast(full,ref)["fundamental"] if mode==0 else None))
        save(special, dict(key=key, rows=rows[start:]))
        log("execution_index.csv", case, "scalar_completed", key[0], "", sha(special))
    csv_save("scalar_gap_controls",rows)


if __name__ == "__main__":
    psutil.cpu_percent()
    engine = Engine(SETTINGS["resolved_base"])
    real_routes(engine)
    gap_controls(engine)
    sbend_profiles(engine)
    print("Scalar planar replay and gap controls finished.", flush=True)

