"""Phase O optical reductions. Read upstream inputs and return local diagnostics."""
import csv
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parent
PHASE = ROOT.parent
D = PHASE / "D_curvature_transition"
MATRICES = D / "modal_transition_matrices"
E = PHASE / "E_mode_evolution"
K = PHASE / "K_multiple_crossing"
N = PHASE / "N_incoherent_multimode_network"
sys.path.insert(0, str(D))
import analyze_d as fem


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def matrix(data):
    return np.asarray(data["real"]) + 1j * np.asarray(data["imag"])


def encode(array):
    array = np.asarray(array)
    return {"real": array.real.tolist(), "imag": array.imag.tolist()}


def maxabs(array):
    return float(np.max(np.abs(array)))


def gram_root(g, inverse=False):
    values, vectors = np.linalg.eigh((g + g.conj().T) / 2)
    if min(values) <= 0 or maxabs(g - g.conj().T) > 1e-8:
        raise ValueError("Expected positive-definite Hermitian flux Gram")
    return (vectors * values**(-.5 if inverse else .5)) @ vectors.conj().T


def align(cross, reference_gram, variant_gram):
    whitened = gram_root(reference_gram, True) @ cross @ gram_root(variant_gram, True)
    u, s, vh = np.linalg.svd(whitened)
    rotation = u @ vh
    return rotation, {
        "singular_values": s.tolist(),
        "principal_angles_deg_indicator": np.rad2deg(np.arccos(np.clip(s, 0, 1))).tolist(),
        "max_singular_value_excess_over_one": float(max(0, max(s) - 1)),
        "polar_residual_norm": float(np.linalg.norm(whitened - rotation, 2)),
    }


def lead(generator, k0, length, carrier):
    return expm(1j * k0 * length * (generator - carrier * np.eye(len(generator))))


def projected_power(transfer, g_in, g_out):
    weighted = gram_root(g_out) @ transfer @ gram_root(g_in, True)
    sigma = float(np.linalg.norm(weighted, 2))
    columns = np.diag(transfer.conj().T @ g_out @ transfer).real / np.diag(g_in).real
    return sigma, columns.tolist()


def pair(name):
    descriptor = read(MATRICES / f"{name}.json")
    return descriptor, matrix(descriptor["forward_projection"]).conj()


def audit():
    config = read(MATRICES / "basis_and_phase.json")
    basis = config["basis_definition"]
    records = []
    for source in basis:
        for dest in basis:
            raw, t = pair(f"{source}_to_{dest}")
            reverse, swapped = pair(f"{dest}_to_{source}")
            gin = matrix(basis[source]["gram"]).conj()
            gout = matrix(basis[dest]["gram"]).conj()
            sigma, columns = projected_power(t, gin, gout)
            cross = matrix(raw["flux_cross_gram"]).conj()
            cross_swapped = matrix(reverse["flux_cross_gram"]).conj()
            records.append(dict(
                source=source, destination=dest, rows=t.shape[0], cols=t.shape[1],
                source_modes=raw["source_order"], destination_modes=raw["destination_order"],
                inherited_fundamental_grade=raw["fundamental_controls_grade"],
                source_fundamental_power_span_db=raw["fundamental_span_db"],
                sigma_max=sigma, known_column_power=columns,
                known_projection_residual_power=[1-p for p in columns],
                projected_contraction_within_1e_6=sigma <= 1.000001,
                cross_adjoint_max=maxabs(cross - cross_swapped.conj().T),
                metric_adjoint_max=maxabs(gout @ t - (gin @ swapped).conj().T),
                physical_reciprocity=None, reflection=None, radiation=None,
                bent_higher_amplitudes=None, full_power_closure=None,
            ))
    return records


VARIANTS = {
    "grid": ("S_grid", "P15_grid", "M15_grid"),
    "window": ("S_base", "P15_window", "M15_window"),
    "pml": ("S_base", "P15_pml", "M15_pml"),
    "archive": ("S_base", "P15_base", "M15_base"),
}
PORTS = ("S", "P15", "M15")


def fem_sources(variant):
    plan = read(D / "plan.json")
    indices = read(D / "tracked_mode_indices.json")
    names = dict(zip(PORTS, VARIANTS[variant]))
    settings = read(MATRICES / "basis_and_phase.json")["basis_definition"]
    base = {p:(Path(settings[p]["native_directory"]), tuple(indices[p + "_base"])) for p in PORTS}
    if variant == "archive":
        other = {p:(Path(plan["historical"][names[p]]), base[p][1]) for p in PORTS}
    else:
        jobs = {job["name"]: job for job in plan["jobs"]}
        other = {p:(base[p][0] if names[p] == p + "_base" else fem.native_attempt(jobs[names[p]]),
                    tuple(indices[names[p]])) for p in PORTS}
    allowed = (D / "native", fem.ORIGINAL)
    for folder, _ in (*base.values(), *other.values()):
        if folder is None or not any(folder.resolve().is_relative_to(a.resolve()) for a in allowed):
            raise ValueError("Unexpected FemSIM source location")
    return base, other


def fem_source_files(variant):
    base, other = fem_sources(variant)
    paths = set()
    for folder, indices in (*base.values(), *other.values()):
        paths.update(folder / n for n in ("design.ind", "out.nef"))
        paths.update(folder / f"out_{c}.m{i:02d}" for c in fem.COMPONENTS[:6] for i in indices)
    return paths


def whiten(field, product):
    return field @ gram_root(product(field, field), True)


def phase_delta(value, reference):
    return float(np.angle(value * np.conj(reference)))


def stable_entries(t, ref):
    mask = np.minimum(abs(t), abs(ref)) >= .01
    return {
        "phase_entries_ge_0p01": int(np.count_nonzero(mask)),
        "phase_max_abs_rad": maxabs(np.angle(t[mask] * ref[mask].conj())) if mask.any() else None,
        "complex_max_abs": maxabs(t - ref),
        "fund_power_diag_max_db": maxabs(20*np.log10(abs(np.diag(t[:2, :2])/np.diag(ref[:2, :2])))),
    }


def basis_variant(variant):
    base, other = fem_sources(variant)
    _, product = fem.bind("main")
    reference, candidate, controls = {}, {}, {}
    for port in PORTS:
        folder, modes = base[port]
        vf, vi = other[port]
        rb = fem.make_basis(folder, list(modes), port == "S", "main")
        raw = fem.field_on(vf, vi, "main")
        rf = rb["e"]
        blocks = (slice(0,2), slice(2,6)) if port == "S" else (slice(0,2),)
        ref_basis, aligned, metrics = [], [], []
        for block in blocks:
            ref = whiten(rf[...,block], product)
            var = whiten(raw[...,block], product)
            r, metric = align(product(ref, var), product(ref, ref), product(var, var))
            ref_basis.append(ref)
            aligned.append(var @ r.conj().T)
            metric.update(native_indices=list(vi[block]), reference_indices=list(modes[block]),
                          ref_from_variant=encode(r),
                          post_alignment_flux_cross=encode(product(ref, aligned[-1])))
            metrics.append(metric)
        reference[port] = np.concatenate(ref_basis, axis=-1)
        candidate[port] = np.concatenate(aligned, axis=-1)
        controls[port] = {
            "upstream_raw_source": str(vf),
            "reference_raw_source": str(folder),
            "basis_alignment": metrics,
            "deck_settings": fem.parse_settings(vf),
        }
    transfers = {}
    for src, dst in (("S","P15"),("P15","S"),("S","M15"),("M15","S"),("P15","M15"),("M15","P15")):
        ref = np.linalg.solve(product(reference[dst], reference[dst]), product(reference[dst], reference[src])).conj()
        new = np.linalg.solve(product(candidate[dst], candidate[dst]), product(candidate[dst], candidate[src])).conj()
        transfers[f"{src}_to_{dst}"] = {**stable_entries(new, ref), "aligned":encode(new),
                                        "reference":encode(ref)}
    return {"variant": variant, "basis": controls, "transfers": transfers}


K_GROUPS = ("pair417_pilot_fwd_m0", "pair417_base_fwd_m0", "pair417_fine_fwd_m0",
            "pair417_step_fwd_m0", "pair417_window_fwd_m0", "pair417_ports_fwd_m0",
            "pair417_base_rev_m0")
K_CASES = ("R0", "A", "B", "AB")


def k_folders():
    queue = read(K / "native_queue_summary.json")["native_cases"]
    for group in K_GROUPS:
        for kind in K_CASES:
            job = f"{group}_{kind}"
            folder = (K / queue[job]["path"]).resolve()
            if not folder.is_relative_to((K / "native").resolve()):
                raise ValueError(job)
            yield group, kind, folder


def k_source_files():
    return {folder / n for _, _, folder in k_folders()
            for n in ("case.json","result.json","out.fld","out.mon","basis0.dat","design.ind")}


def k_projection(folder):
    meta = read(folder / "case.json")
    result = read(folder / "result.json")
    for name in ("out.fld","out.mon"):
        if sha(folder / name) != result["checksums"][name]:
            raise ValueError(f"K source hash mismatch: {folder / name}")
    for name in ("basis0.dat","design.ind"):
        expected = meta["deck_sha256"] if name == "design.ind" else meta["basis_sha256"][name]
        if sha(folder / name) != expected:
            raise ValueError(f"K launch hash mismatch: {folder / name}")
    with (folder/"out.fld").open(encoding="ascii") as stream:
        next(stream)
        next(stream)
        _, _, _, z, fmt, *_ = next(stream).split()
    z = float(z)
    if fmt != "OUTPUT_AMP_PHASE_3D" or len(meta["main_pieces"]) != 1:
        raise ValueError("K extraction requires one arc and scalar amplitude/phase plane")
    a, b = meta["main_pieces"][0]["endpoints"]
    radius = meta["main_pieces"][0]["radius_um"]
    if maxabs(a) > 1e-8 or not 0 < z < radius:
        raise ValueError("K extraction requires launch-tangent axes")
    sign = np.sign(b[2])
    center = sign * z*z / (radius + np.sqrt(radius**2-z*z))
    slope = sign * z / np.sqrt(radius**2-z*z)
    (y, x), field = fem.read_field(folder/"out.fld")
    axes, template = fem.read_field(folder/"basis0.dat")
    interpolate = RegularGridInterpolator(axes, template)
    projections = {}
    for aperture in (12, 18):
        select_x, select_y = abs(x-center) <= aperture, abs(y) <= aperture
        x_local = x[select_x] - center
        yy, xx = np.meshgrid(y[select_y], x_local / np.sqrt(1+slope*slope), indexing="ij")
        shape = interpolate(np.stack((yy, xx), axis=-1))
        values = field[np.ix_(select_y, select_x)]
        for tilt_neff in (0, 1.5, -1.5, 1.50375):
            # Trial terminal template in solver's exported scalar phase gauge.
            mode = shape * np.exp(2j*np.pi*tilt_neff*slope*x_local[None,:]/meta["wavelength_um"])
            field_norm = np.sqrt((y[1]-y[0])*(x[1]-x[0]))
            projections[f"{aperture}um_{tilt_neff}"] = np.vdot(mode, values)*field_norm/np.linalg.norm(mode)
    return {
        "raw": projections, "geometry": [meta[k] for k in (
            "event_ids","main_pieces","traversal","window_z_um","launch_mode","launch_frame",
            "wavelength_um","version","n_core","n_clad","core_um","boundary","pml_um",
            "grid_um","step_um","window_x_um","window_y_um","inter_event_arclength_um")],
        "z_um":z,"arc_transverse_center_um":float(center),"slope":float(slope),
        "launch_basis_hash":meta["basis_sha256"]["basis0.dat"], "raw_folder":str(folder),
    }


def crossing():
    comparisons = {r["group"]: r for r in rows(K/"joint_comparison.csv")
                   if r["metric"] == "receiver_m0" and r["evaluation"] == "endpoint"}
    outputs = {}
    for group, kind, folder in k_folders():
        outputs.setdefault(group, {})[kind] = k_projection(folder)
    report = {}
    for name, cases in outputs.items():
        ref = cases["R0"]
        if any((v["z_um"], v["geometry"], v["launch_basis_hash"]) !=
               (ref["z_um"], ref["geometry"], ref["launch_basis_hash"]) for v in cases.values()):
            raise ValueError(f"K projected reference mismatch: {name}")
        reducers = {}
        for trial, c0 in ref["raw"].items():
            signed_ratios = {key: data["raw"][trial] / c0 for key, data in cases.items()}
            a, b, ab = (signed_ratios[kind] for kind in ("A","B","AB"))
            reducers[trial] = dict(
                coefficients={k:encode(c) for k,c in signed_ratios.items()},
                power_ratios={k:float(abs(c)**2) for k,c in signed_ratios.items()},
                phase_joint_rad=float(np.angle(ab)),
                phase_joint_minus_independent_rad=phase_delta(ab, a*b),
                joint_minus_independent_amplitude=encode(ab-a*b),
                joint_minus_independent_il_db=float(-20*np.log10(abs(ab/(a*b)))),
            )
        native = {k:float(comparisons[name][k]) for k in (
            "q_r0","q_a","q_b","q_joint","t_a","t_b","t_joint","t_independent","delta_il_db")}
        primary = reducers["18um_1.5"]
        report[name] = dict(path_and_solver=ref["geometry"], z_um=ref["z_um"], input_to_output_gauge="raw BeamPROP scalar endpoint divided by matched R0",
                            native_k_monitor=native, projections=reducers,
                            power_ratio_error_joint_db=float(10*np.log10(primary["power_ratios"]["AB"]/native["t_joint"])),
                            sources={k:{**{a:b for a,b in v.items() if a not in {"raw","geometry"}},
                                        "raw_l2_coefficients":{i:encode(c) for i,c in v["raw"].items()}} for k,v in cases.items()})
    primary = {k:v["projections"]["18um_1.5"] for k,v in report.items()}
    fwd, rev = (primary[f"pair417_base_{x}_m0"] for x in ("fwd","rev"))
    return {"cases":report,
            "forward_reverse_joint_relative_phase_delta_rad":phase_delta(matrix(fwd["coefficients"]["AB"]),matrix(rev["coefficients"]["AB"])),
            "physical_reciprocity":None,
            "scope":"Same-launch scalar receiver m0, relative same-direction matched reference, no absolute flux or phase bridge to FemSIM/FullWAVE."}


def source_power(h, covariance):
    covariance = np.asarray(covariance, dtype=complex)
    if maxabs(covariance - covariance.conj().T) > 1e-12 or min(np.linalg.eigvalsh(covariance)) < -1e-12:
        raise ValueError("Source covariance must be Hermitian positive semidefinite")
    return float((h @ covariance @ h.conj()).real)


def local_cases():
    phase = read(MATRICES/"basis_and_phase.json")
    n = matrix(phase["basis_definition"]["S"]["neff"]).conj().real
    gram = matrix(phase["basis_definition"]["S"]["gram"]).conj()
    k0, carrier = phase["k0_in_um_inv"], phase["cladding_carrier_neff"]
    _, t1 = pair("P15_to_S")
    _, t2 = pair("S_to_M15")
    length, shift_in, shift_out = 195., 31.5, 13.75
    p = lead(n,k0,length,carrier)
    mi, mo = [matrix(phase["basis_definition"][port]["neff"]).conj().real for port in ("P15","M15")]
    din, dout = lead(mi,k0,shift_in,carrier), lead(mo,k0,shift_out,carrier)
    mid = lead(n,k0,37.,carrier)
    t = t2 @ p @ t1
    moved_input, moved_output = mid @ t1 @ din, dout @ t2 @ mid
    moved = moved_output @ lead(n,k0,length-74.,carrier) @ moved_input
    restored = np.linalg.solve(dout,moved) @ np.linalg.inv(din)
    r = np.eye(6,dtype=complex)
    r[np.ix_([2,5],[2,5])] = np.array([[1,1j],[1j,1]]) / np.sqrt(2)
    r = r[:,[1,0,3,2,5,4]] @ np.diag(np.exp(1j*np.arange(6)*.17))
    g2 = r.conj().T @ gram @ r
    tf = (t2 @ r) @ (r.conj().T @ p @ r) @ (r.conj().T @ t1)
    right = t1[:,0]
    x_mix = np.array([[1,1j],[1j,1]]) / np.sqrt(2)
    found, alignment = align(x_mix, np.eye(2), np.eye(2))
    full_s = np.array([[1j,1],[1,1j]]) / np.sqrt(2)
    d = np.diag(np.exp(1j*np.array([.47,-.32])))
    full_shift = d @ full_s @ d
    rec_gauge = x_mix.T @ full_shift @ x_mix

    # Two-path truncation of actual D projections. The untruncated vector model is retained separately.
    a, b = (t2[0,j] * p[j,j] * t1[j,0] for j in (0,2))
    h = np.array([a,b])
    mean = abs(a)**2 + abs(b)**2
    interference = 2*abs(a*b)
    phi = 2*np.pi*np.arange(16384)/16384
    sample = abs(a + b*np.exp(1j*phi))**2
    expected = mean - interference*np.cos(np.pi*np.array([.05,.5,.95]))
    rng = np.random.default_rng(1701)
    random_sample = abs(a + b*np.exp(2j*np.pi*rng.random(100000)))**2
    correlated = np.ones((2,2))
    partial_corr = np.array([[1, .3*np.exp(.4j)],[.3*np.exp(-.4j),1]])
    with_extra_source = np.array([a+b, b*np.exp(.7j)])
    e_fem = rows(E/"vector_straight_beat.csv")
    delta = k0*(n[2,2]-n[0,0])
    e_bpm = rows(E/"native_straight_mixed_beat.csv")
    beat = -2*np.pi/delta
    mixed = [float(x["beat_um"]) for x in e_bpm]
    mixed_slope = [float(x["phase_slope_rad_um"]) for x in e_bpm]
    verify = {
        "outward_reference_plane_and_internal_transport": maxabs(t-restored) < 1e-12,
        "near_degenerate_complex_polar_alignment": maxabs(found-x_mix) < 1e-12,
        "rotated_non_diagonal_propagation_covariance": maxabs(tf-t) < 1e-12,
        "rotated_flux_invariance": abs(np.vdot(right,gram @ right)-np.vdot(r.conj().T@right,g2@r.conj().T@right)) < 1e-12,
        "unitary_reciprocal_fixture_after_deembedding": maxabs(rec_gauge-rec_gauge.T) < 1e-12 and maxabs(rec_gauge.conj().T @ rec_gauge-np.eye(2)) < 1e-12,
        "d_beat_recomputed_from_transformed_operator":abs(beat-float(e_fem[2]["beat_from_Fx_um"])) < 1e-6,
        "signed_relative_straight_phase":abs(phase_delta(p[2,2],p[0,0])-delta*length) < 1e-12,
        "two_path_uniform_phase_mean":abs(np.mean(sample)-mean) < 1e-12,
        "two_path_uniform_phase_variance":abs(np.var(sample)-2*abs(a*b)**2) < 1e-12,
        "two_path_uniform_phase_quantiles":maxabs(np.quantile(sample,[.05,.5,.95])-expected) < 1e-6,
        "source_diagonal_is_incoherent_power":abs(source_power(h,np.eye(2))-mean) < 1e-12,
        "same_source_path_power":abs(source_power(h,correlated)-abs(a+b)**2) < 1e-12,
        "independent_sources_keep_intrasource_interference":abs(source_power(with_extra_source,np.eye(2))-(abs(a+b)**2+abs(b)**2)) < 1e-12,
    }
    try:
        source_power(h,np.array([[1,2],[2,1]]))
    except ValueError:
        verify["non_psd_covariance_rejected"] = True
    else:
        verify["non_psd_covariance_rejected"] = False
    beats = {"D_Fx_H1_um":float(beat),"E_BeamPROP_base_fine_um":mixed,
             "E_BeamPROP_base_fine_relative_slope_rad_um":mixed_slope,
             "D_generator_relative_slope_rad_um":float(delta),
             "phase_drift_vs_E_rad_at_195um":[float(length*(s-delta)) for s in mixed_slope],
             "same_mode_absolute_phase_rad_per_um":float(k0*n[0,0]),
             "length_for_0p1_rad_absolute_um":float(.1/(k0*n[0,0]))}
    return {
        "tests":{k:bool(v) for k,v in verify.items()},"beat":beats,
        "reference_plane": {"internal_move_um_each":37.,"external_offsets_um":[shift_in,shift_out],
                            "full_block_recovery_max_abs":maxabs(t-restored),"rotated_cascade_max_abs":maxabs(tf-t),
                            "rotated_propagation_offdiagonal_max":maxabs(r.conj().T@p@r-np.diag(np.diag(r.conj().T@p@r))),
                            "fixture_alignment":alignment},
        "two_path": {"sequence":"P15 -> S(195 um) -> M15", "launch":"F_x", "receive":"F_x",
                     "paths":["straight F_x","straight H_1"],"a":encode(a),"b":encode(b),
                     "retained_six_amplitude":encode(t[0,0]),"two_path_amplitude":encode(a+b),
                     "omitted_retained_paths_amplitude":encode(t[0,0]-a-b),
                     "phase_rms_model":"uniform phase, separate from fixed phase local fixture",
                     "same_source_fixed_power":float(abs(a+b)**2),"independent_paths_power":float(mean),
                     "aligned_power":float(mean+interference),"antialigned_power":float(mean-interference),
                     "uniform_variance":float(2*abs(a*b)**2),"uniform_quantiles_05_50_95":expected.tolist(),
                     "rng_1701_samples":len(random_sample),"rng_mean_power":float(np.mean(random_sample)),
                     "rng_variance":float(np.var(random_sample)),
                     "partially_correlated_source_power":source_power(h,partial_corr),
                     "two_independent_sources_with_first_two_paths":source_power(with_extra_source,np.eye(2))},
    }


def timed_variant(variant):
    began = time.perf_counter()
    answer = basis_variant(variant)
    answer["worker_seconds"] = time.perf_counter()-began
    return answer
