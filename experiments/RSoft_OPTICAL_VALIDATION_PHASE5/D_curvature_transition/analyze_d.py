"""Reduce signed-curvature FemSIM fields and export forward modal overlaps."""
import argparse
import csv
from functools import lru_cache
import hashlib
import itertools
import math
from pathlib import Path

import numpy as np
from scipy.integrate import simpson
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import linear_sum_assignment

from scheduler_d import (ROOT, PHASE, ORIGINAL, VERSION, read_json, save, sha, native_attempt,
                         historical, COMPONENTS, checkpoint)

OUT = ROOT / "modal_transition_matrices"
GEOMETRY = PHASE / "C_planar_composite_arc" / "planar_structure_geometry.json"
AUDIT = PHASE / "00_audit" / "REAL_GEOMETRY_REQUIREMENTS.csv"
PORTS = ("S", "P15", "M15", "P20", "M20", "P45", "M45")
ALL_PORTS = PORTS + ("P25", "P50", "M50")
FUND = ("F_x", "F_y")
HIGHER = ("H_1", "H_2", "H_3", "H_4")
MIRROR_X = np.array([-1, 1, 1, 1, -1, -1])
MIRROR_Y = np.array([1, -1, 1, -1, 1, -1])
METRIC = "Hermitian symmetrized longitudinal Poynting flux, anti-linear in test mode"


def csv_file(path, rows):
    if not rows:
        return
    fields = list(dict.fromkeys(k for row in rows for k in row))
    tmp = path.with_suffix(".csv.tmp")
    with tmp.open("w", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def arr(value):
    return {"real": np.asarray(value).real.tolist(), "imag": np.asarray(value).imag.tolist()}


def read_field(file):
    with file.open("r", encoding="ascii") as handle:
        next(handle)
        next(handle)
        x = next(handle).split()
        y = next(handle).split()
        nx, ny = int(x[0]), int(y[0])
        values = np.loadtxt(handle).reshape(nx, ny, -1).transpose(1, 0, 2)
    axes = (np.linspace(float(y[1]), float(y[2]), ny),
            np.linspace(float(x[1]), float(x[2]), nx))
    if "REAL_IMAG" in x[4]:
        field = values[..., 0] + 1j * values[..., 1]
    elif "AMP_PHASE" in x[4]:
        field = values[..., 0] * np.exp(1j * np.deg2rad(values[..., 1]))
    elif "OUTPUT_IMAG" in x[4]:
        field = 1j * values[..., 0]
    elif "OUTPUT_REAL" in x[4]:
        field = values[..., 0].astype(complex)
    else:
        raise ValueError(f"Unexpected field encoding: {file} {x[4]}")
    return axes, field


def parse_settings(folder):
    settings = {}
    with (folder / "design.ind").open(encoding="ascii") as stream:
        for line in stream:
            if line.startswith("segment"):
                break
            if "=" in line:
                k, v = line.strip().split("=", 1)
                settings[k.strip()] = v.strip()
    return settings


def data(folder, index):
    components = []
    axes = None
    for component in COMPONENTS:
        current, field = read_field(folder / f"out_{component}.m{index:02d}")
        if axes is not None and not all(np.array_equal(a, b) for a, b in zip(axes, current)):
            raise ValueError(f"Mismatched component raster in {folder}")
        axes = current
        components.append(field)
    return axes, np.stack(components)


def weights(axis, method="trap"):
    if method == "simpson":
        return simpson(np.eye(len(axis)), x=axis, axis=-1)
    result = np.gradient(axis)
    result[[0, -1]] *= .5
    return result


def flux(field):
    return .5 * (field[0] * field[4].conj() - field[1] * field[3].conj()).real


def properties(label, folder, role):
    settings = parse_settings(folder)
    radius = float(settings.get("simulated_bend_radius", 0))/1000
    output = []
    eigenpairs = np.loadtxt(folder / "out.nef", ndmin=2)
    for number, real, imag in eigenpairs:
        index = int(number)
        (y, x), field = data(folder, index)
        density = flux(field)
        w = weights(y)[:, None] * weights(x)[None, :]
        power = (density * w).sum()
        if power > 0:
            fraction = lambda a: np.clip((3.5 + (a[1]-a[0])/2 - abs(a)) / (a[1]-a[0]), 0, 1)
            core = (density * w * fraction(y)[:, None] * fraction(x)[None, :]).sum() / power
            xbar = (density * w * x[None, :]).sum() / power
            ybar = (density * w * y[:, None]).sum() / power
            var_x = (density * w * (x[None, :] - xbar)**2).sum() / power
            var_y = (density * w * (y[:, None] - ybar)**2).sum() / power
            d4x = 4*math.sqrt(var_x) if var_x >= 0 else None
            d4y = 4*math.sqrt(var_y) if var_y >= 0 else None
            backward_fraction = (np.maximum(-density, 0) * w).sum() / power
        else:
            core = xbar = ybar = d4x = d4y = backward_fraction = None
        native = field[6].real
        fit = np.linalg.norm((2*density-native).ravel()) / max(np.linalg.norm(native.ravel()), 1e-99)
        if role == "higher_search":
            state = "unqualified_bend_higher_search"
        elif core is not None and core > .7 and fit < 1e-4 and real > 1.501:
            state = "retained_fundamental_pair"
        elif radius == 0 and real > 1.5 and index in range(2, 6):
            state = "retained_straight_higher"
        else:
            state = "solver_candidate_excluded"
        output.append(dict(job=label, source_kind=role, source=str(folder),
                           input_sha256=sha(folder/"design.ind"), neff_sha256=sha(folder/"out.nef"),
                           solver=VERSION, wavelength_um=1.31, core_width_um=7, core_height_um=7,
                           core_index=1.5065, cladding_index=1.5, material_alpha_in_solve=0,
                           radius_signed_mm=radius, kappa_signed_mm_inv=1/radius if radius else 0,
                           mesh_um=settings["grid_size"], window_half_x_um=float(x[-1]),
                           window_half_y_um=float(y[-1]), pml_um=settings.get("pml_width_x", 0),
                           outer_bc=settings["bc_type"], seeding_neff=settings.get("fem_neff", ""),
                           native_mode=index, neff_real=real, neff_imag_raw=imag,
                           imag_abs_equivalent_db_cm=abs(imag)*40*math.pi*10000/(math.log(10)*1.31),
                           signed_flux_native_units=power, native_sz_check_rel_l2=fit,
                           core_power_fraction=core, centroid_x_um=xbar, centroid_y_um=ybar,
                           mfd_x_d4sigma_um=d4x, mfd_y_d4sigma_um=d4y,
                           negative_local_flux_over_net=backward_fraction, use=state,
                           evidence="B" if state.startswith("retained") else "D"))
    return output


def grid(variant):
    if variant == "main":
        axis = np.linspace(-24, 24, 241)
    elif variant == "crop":
        axis = np.linspace(-20, 20, 201)
    elif variant == "recalc":
        axis = np.linspace(-23, 23, 185)
    elif variant == "common18":
        axis = np.linspace(-18, 18, 181)
    else:
        raise ValueError(variant)
    return axis


def field_on(folder, indices, variant):
    axis = grid(variant)
    yy, xx = np.meshgrid(axis, axis, indexing="ij")
    points = np.stack((yy, xx), axis=-1)
    interp = "cubic" if variant == "recalc" else "linear"
    vectors = []
    for i in indices:
        components = []
        for comp in COMPONENTS[:6]:
            axes, field = read_field(folder / f"out_{comp}.m{i:02d}")
            if interp == "cubic":
                # Cubic spline with a direct separable tensor implementation.
                from scipy.interpolate import CubicSpline
                fy = CubicSpline(axes[0], field, axis=0, extrapolate=False)(axis)
                value = CubicSpline(axes[1], fy, axis=1, extrapolate=False)(axis)
            else:
                value = RegularGridInterpolator(axes, field, bounds_error=False,
                                                fill_value=0)(points)
            if not np.isfinite(value).all():
                raise ValueError(f"Integration aperture exceeds FemSIM raster for {folder}")
            components.append(value)
        vectors.append(np.stack(components))
    return np.stack(vectors, axis=-1)


def cross(test, trial, w):
    def component(field, index):
        return field[index].reshape(-1, field.shape[-1])

    ex, ey, hx, hy = [component(test, i).conj().T for i in (0, 1, 3, 4)]
    fx, fy, gx, gy = [component(trial, i)*w.ravel()[:, None] for i in (0, 1, 3, 4)]
    return (ex@gy - ey@gx + hy@fx - hx@fy)/4


def cross_direct(test, trial, axis):
    # Independent component contraction and nested Simpson quadrature.
    out = np.empty((test.shape[-1], trial.shape[-1]), complex)
    for i in range(test.shape[-1]):
        for j in range(trial.shape[-1]):
            a, b = test[..., i], trial[..., j]
            left = np.cross(np.moveaxis(a[:3].conj(), 0, -1), np.moveaxis(b[3:], 0, -1))
            right = np.cross(np.moveaxis(b[:3], 0, -1), np.moveaxis(a[3:].conj(), 0, -1))
            out[i, j] = simpson(simpson((left[..., 2]+right[..., 2])/4, x=axis, axis=1),
                                x=axis)
    return out


def bind(variant):
    a = grid(variant)
    w1 = weights(a, "simpson" if variant == "recalc" else "trap")
    w2 = w1[:, None] * w1[None, :]
    return w2, (lambda u, v: cross_direct(u, v, a)) if variant == "recalc" else (
        lambda u, v: cross(u, v, w2))


def gaussian_templates(variant):
    a = grid(variant)
    yy, xx = np.meshgrid(a, a, indexing="ij")
    g = np.exp(-(xx**2 + yy**2)/18)
    fund = np.stack([g, g], axis=-1)
    higher = np.stack([xx*g, xx*g, yy*g, yy*g], axis=-1)
    return fund, higher


def phase_anchors(v, template, comp, w):
    probes = np.stack([np.einsum("ij,ijk->k", w*template[..., j], v[c])
                       for j, c in enumerate(comp)])
    return probes


def inverse_sqrt(gram):
    eigenvalues, eigenvectors = np.linalg.eigh(gram)
    if min(eigenvalues) <= .01:
        raise ValueError(f"Non-independent basis {eigenvalues}")
    return (eigenvectors * (1/np.sqrt(eigenvalues))) @ eigenvectors.conj().T


def make_basis(folder, indices, is_straight, variant, higher_ref=None):
    w, product = bind(variant)
    eigenpairs = np.loadtxt(folder/"out.nef", ndmin=2)
    all_vectors = field_on(folder, indices, variant)
    raw_gram = product(all_vectors, all_vectors)
    if np.min(np.diag(raw_gram).real) <= 0:
        raise ValueError(f"Non-forward mode in {folder}")
    diag = 1/np.sqrt(np.diag(raw_gram).real)
    all_vectors *= diag
    transform = np.diag(diag).astype(complex)
    vectors = all_vectors[..., :2]
    q = inverse_sqrt(product(vectors, vectors))
    vectors = vectors @ q
    gauss, odd = gaussian_templates(variant)
    # Polar decomposition aligns the two-dimensional subspace to x and y
    # electric probes without depending on FemSIM's native eigenmode ordering.
    probes = phase_anchors(vectors, gauss, (0, 1), w)
    u, sv, vh = np.linalg.svd(probes)
    rotation = vh.conj().T @ u.conj().T
    transform[:2, :2] = transform[:2, :2] @ q @ rotation
    all_vectors[..., :2] = vectors @ rotation
    tracking = []
    if is_straight:
        vectors = all_vectors[..., 2:]
        if higher_ref is None:
            probes = phase_anchors(vectors, odd, (0, 1, 0, 1), w)
            order = np.arange(4)
            phase = probes[np.argmax(abs(probes), axis=0), order]
        else:
            links = product(higher_ref, vectors)
            _, order = linear_sum_assignment(-abs(links))
            phase = links[np.arange(4), order]
            tracking = abs(phase).tolist()
        rotation = np.eye(4)[:, order] * np.exp(-1j*np.angle(phase))
        transform[2:, 2:] = transform[2:, 2:] @ rotation
        all_vectors[..., 2:] = vectors @ rotation
    eigenvalues = eigenpairs[indices, 1] + 1j*eigenpairs[indices, 2]
    generator = np.linalg.solve(transform, np.diag(eigenvalues) @ transform)
    gram = product(all_vectors, all_vectors)
    reflected_y = all_vectors[:, ::-1] * MIRROR_Y[:, None, None, None]
    parity = product(all_vectors, reflected_y)
    return dict(e=all_vectors, gram=gram, transform=transform, neff=generator, parity=parity,
                raw_gram=raw_gram, eigenvalues=eigenvalues, tracking=tracking,
                probe_singular_values=sv, modes=FUND+HIGHER if is_straight else FUND,
                directory=folder, indices=indices)


def project(dst, src, variant):
    _, product = bind(variant)
    moment = product(dst["e"], src["e"])
    return np.linalg.solve(dst["gram"], moment), moment


def descriptor(basis):
    return {**{key: arr(basis[key]) for key in ("neff", "gram", "raw_gram", "parity", "transform")},
            "native_mode_order": basis["indices"],
            "native_neff": arr(basis["eigenvalues"]), "canonical_order": list(basis["modes"]),
            "probe_singular_values": basis["probe_singular_values"].tolist(),
            "higher_tracking_abs": basis["tracking"], "native_directory": str(basis["directory"])}


def statistics(t):
    pf = np.sum(abs(t[:2, :2])**2, axis=0)
    return dict(fund_mean=float(np.mean(pf)), fund_db=float(-10*np.log10(np.mean(pf))),
                fund_x=float(pf[0]), fund_y=float(pf[1]),
                cross_pol_max=float(max(abs(t[0, 1])**2, abs(t[1, 0])**2)),
                fund_to_straight_higher=float(np.sum(abs(t[2:, :2])**2)/2) if t.shape[0] > 2 else None,
                max_retained_column_sum=float(np.max(np.sum(abs(t)**2, axis=0))))


def geometry():
    samples = {i["id"]: i for i in read_json(GEOMETRY)["samples"]}
    evidence = {}
    for identity in ("G4_r2_2p1_2p2", "G4_r156_0p1_0p4"):
        sample = samples[identity]
        evidence[identity] = {k: sample[k] for k in ("route_id", "scheme", "pieces")}
    arcs = {}
    unequal = {}
    with AUDIT.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            if row["record_type"] == "arc" and row["radius_mm"] and row["scheme"] == "variable_radius":
                key = f'{float(row["radius_mm"]):g}'
                rec = arcs.setdefault(key, {"positive": 0, "negative": 0, "examples": []})
                sign = "positive" if float(row["signed_angle_deg"]) > 0 else "negative"
                rec[sign] += 1
                if len(rec["examples"]) < 2:
                    rec["examples"].append({k: row[k] for k in ("route_a", "segment_a", "signed_angle_deg", "source")})
            if row["record_type"] == "compound_arc" and row["members"]:
                members = read_member(row["members"])
                if members and len(set(members)) > 1:
                    k = row["scheme"]
                    unequal[k] = unequal.get(k, 0) + 1
    return {"actual_G4_samples": evidence, "variable_radius_arcs": arcs,
            "unequal_compound_entries_by_scheme": unequal, "source_sha256": sha(GEOMETRY),
            "audit_sha256": sha(AUDIT),
            "same_plane_pairs": "G4 R15 sign switches extracted, unequal joins are research controls"}


def read_member(content):
    import json

    values = json.loads(content)
    return [float(v[1]) for v in values] if isinstance(values, list) else []


def category(source, target):
    if source == target:
        return "self_control"
    if source == "S":
        return "straight_to_arc"
    if target == "S":
        return "arc_to_straight"
    sr, tr = int(source[1:]), int(target[1:])
    if sr == tr:
        return "positive_to_negative" if source.startswith("P") else "negative_to_positive"
    return ("same_sign" if source[0] == target[0] else "opposite_sign") + (
        "_small_to_large" if sr < tr else "_large_to_small")


def higher_search(available):
    results = []
    variant = "main"
    w, _ = bind(variant)
    for side, radius in (("P", 15), ("M", 15), ("P", 20), ("P", 45)):
        stem = f"{side}{radius}_higher"
        tags = [tag for tag in available if tag.startswith(stem+"_")]
        selected = {tag: available[tag] for tag in tags if tag in available}
        if len(selected) < 2:
            continue
        vectors = {}
        for tag, folder in selected.items():
            values = np.loadtxt(folder/"out.nef")
            fields = field_on(folder, list(range(len(values))), variant)
            # Positive electric norm here measures pattern identity even for
            # box-sensitive states. It is not modal power or scattering.
            e = fields[:3] * np.sqrt(w)[None, ..., None]
            e = e.reshape(-1, len(values))
            vectors[tag] = e / np.linalg.norm(e, axis=0), values
        for a, b in itertools.combinations(selected, 2):
            ea, na = vectors[a]
            eb, nb = vectors[b]
            overlaps = abs(ea.conj().T @ eb)
            for i, row in enumerate(overlaps):
                j = int(np.argmax(row))
                results.append(dict(radius_signed_mm=radius if side == "P" else -radius,
                                    case_from=a, case_to=b, mode_from=i, mode_to=j,
                                    shape_similarity=float(row[j]),
                                    real_neff_delta=nb[j, 1]-na[i, 1],
                                    imag_neff_delta=nb[j, 2]-na[i, 2],
                                    mutual_nearest=bool(i == np.argmax(overlaps[:, j])),
                                    usage="electric-field shape tracking only"))
    csv_file(ROOT/"bend_higher_search_comparison.csv", results)
    return results


def run(finalize):
    plan = read_json(ROOT/"plan.json")
    refs = {tag: Path(path) for tag, path in plan["historical"].items()}
    historical_extra = {"P25_arc_p26": "03_bending_loss/r25_g0.5_p26.0",
                        "P25_base": "03_bending_loss/r25_g0.5_p30.0",
                        "P50_arc_p26": "03_bending_loss/r50_g0.5_p26.0",
                        "P50_base": "03_bending_loss/r50_g0.5_p30.0"}
    for tag, case in historical_extra.items():
        try:
            refs[tag] = historical(case, plan["solver_sha256"])
        except RuntimeError as error:
            print(error, flush=True)
    done = {job["name"]: attempt for job in plan["jobs"] if (attempt := native_attempt(job))}
    available = {**refs, **done}
    OUT.mkdir(exist_ok=True)
    provenance = geometry()
    save(ROOT/"geometry_provenance.json", provenance)
    rows = []
    property_cache = ROOT / "mode_property_cache"
    property_cache.mkdir(exist_ok=True)

    def collect(tag, folder, kind):
        # Cache only successful reductions, keyed by their source and analysis code.
        name = hashlib.sha256((str(folder)+sha(folder/"out.nef")+sha(Path(__file__))+tag+kind).encode()).hexdigest()
        path = property_cache/f"{name[:20]}.json"
        values = read_json(path) if path.exists() else properties(tag, folder, kind)
        if not path.exists():
            save(path, values)
        rows.extend(values)

    for tag, folder in refs.items():
        archive_hashes = read_json(folder.parent/"success.json")["output_sha256"]
        if any(not (folder / f).is_file() or sha(folder / f) != h for f, h in archive_hashes.items()):
            raise ValueError(f"Historical source changed: {tag}")
        role = "higher_search" if "_higher_" in tag else "historical"
        collect(tag+"_archive" if tag in done else tag, folder, role)
    for tag, folder in done.items():
        collect(tag, folder, "higher_search" if "_higher_" in tag else (
            "native_independent_replication" if tag in refs else "native_new"))
    csv_file(ROOT/"curvature_mode_properties.csv", rows)
    if finalize and len(done) != len(plan["jobs"]):
        print(f"Native output coverage {len(done)}/{len(plan['jobs'])}", flush=True)
    higher = higher_search(available)
    selections = {}
    for tag, folder in available.items():
        if "_higher_" in tag:
            continue
        records = [r for r in rows if r["source"] == str(folder)]
        fund = [r["native_mode"] for r in records if r["use"] == "retained_fundamental_pair"]
        odd = [r["native_mode"] for r in records if r["use"] == "retained_straight_higher"]
        if len(fund) == 2 and (not tag.startswith("S_") or len(odd) == 4):
            selections[tag] = fund+odd
    available = {tag: folder for tag, folder in available.items() if tag in selections}
    save(ROOT/"tracked_mode_indices.json", selections)
    represented = [p for p in ALL_PORTS if p+"_base" in available]
    if "S" not in represented:
        raise RuntimeError("Missing straight-waveguide reference")
    @lru_cache(maxsize=15)
    def basis(tag, variant):
        is_straight = tag.startswith("S_")
        ref = basis("S_base", variant)["e"][..., 2:] if is_straight and tag != "S_base" else None
        return make_basis(available[tag], selections[tag], is_straight, variant, ref)

    baseline = {p: basis(p+"_base", "main") for p in represented}
    independent = {p: basis(p+"_base", "recalc") for p in represented}
    cropped = {p: basis(p+"_base", "crop") for p in represented}
    basis_data = {p: descriptor(b) for p, b in baseline.items()}
    replicate = {}
    for port in ("S", "P15", "M15"):
        name = port+"_base"
        if name not in done:
            continue
        arch_indices = [v["native_mode"] for v in rows if v["source"] == str(refs[name]) and v["use"].startswith("retained")]
        archive = make_basis(refs[name], arch_indices, port == "S", "main",
                             baseline[port]["e"][..., 2:] if port == "S" else None)
        current = baseline[port]
        t, _ = project(current, archive, "main")
        replicate[port] = dict(archive=str(refs[name]), fresh=str(done[name]),
                               baseline_cross_amp_max_error=float(np.max(abs(t-np.eye(len(t))))),
                               fundamental_complex_max_error=float(np.max(abs(t[:2,:2]-np.eye(2)))),
                               higher_subspace_singular_values=np.linalg.svd(t[2:,2:], compute_uv=False).tolist(),
                               max_abs_real_neff_delta=float(np.max(abs(current["eigenvalues"].real-archive["eigenvalues"].real))),
                               max_abs_imag_neff_delta=float(np.max(abs(current["eigenvalues"].imag-archive["eigenvalues"].imag))),
                               raw_neff_hash_equal=sha(refs[name]/"out.nef")==sha(done[name]/"out.nef"))

    mirror = {}
    for r in (15, 20, 45, 50):
        a, b = f"P{r}", f"M{r}"
        if a not in baseline or b not in baseline:
            continue
        pos, neg = baseline[a], baseline[b]
        mirrored = pos["e"][:, :, ::-1] * MIRROR_X[:, None, None, None]
        t, _ = project(neg, {"e": mirrored}, "main")
        mirror[str(r)] = {"overlap": arr(t), "expected": [[-1, 0], [0, 1]],
                          "max_complex_error": float(np.max(abs(t-np.diag([-1, 1])))),
                          "neff_matrix_max_real_delta": float(np.max(abs(pos["neff"].real-neg["neff"].real)))}

    derived, conv, reference_checks = [], [], {}
    for source, target in itertools.product(represented, repeat=2):
        p, q = baseline[source], baseline[target]
        t, c = project(q, p, "main")
        stats = statistics(t)
        stats["max_retained_flux_quadratic"] = float(np.max(np.diag(t.conj().T @ q["gram"] @ t).real))
        if t.shape[0] > 2:
            h = t[2:,:2]
            stats["fund_to_straight_higher_flux"] = float(np.trace(h.conj().T @ q["gram"][2:,2:] @ h).real/2)
        amounts = {"base": stats["fund_db"]}
        base_values, fund_changes = {}, {}
        for variant, sets in (("recalc", independent), ("crop", cropped)):
            alternate, _ = project(sets[target], sets[source], variant)
            amounts[variant] = statistics(alternate)["fund_db"]
            base_values[variant] = float(np.max(abs(alternate-t)))
            fund_changes[variant] = float(np.max(abs(alternate[:2,:2]-t[:2,:2])))
        for variant in ("grid", "window", "pml", "arc_p26"):
            endpoints = [(i,x) for i,x in enumerate((source,target)) if x+"_"+variant in available]
            for changes in itertools.chain.from_iterable(itertools.combinations(endpoints, n)
                                                        for n in range(1, len(endpoints)+1)):
                indices = {i for i,_ in changes}
                labels = [x + ("_"+variant if i in indices else "_base")
                          for i,x in enumerate((source, target))]
                alt, _ = project(basis(labels[1], "main"), basis(labels[0], "main"), "main")
                suffix = variant + ":" + ",".join(("in=" if i == 0 else "out=")+x for i,x in changes)
                amounts[suffix] = statistics(alt)["fund_db"]
                base_values[suffix] = float(np.max(abs(alt-t)))
                fund_changes[suffix] = float(np.max(abs(alt[:2,:2]-t[:2,:2])))
        if source == "S" or target == "S":
            main_small, _ = project(basis(target+"_base", "common18"),
                                    basis(source+"_base", "common18"), "common18")
            for suffix in ("S_window_history", "S_coarse_history"):
                if suffix in available:
                    alt, _ = project(basis(suffix if target == "S" else target+"_base", "common18"),
                                     basis(suffix if source == "S" else source+"_base", "common18"),
                                     "common18")
                    amounts["straight_"+suffix] = stats["fund_db"] + (
                        statistics(alt)["fund_db"]-statistics(main_small)["fund_db"])
        span = max(amounts.values())-min(amounts.values())
        full_controls = all(x == "S" or all(x+"_"+variant in done and x+"_"+variant in available for variant in ("grid", "window", "pml"))
                            for x in (source, target))
        if "S" in (source, target) and not all(v in available for v in ("S_grid", "S_window_history")):
            full_controls = False
        physics_source = ("actual_join_type_variable_radius" if {source,target} in
                          ({"P20","M20"}, {"P50","M50"}) and (source,target) != ("M50","P50") else
                          "research_reverse_of_real_type" if (source,target) == ("M50","P50") else
                          "actual_join_type_G4" if {source, target} == {"P15", "M15"} else
                          "actual_radius_classes_G4" if "S" in (source, target) and
                          ("P15" in (source, target) or "M15" in (source, target)) else
                          "actual_radius_magnitude_only" if "S" in (source, target) and
                          any(port in (source, target) for port in ("P20","M20","P25","P50","M50")) else
                          "research_control" if source != target else "identity_control")
        quality = "B" if full_controls and span <= .002 and (
            stats["fund_db"] > 3*span or source == target) else "D"
        mode_amp = t[:2, :2]
        if source == target:
            reference_checks[source] = float(np.max(abs(t-np.eye(len(t)))))
        file = f"{source}_to_{target}.json"
        save(OUT/file, {"from": source, "to": target, "category": category(source,target),
                        "geometry_use": physics_source, "matrix_semantics": METRIC,
                        "units": "dimensionless modal amplitude",
                        "reference_plane": "s = 0 at common normal interface, core centers aligned",
                        "destination_order": q["modes"], "source_order": p["modes"],
                        "forward_projection": arr(t), "flux_cross_gram": arr(c),
                        "fundamental_block": arr(mode_amp),
                        "fundamental_controls_grade": quality, "fundamental_span_db": span,
                        "reflection": None, "radiation": None,
                        "bent_higher_states": None})
        derived.append(dict(input_port=source, output_port=target, pair_class=category(source,target),
                            geometry_use=physics_source,
                            input_kappa_mm_inv=(1 if source[0]=="P" else -1)/int(source[1:]) if source!="S" else 0,
                            output_kappa_mm_inv=(1 if target[0]=="P" else -1)/int(target[1:]) if target!="S" else 0,
                            **stats, fundamental_range_db=span,
                            max_complex_error_vs_controls=max(base_values.values(), default=0),
                            max_fund_complex_error_vs_controls=max(fund_changes.values(), default=0),
                            full_fundamental_controls=full_controls, evidence=quality,
                            matrix=file, verified_reflection=None, verified_radiation=None))
        conv.extend(dict(input_port=source, output_port=target, control=k, mean_fundamental_mismatch_db=v,
                         max_complex_element_change=base_values.get(k),
                         max_fund_complex_element_change=fund_changes.get(k)) for k, v in sorted(amounts.items()))

    csv_file(ROOT/"curvature_transition_overlap.csv", derived)
    csv_file(ROOT/"curvature_convergence.csv", conv)
    save(OUT/"basis_and_phase.json", {
        "reference_plane": "common core-centered normal plane, no lead phase included",
        "frame": "outward-side x for positive CCW sweep; y downward relative to the route height; s forward; x cross y = s",
        "positive_curvature": "FemSIM positive simulated_bend_radius maps to positive signed planar sweep; direct native centroid is +x",
        "mirror": "x flip with E polar and H axial; fundamental phase parity diag(-1,+1)",
        "native_field_gauge": "per-file from FemSIM; matrices encode exact coordinate conversion to the canonical gauge",
        "fundamental_gauge": "orthonormalize the 2D flux Gram and polar-align electric Gaussian x and y probes",
        "higher_straight_gauge": "baseline native indices 2 through 5 after real positive dominant odd electric moment; variant alignment by flux correlation",
        "phase_propagation": "Raw FemSIM phasors. The 2020.03 manual section 2.A uses exp(-i beta s) for straight modes. For a common exp(-i omega t) convention conjugate the raw fields, projection and real-index operator, and use exp(+i k0*(N_real - n_ref I)*L). Cross-check the signed bend coordinate phase with a propagated field before cascading. Do not use raw Im(neff) for attenuation here.",
        "k0_in_um_inv": 2*math.pi/1.31, "nominal_material_db_per_cm_to_add_once": .05, "cladding_carrier_neff": 1.5,
        "matrix_orientation": "row output, column input",
        "basis_definition": basis_data,
        "grades": "B and D qualify the local fundamental overlap only; no S-matrix release to v2"
    })
    max_gram = {p: float(np.max(abs(b["gram"]-np.eye(len(b["modes"]))))) for p,b in baseline.items()}
    spans = {p: {} for p in represented}
    for p in represented:
        tag = p+"_base"
        selected = [r for r in rows if r["job"] == tag and r["use"] == "retained_fundamental_pair"]
        spans[p]["base"] = selected
        for test in ("grid", "window", "pml", "arc_p26"):
            items = [r for r in rows if r["job"] == p+"_"+test and r["use"] == "retained_fundamental_pair"]
            if selected and items:
                spans[p][test] = {
                    "mean_real_neff_difference": float(np.mean([v["neff_real"] for v in items])
                                                       -np.mean([v["neff_real"] for v in selected])),
                    "largest_abs_imag_neff": max(abs(v["neff_imag_raw"]) for v in items),
                    "mean_centroid_change_um": float(np.mean([v["centroid_x_um"] for v in items])
                                                       -np.mean([v["centroid_x_um"] for v in selected]))}
    by_class = {}
    for row in derived:
        group = by_class.setdefault(row["pair_class"], {})
        grade = row["evidence"]
        group[grade] = group.get(grade, 0)+1
    out_index = {p.name: sha(p) for p in sorted(OUT.glob("*.json")) if p.name != "sha256_index.json"}
    save(OUT/"sha256_index.json", out_index)
    verification = dict(native_complete=list(done), native_expected=len(plan["jobs"]),
                        historical_outputs=list(refs), historical_count=len(refs),
                        modes_rows=len(rows), matrix_count=len(derived), convergence_rows=len(conv),
                        grade_counts_by_class=by_class, identity_max_error=reference_checks,
                        independent_native_replicates=replicate, mirror=mirror, max_gram_deviation=max_gram,
                        mode_window_grid_pml=spans, higher_diagnostic_comparisons=len(higher),
                        sample_junctions=[row for row in derived if (row["input_port"],row["output_port"]) in
                                          (("S","P15"),("P15","M15"),("M15","S"),("P15","P20"),
                                           ("P15","M20"),("P20","P25"),("P15","M45"),("S","P50"),
                                           ("P20","M20"),("P50","M50"))])
    save(ROOT/"D_validation_summary.json", verification)
    return verification


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--final", action="store_true")
    args = parser.parse_args()
    result = run(args.final)
    print(f"{len(result['native_complete'])} new native cases, {result['matrix_count']} matrix files",
          flush=True)
