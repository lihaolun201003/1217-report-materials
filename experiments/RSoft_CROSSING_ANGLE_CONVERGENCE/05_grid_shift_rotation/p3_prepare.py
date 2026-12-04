"""Prepare and verify P3 FullWAVE candidates without invoking a solver."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
OTHER = STUDY / "06_boundary_time_port_controls"
REPO = STUDY.parents[1]
P0 = "a126185ffbc610d494368a7a914739bc673230d7"
P1 = "ed8c7409e2b86be7aedcee75f1f8d30ec44fa673"
PHASE3 = STUDY.parent / "RSoft_OPTICAL_VALIDATION_PHASE3" / "scripts"
sys.path[:0] = [str(STUDY / "04_mesh_convergence"), str(PHASE3)]

from p0_run import design_for
from convergence_runs import symbols
from fullwave_port_fields import design as phasor_design

ANGLES = (60, 45, 75, 90)
GRIDS = (0.24, 0.18)
NEIGHBORS = (55, 57.5, 60, 62.5, 65)
PORTS = (8, 10, 12)
SHIFTS = (0, 0.25, 0.5, 0.75)
FIRST = {"shift_x0.5_z0", "shift_x0_z0.5", "shift_x0.5_z0.5",
         "time_1.5", "pml_4", "domain_1.25"}
MATRIX_FIELDS = ("case_id", "baseline_id", "angle_deg", "grid_um", "factor", "level",
                 "priority", "prep_status", "required_check")
CHECKS = {
    "baseline": "Verify old deck and native output hashes before reuse",
    "lattice_phase_xz": "Confirm actual grid phase and unchanged planes; test boundary translation confound",
    "yaw_deg": "Verify waveguide-mode launch tilt, polarization and port field axes in RSoft",
    "conformal_mesh": "Confirm documented per-case disable switch and exported Yee material data",
    "stop_multiplier": "Verify realized cT and cdt; compare equal absolute tail windows",
    "pml_um": "Verify active PML cells and unchanged interior coordinates and realized cdt",
    "domain_multiplier": "Verify phase-preserving snap, fixed source/ports and unclipped apertures",
    "monitor_distance_um": "Verify plane indices, mapped aperture and matched reference",
    "monitor_aperture_um": "Verify actual transverse aperture, basis support and mode Gram matrix",
    "complex_field_capture": "Verify six E/H components and sample axes for all four ports",
    "port_coordinates": "Verify field axes and signed flux on the matched straight reference",
    "mode_projection": "Verify interpolation, parity and finite-aperture vector Gram matrix",
    "power_normalization": "Compare matched references, flux and projected power; retain absolute-calibration limitation",
    "y_boundary": "Verify equal interior grid phase, pure TM parity and full/half matched reference",
    "index_diagnostic": "Record the export source and coordinates; CAD samples do not establish Yee coefficients",
}


def digest(content):
    return hashlib.sha256(content).hexdigest()


def git_blob(commit, path):
    return subprocess.check_output(["git", "show", f"{commit}:{path}"], cwd=REPO)


def study_blob(commit, name):
    return git_blob(commit, f"{STUDY.relative_to(REPO).as_posix()}/{name}")


def identifier(angle, grid):
    return f"a{angle:g}_g{grid:.2f}"


def conditions():
    yield "baseline", "0", "baseline", "pinned_baseline"
    for x in SHIFTS:
        for z in SHIFTS:
            if x or z:
                yield "lattice_phase_xz", f"{x:g},{z:g}", f"shift_x{x:g}_z{z:g}", "deck_prepared"
    for level in (15, 22.5, 30, 45):
        yield "yaw_deg", str(level), f"yaw_{level:g}", "rotation_port_unverified"
    yield "conformal_mesh", "default_auto", "mesh_auto", "pinned_baseline"
    yield "conformal_mesh", "disabled", "mesh_off", "disable_switch_unverified"
    yield "index_diagnostic", "actual_export", "index_actual", "export_pending"
    for factor, prefix, levels in (
        ("stop_multiplier", "time", (1.5, 2, 3)),
        ("pml_um", "pml", (3, 4, 6)),
        ("domain_multiplier", "domain", (1.25, 1.5, 2)),
        ("monitor_distance_um", "port", (8, 12)),
        ("monitor_aperture_um", "aperture", (12, 14)),
    ):
        for level in levels:
            yield factor, str(level), f"{prefix}_{level:g}", "deck_prepared"
    yield "complex_field_capture", "on", "phasors", "deck_prepared"
    yield "port_coordinates", "global_to_normal", "port_coordinates", "offline_after_phasors"
    yield "mode_projection", "vector_gram", "projection", "offline_after_phasors"
    yield "power_normalization", "signed_flux_vs_modal", "normalization", "offline_after_phasors"
    yield "y_boundary", "full_y", "full_y", "deck_prepared"


def matrix():
    for angle in ANGLES:
        for grid in GRIDS:
            base = identifier(angle, grid)
            for factor, level, label, status in conditions():
                priority = (
                    "first_024" if label in FIRST and angle == 60 and grid == 0.24 else
                    "confirm_018" if label in FIRST and angle == 60 and grid == 0.18 else
                    "baseline_evidence" if status == "pinned_baseline" else "follow_up"
                )
                yield dict(case_id=f"{base}_{label}", baseline_id=base, angle_deg=angle,
                           grid_um=f"{grid:.2f}", factor=factor, level=level, priority=priority,
                           prep_status=status, required_check=CHECKS[factor])


def number(data, name):
    match = re.search(rb"(?m)^" + name.encode() + rb" = ([^\r\n]+)", data)
    return float(match[1])


def domain_bounds(grid, factor):
    # Round each increase outwards by whole cells to retain the baseline grid phase.
    xz = 18 + math.ceil((factor - 1) * 18 / grid - 1e-10) * grid
    y = 10 + math.ceil((factor - 1) * 10 / grid - 1e-10) * grid
    return tuple(round(x, 10) for x in (-xz, xz, 0, y, -xz, xz))


def widen_straight_segments(deck, angle, extent):
    # Change segment truncation only. Keep the same lines, orientations and apertures.
    for index, yaw in ((1, 0), (2, angle)):
        direction = rotate((0, 0, 1), yaw)
        length = (extent + 3) / max(abs(direction[0]), abs(direction[2]))
        pattern = rb"(?ms)^segment " + str(index).encode() + rb"\n.*?^end segment$"
        def replace(match):
            block = match[0]
            for label, sign in (("begin", -1), ("end", 1)):
                for axis, component in (("x", direction[0]), ("z", direction[2])):
                    key = f"{label}.{axis} = ".encode()
                    value = f"{sign * length * component:.12f}".encode()
                    block, count = re.subn(rb"(?m)^(\t" + re.escape(key) + rb").*$",
                                           lambda m: m[1] + value, block)
                    if count != 1:
                        raise ValueError(f"Unexpected segment geometry for {index}, {key!r}")
            return block
        deck = re.sub(pattern, replace, deck)
    return deck


def deck_for(row, paired):
    factor, level = row["factor"], row["level"]
    if row["prep_status"] not in ("deck_prepared", "pinned_baseline"):
        raise ValueError(f"{row['case_id']}: {row['prep_status']}")
    angle, grid = row["angle_deg"], float(row["grid_um"])
    deck = design_for(angle, grid, paired)
    if factor in ("baseline", "conformal_mesh"):
        return deck
    if factor == "lattice_phase_xz":
        x, z = (float(i) * grid for i in level.split(","))
        return symbols(deck, dict(boundary_min=round(-18 + x, 10),
                                  boundary_max=round(18 + x, 10),
                                  domain_min=round(-18 + z, 10),
                                  domain_max=round(18 + z, 10)))
    if factor == "stop_multiplier":
        return symbols(deck, {"fdtd_stop_time": 150 * float(level)})
    if factor == "pml_um":
        return symbols(deck, {f"fdtd_pml_width_{axis}": float(level) for axis in "xyz"})
    if factor == "domain_multiplier":
        bounds = domain_bounds(grid, float(level))
        names = ("boundary_min", "boundary_max", "boundary_min_y",
                 "boundary_max_y", "domain_min", "domain_max")
        deck = symbols(deck, dict(zip(names, bounds)))
        return widen_straight_segments(deck, angle, bounds[1])
    if factor == "monitor_distance_um":
        # Keep the existing multi-plane monitors. Move only the six-mode monitor bank.
        scale = float(level) / 10
        def move(match):
            block = match[0]
            if b"overlap_type = 1" not in block:
                return block
            return re.sub(rb"(?m)^(\tbegin\.[xz] = )([^\r\n]+)$",
                          lambda m: m[1] + f"{float(m[2])*scale:.10f}".encode(), block)
        return re.sub(rb"(?ms)^time_monitor \d+\n.*?^end time_monitor$", move, deck)
    if factor == "monitor_aperture_um":
        return re.sub(rb"(?m)^(\tbegin\.(?:width|height) = )16$",
                      lambda match: match[1] + level.encode(), deck)
    if factor == "complex_field_capture":
        extra = phasor_design(angle, grid, paired, distance=10, half=True)
        all_blocks = re.findall(rb"(?ms)^time_monitor \d+\n.*?^end time_monitor$", extra)
        four = [block for block in all_blocks if b"complexmonitor = 1" in block]
        if len(four) != 4:
            raise ValueError("Expected four Phase 3 complex field monitors")
        last = max(int(i) for i in re.findall(rb"(?m)^time_monitor (\d+)$", deck))
        four = [re.sub(rb"^time_monitor \d+", f"time_monitor {i}".encode(), block)
                for i, block in enumerate(four, last + 1)]
        return deck.rstrip() + b"\n\n" + b"\n\n".join(four) + b"\n"
    if factor == "y_boundary":
        lower = round(-math.ceil(10 / grid) * grid, 10)
        deck = symbols(deck, {"boundary_min_y": lower})
        return re.sub(rb"(?m)^fdtd_bc_bottom = FDTD_BC_SYMMETRIC\n", b"", deck)
    raise ValueError(f"Unhandled factor: {factor}")


def rotate(vector, yaw):
    x, y, z = vector
    c, s = math.cos(math.radians(yaw)), math.sin(math.radians(yaw))
    return (c*x + s*z, y, -s*x + c*z)


def vector_dot(left, right):
    return sum(a*b for a, b in zip(left, right))


def rotation_geometry(angle, yaw):
    """CAD-independent intent in lab coordinates for an XZ-plane rotation."""
    source = rotate((0, 0, -14), yaw)
    ports = []
    for distance in PORTS:
        for name, arm, sign in (("P1", 0, -1), ("P2", 0, 1),
                                 ("P3", angle, 1), ("P4", angle, -1)):
            port_yaw = yaw + arm + (180 if sign == -1 and name != "P1" else 0)
            center = rotate((0, 0, sign * distance), yaw + arm)
            ports.append(dict(port=name, distance_um=distance, center_xyz_um=center,
                              normal=rotate((0, 0, 1), port_yaw),
                              transverse_u=rotate((1, 0, 0), port_yaw),
                              transverse_v=(0, 1, 0), phi_deg=port_yaw % 360))
    return dict(guide_axes=[rotate((0, 0, 1), rotation) for rotation in (yaw, yaw + angle)],
                width_normal_um=7, height_um=7, launch_center_xyz_um=source,
                launch_axis=rotate((0, 0, 1), yaw), launch_tm_axis=rotate((0, 1, 0), yaw),
                component_rotation_columns=[rotate(axis, yaw) for axis in
                                            ((1, 0, 0), (0, 1, 0), (0, 0, 1))],
                port_specs=ports, reference_guide_yaw_deg=yaw, reference_port_specs=ports,
                inside_xz_bounds_um=(-18, 18))


def read_csv(text):
    return list(csv.DictReader(io.StringIO(text)))


def records_csv(records, fields):
    out = io.StringIO(newline="")
    writer = csv.DictWriter(out, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
    return out.getvalue()


def sources():
    pins = {
        "P0_HANDOFF.md": P0,
        "simulation_manifest.json": P0,
        "04_mesh_convergence/p0_native_observables.csv": P0,
        "04_mesh_convergence/p0_through_plane_diagnostics.csv": P0,
        "03_fullwave_angle_sweep/P1_HANDOFF.md": P1,
        "03_fullwave_angle_sweep/p1_native_checkpoint.json": P1,
        "03_fullwave_angle_sweep/p1_same_grid_center_observables.csv": P1,
    }
    return {name: dict(commit=commit, sha256=digest(study_blob(commit, name)))
            for name, commit in pins.items()}


def locked_inputs():
    pinned = json.loads(study_blob(P0, "simulation_manifest.json"))
    modules = [STUDY / "04_mesh_convergence/p0_run.py"]
    modules += [PHASE3 / f"{name}.py" for name in
                ("convergence_runs", "crossing", "crossing_runs", "fullwave_port_fields",
                 "reduce_crossings", "reduce_port_fields", "run_rsoft", "summarize")]
    actual = {}
    for module in modules:
        name = module.relative_to(REPO).as_posix()
        data = module.read_bytes().replace(b"\r\n", b"\n")
        if data != git_blob(P0, name).replace(b"\r\n", b"\n"):
            raise ValueError(f"Local dependency differs from pinned P0: {name}")
        actual[name] = digest(data)
    return dict(sources=sources(), input_fingerprint=pinned["input_fingerprint"],
                model=pinned["model"], dependency_sha256_lf=actual, dispatch_status="held",
                p0_anchor_baselines={item["case_id"]: item["variants"] for item in pinned["cases"]
                                     if item["case_id"] in {identifier(a, g) for a in ANGLES for g in GRIDS}})


def p1_neighborhood():
    checkpoint = json.loads(study_blob(P1, "03_fullwave_angle_sweep/p1_native_checkpoint.json"))
    indexed = {row["case_id"]: row for row in checkpoint["cases"]}
    records = read_csv(study_blob(P1, "03_fullwave_angle_sweep/p1_same_grid_center_observables.csv").decode())
    target = {identifier(a, g) for a in NEIGHBORS for g in GRIDS}
    result = [row for row in records if row["case_id"] in target]
    for case in target:
        group = [row for row in result if row["case_id"] == case]
        keys = {(r["port"], r["scope"]) for r in group}
        expected = {("P2", "fund"), ("P2", "guided_relative_only"), ("P3", "fund"), ("P4", "fund")}
        if (len(group) != 4 or keys != expected or case not in indexed
                or indexed[case]["status"] not in {"p1_matched_verified", "p0_reuse_verified"}
                or set(indexed[case]["variants"]) != {"pair", "control"}
                or {float(r["distance_um"]) for r in group} != {10}):
            raise ValueError(f"Incomplete P1 pinned neighborhood evidence: {case}")
    return result


def verify_files(locked, install, history):
    expected = locked["input_fingerprint"]
    if install:
        for name, key in (("fullwave.exe", "solver_sha256"), ("fwmpirun.exe", "launcher_sha256")):
            if digest((install / "bin" / name).read_bytes()) != expected[key]:
                raise ValueError(f"Executable hash mismatch: {name}")
    if history:
        fields = history / "00_baseline_audit" / "orthogonal_reference_fields"
        for name, sha in expected["auxiliary_sha256"].items():
            if digest((fields / name).read_bytes()) != sha:
                raise ValueError(f"Reference field hash mismatch: {name}")


def save_once(path, content):
    if path.exists():
        if path.read_bytes() != content:
            raise ValueError(f"Existing artifact differs: {path}")
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("xb") as stream:
        stream.write(content)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--describe", metavar="CASE")
    parser.add_argument("--prepare", metavar="CASE")
    parser.add_argument("--out", type=Path, help="Fresh per-case directory for prepared decks")
    parser.add_argument("--install", type=Path, help="Read-only check of the pinned RSoft executables")
    parser.add_argument("--history", type=Path, help="Read-only check of the 36 reference mode files")
    args = parser.parse_args()
    if bool(args.prepare) != bool(args.out) or (args.prepare and args.describe):
        parser.error("Use --describe CASE or --prepare CASE --out DIRECTORY")
    rows = list(matrix())
    locked = locked_inputs()
    verify_files(locked, args.install, args.history)
    recorded = json.loads((HERE / "p3_config_lock.json").read_text(encoding="utf-8"))
    recorded.pop("manual_sha256")
    if locked != recorded:
        raise ValueError("P3 version lock differs from the pinned sources")
    if args.describe or args.prepare:
        indexed = {row["case_id"]: row for row in rows}
        name = args.describe or args.prepare
        if name not in indexed:
            parser.error(f"Unknown P3 case {name}")
        row = indexed[name]
        if args.describe:
            data = row.copy()
            if row["factor"] == "yaw_deg":
                data.update(rotation_geometry(row["angle_deg"], float(row["level"])))
            print(json.dumps(data, indent=2))
            return
        data = {role: deck_for(row, paired) for role, paired in (("control", False), ("pair", True))}
        stamp = dict(case=row, input_sha256={role: digest(deck) for role, deck in data.items()},
                     configuration_sha256=digest((HERE / "p3_config_lock.json").read_bytes()),
                     generator_sha256=digest(Path(__file__).read_bytes()),
                     state="prepared", native_output=None)
        for role, deck in data.items():
            save_once(args.out / role / "design.ind", deck)
        save_once(args.out / "prepared.json", (json.dumps(stamp, indent=2) + "\n").encode())
        print(json.dumps(stamp, indent=2))
        return
    print(f"Held P3 matrix: {len(rows)} rows, P1 pinned observations: {len(p1_neighborhood())}")
    if args.install or args.history:
        print("Requested executable and reference files match the pinned SHA-256 values.")


if __name__ == "__main__":
    main()
