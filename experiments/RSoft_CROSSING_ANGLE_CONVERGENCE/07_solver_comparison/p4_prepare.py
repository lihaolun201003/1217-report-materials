"""Generate P4 FullWAVE input and compare archived ports without running a solver."""
import argparse
import csv
from io import StringIO
import json
import math
from pathlib import Path
import re
import sys

from p4_evidence import (EXPLORATORY, HERE, P0, P1, PHASE3, ROOT, STUDY, TARGETS,
                         blob, csv_rows, evidence_records, fullwave_snapshot, require, sha)

sys.path.insert(0, str(ROOT / PHASE3 / "scripts"))
from convergence_runs import symbols
from crossing_runs import fdtd_design

GRIDS = (0.24, 0.18, 0.15, 0.12, 0.10)
PML = 2.0
YMAX = 10.0
APERTURE = 16.0
P1_LOCK = json.loads(blob(P1, f"{STUDY}/03_fullwave_angle_sweep/p1_config_lock.json"))
REF_HASHES = P1_LOCK["input_fingerprint"]["auxiliary_sha256"]


def port(name, z, phi, x=0):
    rad = math.radians(phi)
    return dict(name=name, x_um=x, y_um=0, z_um=z, phi_deg=phi,
                normal_xyz=[math.sin(rad), 0, math.cos(rad)])


def case_plan(angle, grid, bpm, p0_peaks):
    allowed = grid in GRIDS or (grid == .08 and grid in p0_peaks)
    if not (0 < angle <= 60) or not allowed:
        raise ValueError("angle must be in (0,60] and grid on the matched P4 schedule")
    theta = math.radians(angle)
    slant = math.tan(theta)
    input_reference = bpm["source_z_centered_um"] if bpm else -26 / slant
    center = bpm["output_z_centered_um"] if bpm else 24 / slant
    distances = [center - 2, center, center + 2]
    source = min(-distances[-1], input_reference) - 8
    zmax = math.ceil(max(-source + 4, distances[-1] + APERTURE/2 * math.sin(theta) + PML + 3))
    xmax = math.ceil(zmax * slant + max(3.5 / math.cos(theta), APERTURE / 2) + PML + 3)
    stop = float(max(150, math.ceil(3 * 1.5065 * (distances[-1] - source) / math.cos(theta))))
    planes = []
    for z in distances:
        planes.append([port("P2", z, 0), port("P3", z, angle, z * slant),
                       port("P4", -z, angle + 180, -z * slant),
                       port("reflection", -z, 180), port("P1", -z, 0)])
    refs = [port("P1_reference", input_reference, 0),
            port("P1_oblique_reference", input_reference, angle, input_reference * slant)]
    for plane in [plane for group in planes for plane in group] + refs:
        nx, _, nz = plane["normal_xyz"]
        require(abs(plane["x_um"]) + APERTURE / 2 * abs(nz) < xmax - PML
                and abs(plane["z_um"]) + APERTURE / 2 * abs(nx) < zmax - PML,
                f"{angle}: port intersects a domain margin")
    dmin = distances[0]
    straight_gap = dmin * math.sin(theta) - 3.5 - APERTURE / 2 * math.cos(theta)
    tilted_gap = dmin * slant - 3.5 - APERTURE / 2 * math.cos(theta)
    require(min(straight_gap, tilted_gap) > 0, f"{angle}: monitor aperture crosses the other core")
    require(abs(input_reference) * math.sin(theta) - 3.5 - APERTURE / 2 * math.cos(theta) > 0,
            f"{angle}: reference aperture crosses the other core")
    # Phase 3 native grid counts use PML points outside the nominal bounds.
    axes = [math.ceil(span / grid) + 1 for span in (2*(xmax+PML), YMAX+PML, 2*(zmax+PML))]
    cells = math.prod(axes)
    p0_cells = math.ceil(40/grid)**2 * math.ceil(12/grid)
    runner_estimate = max(95*cells + 250*2**20, 130*cells + 420*2**20)
    scaled_peak = math.ceil(p0_peaks[grid] * cells / p0_cells)
    return dict(angle_deg=angle, grid_um=grid, case_id=f"a{angle:g}_g{grid:.2f}",
                guide_width_normal_um=7, guide_height_um=7, core_index=1.5065,
                cladding_index=1.5, wavelength_um=1.31, polarization="TM",
                source_z_um=source, input_reference_z_um=input_reference, bcs="y=0 symmetric, other edges PML",
                pml_um=PML, domain_half_x_um=xmax, domain_y_um=[0, YMAX], domain_half_z_um=zmax,
                requested_stop_ct_um=stop, requested_sample_ct_um=0.262, time_step="automatic",
                distances_um=distances, port_planes=planes, input_reference_planes=refs,
                matched_bpm_stage=bpm["stage"] if bpm else None,
                primary_center_separation_x_um=center*slant,
                minimum_aperture_clearance_to_other_core_um=min(straight_gap, tilted_gap),
                source_normal_separation_um=abs(source) * math.sin(theta),
                source_to_reference_um=input_reference-source,
                estimated_cells_xyz=axes, estimated_cells=cells,
                p0_runner_estimated_bytes=runner_estimate,
                p0_measured_peak_scaled_bytes=scaled_peak,
                planning_job_bytes=max(runner_estimate, scaled_peak),
                status="geometry_preflight_only")


def key_number(block, key):
    return float(re.search(r"(?m)^[ \t]*" + re.escape(key) + r" = ([^ \r\n]+)", block)[1])


def move_monitor(block, plane):
    for axis in ("x", "z"):
        block, count = re.subn(r"(?m)^(\tbegin\." + axis + r" = ).+$",
                              lambda match: match[1] + f"{plane[f'{axis}_um']:.10f}", block)
        require(count == 1, "unexpected FullWAVE monitor coordinate")
    return block


def build_deck(plan, pair):
    angle = plan["angle_deg"]
    zmax = plan["domain_half_z_um"]
    original = fdtd_design(angle, plan["grid_um"], zmax, YMAX, PML, plan["requested_stop_ct_um"],
                           plan["distances_um"], pair, True, True, True)
    deck = symbols(original, {"boundary_min": -plan["domain_half_x_um"],
                              "boundary_max": plan["domain_half_x_um"], "boundary_min_y": 0,
                              "fdtd_bc_bottom": "FDTD_BC_SYMMETRIC"}).decode("ascii")
    deck, count = re.subn(r"(?m)^(\tlaunch_position_z = ).+$",
                          lambda match: match[1] + f"{plan['source_z_um']:.10f}", deck)
    require(count == 1, "unexpected FullWAVE launch position")
    if pair:
        reach = zmax + 3
        x_extent = reach * math.tan(math.radians(angle))
        segment = re.search(r"(?ms)^segment 2\n.*?^end segment", deck)
        revised = segment[0]
        for key, value in (("begin.x", -x_extent), ("end.x", x_extent),
                           ("begin.z", -reach), ("end.z", reach)):
            revised, count = re.subn(r"(?m)^(\t" + re.escape(key) + r" = ).+$",
                                     lambda match: match[1] + f"{value:.12f}", revised)
            require(count == 1, "unexpected tilted guide endpoint")
        deck = deck[:segment.start()] + revised + deck[segment.end():]
    head, *blocks = re.split(r"(?m)(?=^time_monitor \d+$)", deck)
    at_center = plan["port_planes"][1]
    targets = [plane for group in plan["port_planes"] for plane in group for _ in range(2)]
    targets.extend(at_center[i] for i in (0, 1, 2, 4, 3) for _ in range(6))
    require(len(blocks) == len(targets), "unexpected number of FullWAVE monitors")
    for index, (block, plane) in enumerate(zip(blocks, targets)):
        require(math.isclose(key_number(block, "phi"), plane["phi_deg"], abs_tol=1e-9),
                "unexpected FullWAVE monitor ordering")
        blocks[index] = move_monitor(block, plane)
    # Clone both default overlap and flux monitors at the BPM input registration z.
    next_id = int(blocks[-1].split()[1]) + 1
    for plane in plan["input_reference_planes"]:
        template_index = 8 if plane["name"] == "P1_reference" else 2
        for template in blocks[template_index:template_index+2]:
            monitor = move_monitor(template, plane)
            monitor = re.sub(r"^time_monitor \d+", f"time_monitor {next_id}", monitor)
            blocks.append(monitor.rstrip() + "\n\n")
            targets.append(plane)
            next_id += 1
    deck = (head + "".join(blocks)).rstrip() + "\n"
    audit_deck(deck, plan, targets, pair)
    return deck.encode("ascii")


def audit_deck(deck, plan, targets, pair):
    guides = re.findall(r"(?ms)^segment \d+\n(.*?)^end segment", deck)
    require(len(guides) == (2 if pair else 1), "straight reference should contain one guide")
    for name, value in (("width", 7), ("height", 7), ("free_space_wavelength", 1.31),
                        ("background_index", 1.5), ("delta", 0.0065), ("polarization", 1)):
        require(key_number(deck, name) == value, f"invalid FullWAVE {name}")
    require("launch_pathway = 1" in deck and "launch_type = LAUNCH_WGMODE" in deck, "invalid source")
    require(math.isclose(key_number(deck, "launch_position_z"), plan["source_z_um"], abs_tol=1e-9),
            "invalid source coordinate")
    if pair:
        require("position_taper = TAPER_LINEAR" in guides[1] and "begin.width" not in guides[1],
                "tilted FullWAVE guide should inherit physical normal width")
        dx = key_number(guides[1], "end.x") - key_number(guides[1], "begin.x")
        dz = key_number(guides[1], "end.z") - key_number(guides[1], "begin.z")
        require(math.isclose(math.degrees(math.atan2(dx, dz)), plan["angle_deg"], abs_tol=1e-10),
                "wrong slanted centerline")
    monitors = re.findall(r"(?ms)^time_monitor \d+\n(.*?)^end time_monitor", deck)
    require(len(monitors) == len(targets), "missing FullWAVE monitor")
    for monitor, plane in zip(monitors, targets):
        for key, value in (("begin.x", plane["x_um"]), ("begin.z", plane["z_um"]),
                           ("phi", plane["phi_deg"]), ("begin.width", APERTURE),
                           ("begin.height", APERTURE)):
            require(math.isclose(key_number(monitor, key), value, abs_tol=1e-9),
                    f"monitor {plane['name']}: incorrect {key}")


def put(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        require(path.read_bytes() == data, f"existing input differs: {path}")
    else:
        with path.open("xb") as handle:
            handle.write(data)


def csv_bytes(rows):
    stream = StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8")


def json_bytes(data):
    return (json.dumps(data, ensure_ascii=False, indent=2) + "\n").encode("utf-8")


def snapshots():
    for name, digest in P1_LOCK["source_sha256_normalized_lf"].items():
        if name.startswith("RSoft_OPTICAL_VALIDATION_PHASE3/scripts/"):
            data = (ROOT / "experiments" / name).read_bytes().replace(b"\r\n", b"\n")
            require(sha(data) == digest, f"frozen generator source drift: {name}")
    records = evidence_records()
    preferred = {float(r["angle_deg"]): r for r in records if r["stage"] != "fine_grid_and_step"}
    preferred.update({float(r["angle_deg"]): r for r in records if r["stage"] == "fine_grid_and_step"})
    manifest = json.loads(blob(P0, f"{STUDY}/simulation_manifest.json"))
    peaks = {grid: max(variant["job_peak_commit_bytes"] for row in manifest["cases"]
                      if row["case_id"].endswith(f"g{grid:.2f}")
                      for variant in row["variants"].values() if variant.get("job_peak_commit_bytes"))
             for grid in GRIDS}
    # Preserve the full low-angle march and put the paper's 7.5 degree feature ahead of 5.
    order = (40, 35, 30, 25, 20, 15, 12.5, 10, 7.5, 5, 45, *range(4, 0, -1), *EXPLORATORY)
    queue = []
    plans = {}
    for angle in order:
        for grid in GRIDS:
            plan = case_plan(angle, grid, preferred.get(angle), peaks)
            decks = {role: build_deck(plan, role == "pair") for role in ("control", "pair")}
            plan["deck_sha256"] = {role: sha(raw) for role, raw in decks.items()}
            plans[plan["case_id"]] = (plan, decks)
            if angle in (35, 30):
                priority = "first_lower_angle_pilot"
            elif angle == 40:
                priority = "wait_for_p1_then_register_ports"
            elif angle in EXPLORATORY:
                priority = "wide_angle_exploration"
            elif angle <= 4:
                priority = "long_domain_after_budget_review"
            elif angle == 45:
                priority = "historical_overlap_anchor"
            else:
                priority = "after_pilot_acceptance"
            row = {k: plan[k] for k in ("case_id", "angle_deg", "grid_um", "matched_bpm_stage",
                                         "domain_half_x_um", "domain_half_z_um", "source_z_um",
                                         "requested_stop_ct_um", "primary_center_separation_x_um",
                                         "estimated_cells", "p0_runner_estimated_bytes",
                                         "p0_measured_peak_scaled_bytes", "planning_job_bytes", "status")}
            queue.append(dict(row, priority=priority, control_deck_sha256=plan["deck_sha256"]["control"],
                              pair_deck_sha256=plan["deck_sha256"]["pair"]))
    legacy = csv_rows(P0, f"{PHASE3}/02_fullwave_convergence/native_port_metrics.csv")
    legacy = [r for r in legacy if float(r["angle_deg"]) in (15, 20) and r["port"] == "through"]
    require(len(legacy) == 7, "unexpected historical low-angle sample count")
    keys = ("angle_deg", "grid_um", "pad_um", "xpad_um", "stop_time_um", "port_distance_um",
            "incident_power", "control_incident_power", "incident_tail_relative", "pair", "control")
    history = []
    for r in legacy:
        theta = math.radians(float(r["angle_deg"]))
        d = float(r["port_distance_um"])
        gap = d*math.sin(theta) - 3.5 - 8*math.cos(theta)
        history.append(dict({k: r[k] for k in keys}, straight_clearance_to_tilted_core_um=gap,
                            p4_qualification="invalid_incident"))
    require(all(min(float(r["incident_power"]), float(r["control_incident_power"])) < .01
                for r in history), "historical incident status changed")
    data = {"p4_bpm_evidence.csv": csv_bytes(records), "p4_fullwave_queue.csv": csv_bytes(queue),
            "p4_fullwave_anchors.json": json_bytes(fullwave_snapshot()),
            "p4_historical_failed_incident.csv": csv_bytes(history)}
    return data, plans


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--inventory", action="store_true", help="write pinned evidence and preflight tables")
    modes.add_argument("--verify", action="store_true", help="rebuild and check committed prep tables")
    modes.add_argument("--describe", metavar="CASE", help="print the proposed geometry and monitor plan")
    modes.add_argument("--write-case", metavar="CASE", help="write pair/control decks under prepared/")
    parser.add_argument("--fields", type=Path, help="copy verified P0 auxiliary mode files into both inputs")
    args = parser.parse_args()
    if args.fields and not args.write_case:
        parser.error("--fields requires --write-case")
    data, plans = snapshots()
    if args.inventory or args.verify:
        for name, content in data.items():
            if args.inventory:
                put(HERE / name, content)
            else:
                existing = (HERE / name).read_bytes().replace(b"\r\n", b"\n")
                require(existing == content, f"inventory drift: {name}")
        print(f"Verified {len(plans)} study conditions and paired input decks")
        return
    case = args.describe or args.write_case
    if case not in plans:
        parser.error(f"unknown case {case}")
    plan, decks = plans[case]
    if args.describe:
        print(json_bytes(plan).decode())
        return
    destination = HERE / "prepared" / case
    require(destination.resolve().is_relative_to(HERE), "prepared path leaves the study directory")
    fields = {}
    if args.fields:
        for name, digest in REF_HASHES.items():
            fields[name] = (args.fields / name).read_bytes()
            require(sha(fields[name]) == digest, f"FullWAVE reference SHA-256 mismatch: {name}")
    for role, deck in decks.items():
        put(destination / role / "design.ind", deck)
        for name, field in fields.items():
            put(destination / role / name, field)
    if fields:
        put(destination / "auxiliary_files_verified.json", json_bytes(REF_HASHES))
    plan.update(reference_field_sha256=REF_HASHES)
    put(destination / "prepared.json", json_bytes(plan))
    print(destination)


if __name__ == "__main__":
    main()
