"""Read the four raw CAD port banks and freeze the reversible MPO mapping."""
from __future__ import annotations

from collections import Counter, defaultdict
from itertools import combinations

from common import *
from four_side_1024.fslw.ports import build_plane_endpoints
from four_side_1024.fanout1024.nonc4.assign_opt import partition_min_intra


def longest_decreasing(records):
    records = sorted(records, key=lambda row: (row["west_rank"], row["east_rank"]))
    size = [1] * len(records)
    prev = [-1] * len(records)
    for j, second in enumerate(records):
        for i in range(j):
            first = records[i]
            if (first["west_rank"] < second["west_rank"]
                    and first["east_rank"] > second["east_rank"]
                    and size[i] + 1 > size[j]):
                size[j], prev[j] = size[i] + 1, i
    path = []
    i = max(range(len(records)), key=size.__getitem__)
    while i != -1:
        path.append(records[i]["route_id"])
        i = prev[i]
    return path[::-1]


def natural_groups(bank):
    # The CSV has a 0.30 mm nominal intra-group pitch and gaps >= 5 mm.
    groups = [[bank[0]]]
    for first, second in zip(bank, bank[1:]):
        if float(second["y_mm"]) - float(first["y_mm"]) > 1.0:
            groups.append([])
        groups[-1].append(second)
    return groups


def migrate():
    geometry = read_json(IMPORT / "real_512_original_geometry.json")
    raw = read_csv(IMPORT / "real_512_combined.csv")
    halves = {number: read_csv(IMPORT / f"real_256_layer{number}.csv") for number in INTERFACE}
    connections = read_csv(IMPORT / "real_512_connections.csv")
    original = read_csv(IMPORT / "real_512_ports.csv")
    assert raw == halves[1] + halves[2]
    assert [{k: row[k] for k in raw[0]} for row in connections] == raw
    assert len(raw) == len(connections) == len(geometry["routes"]) == 512
    assert len({r["route_id"] for r in raw}) == 512
    assert read_json(IMPORT / "validation.json")["passed"]
    assert len(original) == len({r["endpoint_id"] for r in original}) == 1024
    assert all(r["relation"] == "opposite" and {r["source_side"], r["target_side"]} == {"W", "E"}
               for r in raw)
    cad = {(int(r["source_layer"]), r["handle"]) for r in geometry["routes"]}
    assert cad == {(int(r["source_layer"]), r["handle"]) for r in connections}

    model = build_plane_endpoints()
    migration = {}
    mapped_ports = []
    port_mapping = []
    banks = {}
    for layer in INTERFACE:
        for side in ("W", "E"):
            bank = sorted((r for r in original if int(r["source_layer"]) == layer and
                           r["side"] == side), key=lambda row: float(row["y_mm"]))
            targets = sorted((p for p in model.values() if p["row"] == layer and p["side"] == side),
                             key=lambda p: p["routing_xy"][1])
            assert len(bank) == len(targets) == 256
            assert len({float(p["y_mm"]) for p in bank}) == 256
            assert len({p["routing_xy"][1] for p in targets}) == 256
            groups = natural_groups(bank)
            membership = {port["endpoint_id"]: i for i, group in enumerate(groups, 1)
                          for port in group}
            groups_to_connectors = defaultdict(Counter)
            for rank, (source, target) in enumerate(zip(bank, targets), 1):
                assert rank == int(source["local_port_rank"])
                assert target["z_mm"] == HEIGHT[INTERFACE[layer]]
                group = membership[source["endpoint_id"]]
                groups_to_connectors[group][target["connector"]] += 1
                mapped = {k: target[k] for k in ("endpoint_id", "connector", "side", "row",
                                                  "column", "channel", "z_mm")}
                mapped.update(x_mm=target["routing_xy"][0], y_mm=target["routing_xy"][1],
                              inward_x=target["inward"][0], inward_y=target["inward"][1],
                              rank=rank, physical_plane_id=INTERFACE[layer])
                migration[source["endpoint_id"]] = mapped
                mapped_ports.append(mapped)
                port_mapping.append({**source, "original_group": group,
                                     **{f"mapped_{k}": v for k, v in mapped.items()}})
            banks[f"Z{layer}_{side}"] = {
                "original_group_sizes": [len(group) for group in groups],
                "target_mpo_groups": dict(groups_to_connectors),
                "target_min_y_mm": targets[0]["routing_xy"][1],
                "target_max_y_mm": targets[-1]["routing_xy"][1],
                "target_first": targets[0]["endpoint_id"], "target_last": targets[-1]["endpoint_id"],
            }
            assert [len(g) for g in groups] == ([32] * 8 if side == "W" else [8] * 32)
    assert len(migration) == len({p["endpoint_id"] for p in migration.values()}) == 1024
    ports_by_id = {row["endpoint_id"]: row for row in original}
    inverse = {p["endpoint_id"]: old_key for old_key, p in migration.items()}

    mapped_routes, route_mapping, permutations = [], [], []
    for conn in connections:
        rid, layer = int(conn["route_id"]), int(conn["source_layer"])
        mapped = dict(route_id=rid)
        sides = {}
        map_row = conn.copy()
        for role in ("source", "target"):
            old_key = conn[f"{role}_endpoint"]
            raw_port = ports_by_id[old_key]
            assert raw_port["route_id"] == conn["route_id"] and raw_port["role"] == role
            assert raw_port["handle"] == conn["handle"] and int(raw_port["source_layer"]) == layer
            port = migration[old_key]
            assert port["side"] == conn[f"{role}_side"] and port["row"] == layer
            assert inverse[port["endpoint_id"]] == old_key
            for key in ("side", "connector", "row", "column", "channel", "endpoint_id"):
                mapped[f"{role}_{'endpoint' if key == 'endpoint_id' else key}"] = port[key]
            for key in ("x_mm", "y_mm", "cad_x_mm", "cad_y_mm", "cad_z_mm", "local_port_rank"):
                map_row[f"{role}_original_{key}"] = raw_port[key]
            sides[port["side"]] = port["rank"]
        mapped["relation"] = conn["relation"]
        mapped_routes.append(mapped)
        route_mapping.append({**map_row, **{f"mapped_{k}": v for k, v in mapped.items()}})
        permutations.append(dict(route_id=rid, interface=f"Z{layer}", west_rank=sides["W"],
                                 east_rank=sides["E"]))
    used = Counter(row[f"{role}_endpoint"] for row in mapped_routes for role in ("source", "target"))
    assert len(used) == 1024 and set(used.values()) == {1}
    assert Counter(p["side"] for p in mapped_ports) == {"W": 512, "E": 512}
    assert Counter(r["interface"] for r in permutations) == {"Z1": 256, "Z2": 256}

    authority = INPUT / "authority_20h_profile.json"
    profile = read_json(authority)
    assert profile == read_json(COLD / "01_height_config/profile.json")
    assert HEIGHT == {int(k): v for k, v in profile["plane_heights_mm"].items()}
    assert len(HEIGHT) == 20 and MODEL["min_pitch_mm"] >= 0.05 - 1e-12
    config = dict(board_mm=[150, 150], routes=512, enabled_sides=["W", "E"],
                  reserved_sides=["N", "S"], connectors_per_side=mpo.CONNECTORS_PER_SIDE,
                  mpo_rows=mpo.ROWS, mpo_cols=mpo.COLUMNS,
                  fiber_pitch_mm=mpo.FIBER_COLUMN_PITCH_MM,
                  connector_pitch_mm=mpo.CONNECTOR_PITCH_MM,
                  width_mm=2 * native.V21.WAVEGUIDE_HALF_WIDTH_MM,
                  clearance_3d_mm=native.MIN_3D_CLEARANCE_MM,
                  clearance_same_plane_mm=native.V21.D56_CLEARANCE_MM,
                  radius_mm=native.R15_MM, min_layer_pitch_mm=profile["min_pitch_mm"],
                  min_crossing_angle_deg=None, planes=PLANES, glass=profile["glass"],
                  profile_input_sha256=sha(authority),
                  geometry_validation="1130 Native3D / strict D56")
    csv_out(INPUT / "connectivity_real512_mapped.csv", mapped_routes)
    csv_out(INPUT / "mapped_ports.csv", mapped_ports)
    csv_out(INPUT / "route_mapping.csv", route_mapping)
    csv_out(INPUT / "port_mapping.csv", port_mapping)
    json_out(INPUT / "engineering_config.json", config)
    fp = fingerprint()
    sources = {name: sha(IMPORT / name) for name in (
        "real_256_layer1.csv", "real_256_layer2.csv", "real_512_combined.csv",
        "real_512_ports.csv", "real_512_connections.csv", "real_512_original_geometry.json",
        "baseline_metrics.json", "validation.json", "repository_audit.md",
        "coordinate_transform.json", "report.md")}
    json_out(INPUT / "topology_validation.json", dict(
        passed=True, routes=512, target_unique_ports=1024,
        side_counts={"W": 512, "E": 512, "N": 0, "S": 0},
        interface_routes={"Z1": 256, "Z2": 256}, reversible=True,
        ordered_pairs_preserved=True, target_coordinates_verified=True,
        banks=banks, fingerprint=fp, source_sha256=sources))
    csv_out(TOPOLOGY / "permutations.csv", permutations)
    print("Frozen input", fp["sha256"], flush=True)
    return permutations


def analyze(rows):
    edges = []
    degree = {"all": Counter(), "same": Counter()}
    for a, b in combinations(rows, 2):
        if (a["west_rank"] - b["west_rank"]) * (a["east_rank"] - b["east_rank"]) < 0:
            same = a["interface"] == b["interface"]
            edges.append(dict(route_a=a["route_id"], route_b=b["route_id"],
                              scope=a["interface"] if same else "cross_interface"))
            for r in (a, b):
                degree["all"][r["route_id"]] += 1
                if same:
                    degree["same"][r["route_id"]] += 1
    csv_out(TOPOLOGY / "chord_conflict_edges.csv", edges)
    csv_out(TOPOLOGY / "degrees.csv", (dict(route_id=r["route_id"], interface=r["interface"],
                                              all_degree=degree["all"][r["route_id"]],
                                              same_interface_degree=degree["same"][r["route_id"]])
                                       for r in rows))
    pairs = {z: {(r["west_rank"], r["east_rank"]) for r in rows if r["interface"] == z}
             for z in ("Z1", "Z2")}
    assert len(pairs["Z1"] & pairs["Z2"]) == 251
    counts = Counter(e["scope"] for e in edges)
    groups = {z: [r for r in rows if r["interface"] == z] for z in pairs}
    groups["all"] = rows
    cliques = {z: longest_decreasing(group) for z, group in groups.items()}
    result = dict(edge_counts=counts, shared_ordered_rank_pairs=251,
                  longest_strict_decreasing={z: len(ids) for z, ids in cliques.items()},
                  maximum_pairwise_inversions=cliques)
    json_out(TOPOLOGY / "topology.json", result)
    print(result["edge_counts"], result["longest_strict_decreasing"], flush=True)
    rows_out = []
    for scope, group in groups.items():
        lookup = {r["route_id"]: i for i, r in enumerate(group)}
        adj = [set() for _ in group]
        for e in edges:
            a, b = lookup.get(e["route_a"]), lookup.get(e["route_b"])
            if a is not None and b is not None:
                adj[a].add(b)
                adj[b].add(a)
        for k in (2, 4, 6, 8, 10, 12, 16, 18, 20, 36):
            result = partition_min_intra(adj, k, seed=512, restarts=2, iters=4500,
                                         time_budget=float("inf"))
            q, rem = divmod(len(cliques[scope]), k)
            lower = (k - rem) * q * (q - 1) // 2 + rem * q * (q + 1) // 2
            # At the chromatic threshold a longest-chain rank gives a proper coloring.
            upper = result["intra"] if k < len(cliques[scope]) else 0
            rows_out.append(dict(scope=scope, heights=k, clique_lower_bound=lower,
                                 attainable_upper_bound=upper, proven_exact=lower == upper))
    csv_out(TOPOLOGY / "partition_curve.csv", rows_out)


if __name__ == "__main__":
    analyze(migrate())
