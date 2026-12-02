"""Reconstruct XYZ from frozen lines, circular arcs and vertical arc pairs."""
import numpy as np
from common.data_loader import endpoint
from common.geometry import (check_chain, check_equal, from_record, norm,
                             transition, unit, xyz)


def route_geometry(route, radius):
    parts, checks = [], []
    max_gap, max_tangent = 0.0, 0.0
    previous_end, previous_tangent = None, None
    for part in route["parts"]:
        if part["kind"] == "flat":
            segments = [from_record(item) for item in part["primitives"]]
            z = part["z_mm"]
            points = [np.column_stack((s.points(), np.full(len(s.points()),z))) for s in segments]
            horizontals = [s.length for s in segments]
            cumulative = [np.linspace(0,s.length,len(p)) for s,p in zip(segments,points)]
            entry, exit_ = (np.r_[unit(a),0.] for a in (segments[0].angle, segments[-1].end_angle))
        else:
            assert part["kind"]=="transition"
            check_equal(part["radius_mm"],radius)
            check_equal(norm(part["direction"]),1)
            segments=transition(part["z0"],part["z1"],radius)
            profiles=[s.points() for s in segments]
            points=[xyz(part["start"],part["direction"],profile) for profile in profiles]
            horizontals=[s.b[0]-s.a[0] for s in segments]
            cumulative=[profile[:,0]-profile[0,0] for profile in profiles]
            check_equal(points[-1][-1],(*part["end"],part["z1"]))
            check_equal(segments[-1].b[0],part["footprint_mm"])
            check_equal(abs(segments[0].sweep),part["theta_rad"])
            check_equal(part["z1"]-part["z0"],part["dz_mm"])
            entry=exit_=np.r_[part["direction"],0.]
        checks.append(check_chain(segments))
        check_equal(sum(s.length for s in segments),part["length_mm"],tol=1e-6)
        if previous_end is not None:
            max_gap=max(max_gap,check_equal(previous_end,points[0][0]))
            max_tangent=max(max_tangent,check_equal(previous_tangent,entry))
        previous_end,previous_tangent=points[-1][-1],exit_
        parts.append((part["kind"],points,cumulative,horizontals))
    start,end=parts[0][1][0][0],parts[-1][1][-1][-1]
    ports=check_equal((start,end),(endpoint(route["source_endpoint"]),endpoint(route["target_endpoint"])))
    assert sum(p[0]=="transition" for p in parts)==route["n_transitions"]
    details=dict(port_coordinate_residual_mm=ports,part_join_residual_mm=max_gap,
                 part_tangent_vector_gap=max_tangent,primitive_maxima={
                     k:max(row[k] for row in checks) for k in checks[0]})
    return parts, details
