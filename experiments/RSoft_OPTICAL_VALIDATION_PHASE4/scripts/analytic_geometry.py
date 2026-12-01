"""Analytic intersection routines reused from the frozen router geometry module."""
import math

import numpy as np

TAU = 2.0 * math.pi
EPS = 1e-9


def _cross(a, b):
    return float(a[0] * b[1] - a[1] * b[0])


def length(primitives) -> float:
    """Exact centerline length in millimetres."""
    return float(sum(np.linalg.norm(np.asarray(p["p1"])-p["p0"]) if p["kind"] == "line"
                     else abs(p["sweep"])*p["radius"] for p in primitives))


def _on_arc(angle, primitive, tol=1e-8, interior=False):
    sweep = primitive["sweep"]
    distance = ((angle-primitive["start_angle"]) if sweep >= 0 else (primitive["start_angle"]-angle)) % TAU
    if distance > TAU-tol:
        distance = 0.
    if interior:
        return tol < distance < abs(sweep)-tol
    return distance <= abs(sweep)+tol


def _tangent(primitive, end=False):
    if primitive["kind"] == "line":
        direction = np.asarray(primitive["p1"])-primitive["p0"]
        norm = np.linalg.norm(direction)
        return direction/norm if norm > EPS else np.array([np.nan, np.nan])
    angle = primitive["start_angle"]+(primitive["sweep"] if end else 0.)
    return math.copysign(1., primitive["sweep"])*np.array([-math.sin(angle), math.cos(angle)])


def bounds(primitive, width=0.):
    """Exact axis-aligned extents of an uncapped stroked primitive.

    Flat port faces allow endpoints on the board boundary while preserving
    transverse half-width clearance; no endpoint-coordinate exception is used.
    """
    half = width/2.
    if primitive["kind"] == "line":
        tangent = _tangent(primitive)
        normal = half*np.array([-tangent[1], tangent[0]])
        p0, p1 = np.asarray(primitive["p0"]), np.asarray(primitive["p1"])
        points = np.asarray([p0+normal, p0-normal, p1+normal, p1-normal])
    else:
        angles = [primitive["start_angle"], primitive["start_angle"]+primitive["sweep"]]
        angles += [a for a in (0., math.pi/2, math.pi, 3*math.pi/2) if _on_arc(a, primitive)]
        unit = np.column_stack([np.cos(angles), np.sin(angles)])
        center = np.asarray(primitive["center"])
        points = np.vstack([center+(primitive["radius"]-half)*unit,
                            center+(primitive["radius"]+half)*unit])
    return (float(points[:,0].min()), float(points[:,1].min()),
            float(points[:,0].max()), float(points[:,1].max()))


def intersections(first, second, tol=1e-8):
    """Exact centerline intersections: ``(points, has_positive_length_overlap)``."""
    fline, sline = first["kind"] == "line", second["kind"] == "line"
    if fline and sline:
        p, q = np.asarray(first["p0"]), np.asarray(second["p0"])
        u, v = np.asarray(first["p1"])-p, np.asarray(second["p1"])-q
        cross = _cross(u, v)
        if abs(cross) > tol:
            t, s = _cross(q-p, v)/cross, _cross(q-p, u)/cross
            return ([p+t*u] if -tol <= t <= 1+tol and -tol <= s <= 1+tol else []), False
        if abs(_cross(q-p, u)) > tol or np.dot(u,u) < EPS:
            return [], False
        limits = sorted([float(np.dot(q-p,u)/np.dot(u,u)), float(np.dot(q+v-p,u)/np.dot(u,u))])
        lo, hi = max(0., limits[0]), min(1., limits[1])
        if hi < lo-tol:
            return [], False
        return [p+lo*u], (hi-lo)*np.linalg.norm(u) > tol
    if fline or sline:
        line, arc = (first, second) if fline else (second, first)
        p = np.asarray(line["p0"])
        v = np.asarray(line["p1"])-p
        offset = p-np.asarray(arc["center"])
        aa = float(np.dot(v,v))
        if aa < EPS:
            return [], False
        # Project in distance units to avoid cancellation in the quadratic
        # discriminant at tangent G1 junctions (long lines magnify that error).
        span = math.sqrt(aa)
        unit = v/span
        projection = -float(np.dot(offset,unit))
        nearest = offset+projection*unit
        height2 = arc["radius"]**2-float(np.dot(nearest,nearest))
        roundoff = 64*np.finfo(float).eps*max(1.,float(np.dot(offset,offset)),arc["radius"]**2)
        if height2 < -roundoff:
            return [], False
        if abs(height2) <= roundoff:
            height2 = 0.
        root = math.sqrt(max(0.,height2))
        points = []
        for t in ((projection-root)/span,(projection+root)/span):
            if -tol <= t <= 1+tol:
                point = p+t*v
                angle = math.atan2(point[1]-arc["center"][1], point[0]-arc["center"][0])
                if _on_arc(angle, arc) and not any(np.linalg.norm(point-other)<tol for other in points):
                    points.append(point)
        return points, False
    c0, c1 = np.asarray(first["center"]), np.asarray(second["center"])
    r0, r1 = first["radius"], second["radius"]
    delta = c1-c0
    distance = float(np.linalg.norm(delta))
    if distance < tol and abs(r0-r1) < tol:
        overlap = False
        points = []
        for primitive, other in ((first,second), (second,first)):
            for fraction in (0., .5, 1.):
                angle = primitive["start_angle"]+fraction*primitive["sweep"]
                if _on_arc(angle, other, interior=True):
                    overlap = True
                elif _on_arc(angle, other):
                    point = c0+r0*np.array([math.cos(angle),math.sin(angle)])
                    if not any(np.linalg.norm(point-p)<tol for p in points):
                        points.append(point)
        return points, overlap
    if distance < tol or distance > r0+r1+tol or distance < abs(r0-r1)-tol:
        return [], False
    chord = (r0*r0-r1*r1+distance*distance)/(2*distance)
    height2 = r0*r0-chord*chord
    if abs(height2) <= 64*np.finfo(float).eps*max(1.,r0*r0,r1*r1,distance*distance):
        height2 = 0.
    height = math.sqrt(max(0.,height2))
    unit = delta/distance
    middle = c0+chord*unit
    offset = height*np.array([-unit[1],unit[0]])
    points = []
    for point in (middle+offset,middle-offset):
        angles = [math.atan2(point[1]-c[1],point[0]-c[0]) for c in (c0,c1)]
        if _on_arc(angles[0],first) and _on_arc(angles[1],second) and not any(np.linalg.norm(point-p)<tol for p in points):
            points.append(point)
    return points, False
