"""Analytic line and circle geometry in the local propagation frame."""
from dataclasses import dataclass
from math import atan2, cos, pi, sin
import numpy as np

DEG = pi / 180
TOL = 2e-8


def unit(angle):
    return np.array([cos(angle), sin(angle)])


def norm(p):
    return float(np.linalg.norm(p))


@dataclass
class Segment:
    a: np.ndarray
    b: np.ndarray
    angle: float
    length: float
    center: np.ndarray | None = None
    radius: float = 0.0
    sweep: float = 0.0

    @property
    def end_angle(self):
        return self.angle + self.sweep

    def points(self, fraction=None):
        if fraction is None:
            fraction = np.linspace(0, 1, max(2, int(abs(self.sweep) / DEG * 5) + 1))
        f = np.asarray(fraction)[..., None]
        if self.center is None:
            return self.a + f * (self.b - self.a)
        start = atan2(*(self.a - self.center)[::-1])
        phase = start + f * self.sweep
        return self.center + self.radius * np.concatenate((np.cos(phase), np.sin(phase)), axis=-1)


def line(a, angle, length):
    a = np.asarray(a, dtype=float)
    return Segment(a, a + length * unit(angle), angle, length)


def arc(a, angle, radius, sweep):
    a = np.asarray(a, dtype=float)
    sign = np.sign(sweep)
    center = a + sign * radius * unit(angle + pi / 2)
    b = center - sign * radius * unit(angle + sweep + pi / 2)
    return Segment(a, b, angle, radius * abs(sweep), center, radius, sweep)


def from_record(primitive):
    a, b = map(np.array, (primitive["p0"], primitive["p1"]))
    if primitive["kind"] == "line":
        return Segment(a, b, atan2(*(b-a)[::-1]), norm(b-a))
    center = np.array(primitive["center"])
    radius, sweep = primitive["radius"], primitive["sweep"]
    angle = primitive["start_angle"] + np.sign(sweep) * pi / 2
    assert norm(a - (center + radius * unit(primitive["start_angle"]))) < TOL
    return Segment(a, b, angle, radius * abs(sweep), center, radius, sweep)


def chain(a, angle, commands):
    """Commands are ('line', length) or ('arc', radius, signed sweep)."""
    segments = []
    for kind, *values in commands:
        s = line(a, angle, *values) if kind == "line" else arc(a, angle, *values)
        segments.append(s)
        a, angle = s.b, s.end_angle
    return segments


def s_pair(a, angle, radius, theta):
    return chain(a, angle, [("arc", radius, theta), ("arc", radius, -theta)])


def check_chain(segments):
    gaps = [norm(a.b - b.a) for a, b in zip(segments, segments[1:])]
    tangent = [norm(unit(a.end_angle) - unit(b.angle)) for a, b in zip(segments, segments[1:])]
    radial = []
    endpoints = []
    orthogonal = []
    for s in segments:
        endpoints.extend((norm(s.points(0) - s.a), norm(s.points(1) - s.b)))
        if s.center is not None:
            radial.append(float(np.max(abs(np.linalg.norm(s.points() - s.center, axis=1) - s.radius))))
            orthogonal.extend((abs(float((s.a-s.center) @ unit(s.angle))),
                               abs(float((s.b-s.center) @ unit(s.end_angle)))))
    metrics = dict(join_gap=max(gaps, default=0.0), tangent_vector_gap=max(tangent, default=0.0),
                   radius_residual=max(radial, default=0.0), endpoint_residual=max(endpoints),
                   radius_tangent_dot=max(orthogonal, default=0.0))
    assert max(metrics.values()) < TOL, metrics
    return metrics


def check_equal(observed, expected, tol=TOL):
    residual = float(np.max(np.abs(np.asarray(observed) - np.asarray(expected))))
    assert residual < tol, (observed, expected, residual)
    return residual


def transition(z0, z1, radius):
    h = abs(z1 - z0)
    theta = np.arccos(1 - h / (2 * radius))
    return s_pair((0, z0), 0.0, radius, np.copysign(theta, z1-z0))


def xyz(p, direction, profile):
    p, direction = np.asarray(p), np.asarray(direction)
    return np.column_stack((p + profile[:, :1] * direction, profile[:, 1]))


def crossing_window_rule(clearance, sagitta):
    """D56 exact branch for two orthogonal axis-aligned straight primitives."""
    return clearance + 2 * sagitta


@dataclass
class Projection:
    """Fixed orthographic camera. XY use one scale and z may be exaggerated."""
    azimuth: float
    elevation: float
    z_scale: float = 1.0
    z_origin: float = 0.0

    def __call__(self, points):
        x, y, z = np.moveaxis(np.asarray(points), -1, 0)
        a, e = self.azimuth, self.elevation
        return np.stack((cos(a)*x - sin(a)*y,
                         sin(e)*(sin(a)*x + cos(a)*y)
                         + cos(e)*self.z_scale*(z-self.z_origin)), axis=-1)
