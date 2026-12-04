"""Passive incoherent power on explicitly declared directed modal ports.

Matrices use [output, input]. Edges missing a coefficient use None. Omitted
edges are structural zeros only within a fully declared graph support.
"""
from collections import defaultdict, deque
from dataclasses import dataclass
from math import isfinite, nan

import numpy as np


BASIS_MODES = {
    "scalar3_fixed_pol": ("M0", "M1", "M2"),
    "vector6_pending_EH": ("V0", "V1", "V2", "V3", "V4", "V5"),
}


def nominal_propagation(length_mm, alpha_db_per_mm=0.005):
    length = np.asarray(length_mm, dtype=float)
    if np.any(~np.isfinite(length)) or np.any(length < 0):
        raise ValueError("expected finite nonnegative path length")
    if not isfinite(alpha_db_per_mm) or alpha_db_per_mm < 0:
        raise ValueError("expected finite nonnegative attenuation")
    return np.power(10.0, -alpha_db_per_mm * length / 10.0)


@dataclass(frozen=True)
class Port:
    route: str
    plane: str
    direction: int
    basis: str
    mode: str

    def __post_init__(self):
        if self.direction not in (-1, 1) or self.mode not in BASIS_MODES[self.basis]:
            raise ValueError("invalid modal port")


@dataclass(frozen=True)
class Edge:
    src: Port
    dst: Port
    power: float | None
    transfers: int


@dataclass(frozen=True)
class Response:
    # Shape: transfer order (0, 1, >=2), output. The total is columnwise.
    exact_power: np.ndarray
    valid: np.ndarray
    accepted_only: np.ndarray
    complete_total: np.ndarray
    tail_bound: float
    iterations: int
    numeric_status: str
    potential_unknown: np.ndarray


class Network:
    def __init__(self, edges, sinks, tolerance=1e-12):
        if not isfinite(tolerance) or not 0 < tolerance < 1:
            raise ValueError("invalid tolerance")
        self.tol = tolerance
        self.edges = defaultdict(list)
        self.sinks = tuple(sinks)
        self.sink_id = {port: i for i, port in enumerate(self.sinks)}
        if len(self.sink_id) != len(self.sinks):
            raise ValueError("duplicate output")
        coordinates = set()
        for edge in edges:
            if edge.src.basis != edge.dst.basis:
                raise ValueError("incompatible modal bases")
            if edge.src in self.sink_id or edge.transfers not in (0, 1):
                raise ValueError("invalid terminal or transfer count")
            if edge.transfers != int(edge.src.route != edge.dst.route):
                raise ValueError("transfer count must match the route change")
            if edge.power is not None and (not isfinite(edge.power) or not 0 <= edge.power <= 1):
                raise ValueError("expected nonnegative fractional linear power")
            coordinate = (edge.src, edge.dst)
            if coordinate in coordinates:
                raise ValueError("duplicate edge ownership")
            coordinates.add(coordinate)
            self.edges[edge.src].append(edge)
        self.residual = {}
        for port, outgoing in self.edges.items():
            known = sum(e.power for e in outgoing if e.power is not None)
            if known > 1 + self.tol:
                raise ValueError(f"nonpassive column {port}: {known}")
            self.residual[port] = {
                "unallocated_power": max(0.0, 1.0 - known),
                "column_complete_on_declared_support": all(e.power is not None for e in outgoing),
            }

    def _mask(self, source):
        tainted_outputs = np.zeros((3, len(self.sinks)), dtype=bool)
        agenda = deque([(source, 0, False)])
        visited = set(agenda)
        while agenda:
            port, order, tainted = agenda.popleft()
            if port in self.sink_id and tainted:
                tainted_outputs[order, self.sink_id[port]] = True
            for edge in self.edges.get(port, ()):
                if edge.power == 0:
                    continue
                next_state = (edge.dst, min(2, order + edge.transfers),
                              tainted or edge.power is None)
                if next_state not in visited:
                    visited.add(next_state)
                    agenda.append(next_state)
        return tainted_outputs

    def solve(self, source, max_steps=10000):
        if max_steps < 1:
            raise ValueError("max_steps must be positive")
        tainted = self._mask(source)
        sums = np.zeros((3, len(self.sinks)))
        frontier = {(source, 0): 1.0}
        tail = 1.0
        for step in range(1, max_steps + 1):
            following = defaultdict(float)
            for (port, order), power in frontier.items():
                if port in self.sink_id:
                    sums[order, self.sink_id[port]] += power
                    continue
                for edge in self.edges.get(port, ()):
                    if edge.power is None or edge.power == 0:
                        continue
                    following[edge.dst, min(2, order + edge.transfers)] += power * edge.power
            frontier = following
            tail = sum(frontier.values())
            if tail <= self.tol:
                break
        # Remaining modeled power bounds the accepted-only series truncation.
        # For a blocked recurrence, invalidate only outputs the live frontier
        # can reach in the corresponding transfer bucket.
        blocked = np.zeros_like(tainted)
        if tail > self.tol:
            queue = deque(frontier)
            seen = set(queue)
            while queue:
                port, order = queue.popleft()
                if port in self.sink_id:
                    blocked[order, self.sink_id[port]] = True
                for edge in self.edges.get(port, ()):
                    target = edge.dst, min(2, order + edge.transfers)
                    if edge.power and target not in seen:
                        seen.add(target)
                        queue.append(target)
        valid = ~(tainted | blocked)
        exact = np.where(valid, sums, nan)
        total = np.where(np.all(valid, axis=0), sums.sum(axis=0), nan)
        return Response(exact, valid, sums, total, tail, step,
                        "blocked_or_unconverged" if tail > self.tol else "accepted_paths_converged",
                        tainted)
