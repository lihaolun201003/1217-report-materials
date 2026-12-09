# -*- coding: utf-8 -*-
"""Radius-aware planar body router.

The router operates on ONE physical plane at a time and on the frozen body
tasks of that plane (see :mod:`vbr.tasks`).  It combines

* an exact candidate *stream*: every candidate is a rendered D56 chain whose two
  end poses are closed to 1e-7 mm and whose tangent continuity is exact
  (the move grammar of :mod:`vbr.patterns`);
* the frozen strict D56 same-plane legality gate
  (``four_side_1024.d56.index.D56Index``, the very index that defines the
  published 1283-crossing metric), optionally with a minimum crossing angle
  (15/30/45/60 deg experiments);
* a composite candidate score (crossings, small-angle crossings, length,
  cumulative bend angle, radius, occupancy, blocking) so a larger radius is
  never assumed to be automatically better;
* a deterministic greedy placement, a bounded rip-up-and-reroute loop and a
  crossing-aware polish pass, all with an explicit, counted evaluation budget.

Every experiment in this study runs the same engine; only the radius policy
changes.  That is what makes the R15 control and the variable-radius runs
comparable.
"""
from __future__ import annotations

import math
import time
from collections import Counter, OrderedDict

from four_side_1024.d56.index import D56Index
from four_side_1024.d56.index import prepare as d56_prepare

from . import geometry as G
from . import patterns as P


#: per-plane cache of the FROZEN transition obstacle grid (transitions are frozen
#: by the experiment contract, so the grid is identical for every arm and seed)
_OBSTACLE_CACHE = {}


def obstacle_grid(contract, z_mm):
    key = round(float(z_mm), 9)
    grid = _OBSTACLE_CACHE.get(key)
    if grid is None:
        from . import tasks as T
        grid = G.TransitionObstacleGrid(T.transition_samples(contract), z_mm)
        _OBSTACLE_CACHE[key] = grid
    return grid


# ---------------------------------------------------------------------------
# scoring
# ---------------------------------------------------------------------------
DEFAULT_SCORE = dict(
    crossing=10.0,            # per same-plane crossing event (dominant term)
    small_angle=0.05,         # per degree of deficit below theta_ref
    length=0.02,              # per mm
    sweep=0.2,                # per radian of cumulative |bend|
    radius=0.1,               # (15 / R) penalty, normalised so R15 -> 0.1
    occupancy=0.0002,         # per mm^2 of bounding-box area
    blocking=0.05,            # per placed route whose bbox overlaps
    theta_ref=45.0,
)

#: LRU cache of generated candidates.  Candidate GEOMETRY is independent of the
#: current layout, so the same (policy, task) candidate stream is reused across
#: local-search rounds and across paired random seeds.  Insertion order of the
#: stream is deterministic, so cross-seed reuse is exact.
_CANDIDATE_CACHE = OrderedDict()
_CANDIDATE_CACHE_LIMIT = 3000


def candidate_metrics(prims, crossings, blockers, theta_ref=45.0):
    metrics = P.chain_metrics(prims)
    bbox = G.chain_bbox(prims)
    area = max(0.0, (bbox[2] - bbox[0]) * (bbox[3] - bbox[1]))
    deficit = 0.0
    small = 0
    for crossing in crossings:
        angle = float(crossing.get('angle_deg', 90.0))
        if angle < theta_ref:
            deficit += (theta_ref - angle)
            small += 1
    radius = metrics['min_radius_mm'] or 15.0
    return dict(
        crossings=len(crossings),
        small_angle_crossings=small,
        small_angle_deficit_deg=deficit,
        length_mm=metrics['length_mm'],
        cumulative_abs_sweep_rad=metrics['cumulative_abs_sweep_rad'],
        j_kappa=metrics['j_kappa'],
        n_arcs=metrics['n_arcs'],
        n_lines=metrics['n_lines'],
        min_radius_mm=radius,
        arc_radii_mm=metrics['arc_radii_mm'],
        occupancy_mm2=area,
        blocking=blockers,
    )


def score_of(metrics, weights=None):
    w = dict(DEFAULT_SCORE)
    if weights:
        w.update(weights)
    radius = max(1e-9, float(metrics['min_radius_mm'] or 15.0))
    return (w['crossing'] * metrics['crossings']
            + w['small_angle'] * metrics['small_angle_deficit_deg']
            + w['length'] * metrics['length_mm']
            + w['sweep'] * metrics['cumulative_abs_sweep_rad']
            + w['radius'] * (15.0 / radius)
            + w['occupancy'] * metrics['occupancy_mm2']
            + w['blocking'] * metrics['blocking'])


# ---------------------------------------------------------------------------
# radius policies
# ---------------------------------------------------------------------------
class RadiusPolicy:
    """Base candidate stream: a fixed radius for every arc of every body."""

    name = 'fixed'
    description = 'all arcs at one fixed radius'
    #: candidate geometry may be cached across seeds / local-search rounds
    cacheable = True

    def __init__(self, radius, **options):
        self.radius = float(radius)
        self.options = dict(options)

    def radius_choices(self, task, context=None):
        return [self.radius]

    def describe(self):
        return dict(policy=self.name, radius_mm=self.radius,
                    description=self.description, **self.options)


class FixedRadiusPolicy(RadiusPolicy):
    name = 'fixed_radius'


class BigFirstFallbackPolicy(RadiusPolicy):
    """V1: try the largest radius first, step down to the minimum radius."""

    name = 'v1_big_first_fallback'

    def __init__(self, radii, **options):
        self.radii = sorted({float(r) for r in radii}, reverse=True)
        self.radius = self.radii[0]
        self.options = dict(options)

    def radius_choices(self, task, context=None):
        return list(self.radii)

    def describe(self):
        return dict(policy=self.name, radius_order_mm=self.radii,
                    description='largest radius first, step down to 15 mm on '
                                'geometric infeasibility')


class MultiRadiusPolicy(RadiusPolicy):
    """V2: evaluate every legal candidate of every radius jointly."""

    name = 'v2_multi_radius_scored'

    def __init__(self, radii, **options):
        self.radii = sorted({float(r) for r in radii})
        self.radius = self.radii[-1]
        self.options = dict(options)

    def radius_choices(self, task, context=None):
        return list(self.radii)

    def describe(self):
        return dict(policy=self.name, radius_candidates_mm=self.radii,
                    description='all radii evaluated jointly with the composite '
                                'score; larger radius is not assumed better')


class PerRouteAdaptivePolicy(RadiusPolicy):
    """V3: a per-route radius chosen from local density / route class."""

    name = 'v3_per_route_adaptive'

    def __init__(self, radii, **options):
        self.radii = sorted({float(r) for r in radii})
        self.radius = self.radii[0]
        self.options = dict(options)

    def radius_for(self, task):
        density = float(task.get('_density') or 0.0)
        span = math.dist(task['A'], task['B'])
        if density >= 6.0 or span < 20.0:
            return self.radii[0]
        if density >= 3.0:
            return self.radii[min(1, len(self.radii) - 1)]
        return self.radii[min(len(self.radii) - 1, 3)] \
            if len(self.radii) > 3 else self.radii[-1]

    def radius_choices(self, task, context=None):
        chosen = self.radius_for(task)
        # allow the fallback ladder below the chosen radius only
        return [r for r in self.radii if r <= chosen] or [self.radii[0]]

    def describe(self):
        return dict(policy=self.name, radius_candidates_mm=self.radii,
                    description='per-route radius from local route density and '
                                'connection span; fallback ladder downwards')


class PerSegmentAdaptivePolicy(RadiusPolicy):
    """V4: different arcs of ONE body may use different radii (>= 15 mm)."""

    name = 'v4_per_segment_adaptive'

    def __init__(self, radii, **options):
        self.radii = sorted({float(r) for r in radii})
        self.radius = self.radii[-1]
        self.options = dict(options)

    def segment_assignments(self, task, pattern):
        """Radius assignment per non-straight move of one pattern."""
        arc_positions = [i for i, move in enumerate(pattern) if move[0] != 'L']
        if not arc_positions:
            return []
        assignments = []
        big = self.radii[-1]
        small = self.radii[0]
        mid = self.radii[len(self.radii) // 2]
        # 1) uniform big / uniform mid / uniform small
        for value in (big, mid, small):
            assignments.append({index: value for index in arc_positions})
        # 2) alternating big/small along the body
        if len(arc_positions) >= 2:
            first_big = {index: (big if k % 2 == 0 else small)
                         for k, index in enumerate(arc_positions)}
            first_small = {index: (small if k % 2 == 0 else big)
                           for k, index in enumerate(arc_positions)}
            assignments.extend([first_big, first_small])
        # 3) only the largest arc group enlarged, the rest at 15 mm
        if len(arc_positions) >= 2:
            for index in arc_positions:
                assignment = {other: small for other in arc_positions}
                assignment[index] = big
                assignments.append(assignment)
        return assignments

    def describe(self):
        return dict(policy=self.name, radius_candidates_mm=self.radii,
                    description='per-arc radius inside one body; adjacent arcs '
                                'stay tangent by construction')


class ContinuousPolicy(RadiusPolicy):
    """V5: continuous radius search (coarse scan + local refinement)."""

    name = 'v5_continuous'
    cacheable = False

    def __init__(self, radii, refine_steps=2, step=1.25, **options):
        self.radii = sorted({float(r) for r in radii})
        self.radius = self.radii[-1]
        self.refine_steps = int(refine_steps)
        self.step = float(step)
        self.options = dict(options, refine_steps=self.refine_steps,
                            refine_step_mm=self.step)

    def radius_choices(self, task, context=None):
        sampled = sorted({round(r, 6) for r in self.radii})
        best = context.get('best_radius') if context else None
        if best:
            lo = max(15.0, best - self.refine_steps * self.step)
            hi = best + self.refine_steps * self.step
            count = int(round((hi - lo) / self.step)) + 1
            sampled = sorted(set(sampled) | {round(lo + k * self.step, 6)
                                             for k in range(count)})
        return [r for r in sampled if r >= 15.0]

    def describe(self):
        return dict(policy=self.name, coarse_radii_mm=self.radii,
                    refine_steps=self.refine_steps,
                    refine_step_mm=self.step,
                    description='coarse radius scan + local refinement; the '
                                'actual evaluation count is recorded')


class FrozenPolicy(RadiusPolicy):
    """Control: keep the frozen geometry (only legal at the frozen radius)."""

    name = 'frozen_baseline'

    def __init__(self, **options):
        self.radius = 15.0
        self.options = dict(options)

    def radius_choices(self, task, context=None):
        return [15.0]

    def describe(self):
        return dict(policy=self.name, radius_mm=15.0,
                    description='frozen G4 baseline geometry (no re-routing)')


# ---------------------------------------------------------------------------
# router
# ---------------------------------------------------------------------------
class PlaneRouter:
    """Route the movable planar bodies of one physical plane."""

    def __init__(self, plane, contract, policy, weights=None,
                 min_cross_angle_deg=None, budget=240, max_patterns=90,
                 max_groups=4, shift_ladder=(0.25, 0.5, 0.8, 1.2, 1.6),
                 min_radius_mm=None, structure_filter=None):
        self.plane = plane
        self.z_mm = float(plane['z_mm'])
        self.contract = contract
        self.policy = policy
        self.weights = dict(DEFAULT_SCORE)
        if weights:
            self.weights.update(weights)
        self.min_cross_angle_deg = (contract['min_cross_angle_deg']
                                    if min_cross_angle_deg is None
                                    else float(min_cross_angle_deg))
        self.min_radius_mm = (contract['min_bend_radius_mm']
                              if min_radius_mm is None else float(min_radius_mm))
        self.budget = int(budget)
        self.max_patterns = int(max_patterns)
        self.max_groups = int(max_groups)
        self.shift_ladder = tuple(shift_ladder)
        self.structure_filter = structure_filter
        self.width = contract['width_mm']
        self.gap = contract['edge_gap_mm']
        self.sagitta = contract['sagitta_mm']
        self.board = contract['board_mm']
        self.index = D56Index(width=self.width, gap=self.gap,
                              sagitta=self.sagitta,
                              min_cross_angle_deg=self.min_cross_angle_deg,
                              crossing_policy='strict')
        self.tasks = OrderedDict((task['key'], task) for task in plane['tasks'])
        self.cacheable = bool(getattr(policy, 'cacheable', True))
        self.obstacles = obstacle_grid(contract, self.z_mm)
        self.frozen_keys = []
        for part in plane['frozen']:
            prepared = d56_prepare(part['primitives'])
            self.index.add(part['key'], prepared)
            self.frozen_keys.append(part['key'])
        self.placed = OrderedDict()          # key -> primitives
        self.meta = OrderedDict()            # key -> placement record
        self.failed = OrderedDict()          # key -> failure record
        self.radius_context = {}             # key -> best radius so far (V5)
        self.counters = Counter()
        self.seconds = 0.0

    # -- index helpers ---------------------------------------------------
    def _add(self, key, prims):
        self.index.add(key, d56_prepare(prims))
        self.placed[key] = prims

    def _remove(self, key):
        if key in self.placed:
            self.index.remove(key)
            self.placed.pop(key, None)

    def check(self, prims, exclude=()):
        prepared = d56_prepare(prims)
        evaluation = self.index.evaluate(prepared, exclude=tuple(exclude) + ())
        return evaluation

    def _blocking_count(self, prims, exclude_key=None):
        box = G.chain_bbox(prims)
        count = 0
        for key, other in self.placed.items():
            if exclude_key is not None and key == exclude_key:
                continue
            if G.bbox_gap(box, G.chain_bbox(other)) <= 0.0:
                count += 1
        return count

    # -- candidate stream -------------------------------------------------
    def _cache_key(self, task):
        if not self.cacheable:
            return None
        describe = self.policy.describe()
        return (describe.get('policy'), repr(sorted(
            (str(k), v) for k, v in describe.items() if k != 'description')),
                self.min_radius_mm, self.max_groups, self.budget,
                tuple(self.shift_ladder), self.structure_filter, task['key'])

    def candidates(self, task):
        key = self._cache_key(task)
        if key is not None:
            cached = _CANDIDATE_CACHE.get(key)
            if cached is not None:
                _CANDIDATE_CACHE.move_to_end(key)
                for record in cached:
                    yield record
                return
        stream = list(self._candidates_uncached(task))
        if key is not None:
            _CANDIDATE_CACHE[key] = stream
            while len(_CANDIDATE_CACHE) > _CANDIDATE_CACHE_LIMIT:
                _CANDIDATE_CACHE.popitem(last=False)
        for record in stream:
            yield record

    def _candidates_uncached(self, task):
        """Yield candidate records for one task.

        The stream is deterministic.  It contains, in order:

        1. the frozen topology re-solved at each candidate radius (the
           "same shape family, larger radius" candidate),
        2. the frozen primitives themselves (only exactly legal at R=15),
        3. generalised move patterns from the grammar, simplest first.
        """
        radii = [r for r in self.policy.radius_choices(
                     task, {'best_radius': self.radius_context.get(task['key'])})
                 if r >= self.min_radius_mm - 1e-9]
        if not radii:
            radii = [self.min_radius_mm]
        emitted = 0
        attempts = 0
        attempt_cap = max(48, self.budget * 4)
        start = task['A']
        heading0 = task['dA']
        target = task['B']
        heading1 = task['end_direction']
        net_turn = math.atan2(
            heading0[0] * heading1[1] - heading0[1] * heading1[0],
            heading0[0] * heading1[0] + heading0[1] * heading1[1])
        budget = self.budget

        # 1) frozen topology, re-solved at each radius
        frozen_pattern = task.get('frozen_pattern')
        frozen_lengths = task.get('frozen_lengths') or None
        segment_policy = hasattr(self.policy, 'segment_assignments')
        if frozen_pattern is not None and structure_allowed(
                self.structure_filter, pattern=frozen_pattern):
            plan = [(radius, self._uniform_groups(frozen_pattern, radius))
                    for radius in radii]
            if segment_policy:
                for assignment in self.policy.segment_assignments(
                        task, frozen_pattern):
                    if not assignment:
                        continue
                    plan.append((max(assignment.values()), assignment))
            for scalar_radius, group_radii in plan:
                attempts += 1
                solved, info = P.solve_pattern(
                    frozen_pattern, start, heading0, target, heading1,
                    scalar_radius, group_radii=group_radii,
                    preference=frozen_lengths)
                if solved is None:
                    continue
                prims = P.render(frozen_pattern, start, heading0, solved,
                                 scalar_radius, group_radii=group_radii)
                if prims is None or not prims:
                    continue
                used = sorted({round(float(r), 6)
                               for r in group_radii.values()})
                record = self._finish_candidate(
                    task, prims, dict(pattern_tag='frozen_topology',
                                      pattern=P.pattern_signature(frozen_pattern),
                                      radii_used=used, solve=info,
                                      structure='frozen_topology'))
                emitted += 1
                yield record
                if emitted >= budget:
                    return
        # 2) frozen primitives untouched (the R15 control candidate)
        if task.get('poses_match_frozen', True) and \
                structure_allowed(self.structure_filter,
                                  prims=task.get('frozen_primitives')) and \
                any(abs(radius - self.min_radius_mm) < 1e-9 for radius in radii):
            frozen_prims = task.get('frozen_primitives')
            if frozen_prims:
                record = self._finish_candidate(
                    task, frozen_prims, dict(pattern_tag='frozen_geometry',
                                             pattern='frozen',
                                             radii_used=[self.min_radius_mm],
                                             solve=None,
                                             structure='frozen_geometry'))
                emitted += 1
                yield record
                if emitted >= budget:
                    return

        # 3) generalised patterns
        for pattern_groups in P.patterns_for_turn(net_turn, self.max_groups):
            if attempts >= attempt_cap:
                return
            if pattern_groups and any(
                    group.startswith('h') or group.startswith('x')
                    for group in pattern_groups) and len(pattern_groups) > 2:
                continue        # avoid absurd 4-group half-turn chains
            base_pattern = P.build_pattern(pattern_groups, shift_value=0.0)
            shift_positions = P.shift_slots(base_pattern)
            if not structure_allowed(self.structure_filter, pattern=base_pattern):
                continue
            shift_options = [None]
            if shift_positions:
                shift_options = []
                for magnitude in self.shift_ladder:
                    value = magnitude * float(max(radii))
                    option = []
                    for index in shift_positions:
                        sign = 1.0 if base_pattern[index][1] >= 0 else -1.0
                        option.append((index, sign * value))
                    shift_options.append(option)
            for shift_option in shift_options:
                pattern = [list(move) for move in base_pattern]
                if shift_option:
                    for index, value in shift_option:
                        pattern[index] = ['S', value]
                pattern = [tuple(move) for move in pattern]
                if segment_policy:
                    assignments = self.policy.segment_assignments(task, pattern)
                    variants = [(max(assignment.values())
                                 if assignment else self.min_radius_mm,
                                 assignment) for assignment in assignments]
                else:
                    variants = [(radius, self._uniform_groups(pattern, radius))
                                for radius in radii]
                for scalar_radius, group_radii in variants:
                    if emitted >= budget or attempts >= attempt_cap:
                        return
                    attempts += 1
                    solved, info = P.solve_pattern(
                        pattern, start, heading0, target, heading1,
                        scalar_radius, group_radii=group_radii,
                        preference=None)
                    if solved is None:
                        continue
                    prims = P.render(pattern, start, heading0, solved,
                                     scalar_radius, group_radii=group_radii)
                    if prims is None or not prims:
                        continue
                    tag = P.pattern_signature(pattern)
                    used = sorted({round(float(r), 6)
                                   for r in group_radii.values()}) \
                        if group_radii else [scalar_radius]
                    emitted += 1
                    yield self._finish_candidate(
                        task, prims, dict(pattern_tag='grammar',
                                         pattern=tag,
                                         radii_used=used, solve=info,
                                         structure=_structure_class(pattern)))

    def _uniform_groups(self, pattern, radius):
        return {index: float(radius) for index, move in enumerate(pattern)
                if move[0] != 'L'}

    def _finish_candidate(self, task, prims, meta):
        errors = G.chain_errors(
            prims, start=task['A'], start_dir=task['dA'],
            end=task['B'], end_dir=task['end_direction'],
            radius_min=self.min_radius_mm, board=self.board)
        meta['render_errors'] = errors
        return dict(primitives=prims, meta=meta)

    # -- evaluation -------------------------------------------------------
    def evaluate(self, task, prims):
        """Full legality + score of one candidate."""
        evaluation = self.check(prims, exclude=(task['key'],))
        self.counters['d56_evaluations'] += 1
        return evaluation

    def try_place(self, task, choose='best', score_weights=None,
                  acceptance=None, pool=32):
        """Generate/evaluate candidates for one task and commit the best one.

        ``pool`` bounds how many legal candidates are scored before the best is
        committed (the candidate stream itself is bounded by ``budget``).  The
        number of D56 evaluations actually performed is counted in
        ``self.counters['d56_evaluations']``.
        """
        best = None
        rejected = Counter()
        evaluated = 0
        legal = 0
        for candidate in self.candidates(task):
            meta = candidate['meta']
            if meta['render_errors']:
                rejected[meta['render_errors'][0].split(':')[0]] += 1
                continue
            evaluated += 1
            prims = candidate['primitives']
            ok3d, blockers3d = self.obstacles.check(prims, task['route_id'])
            if not ok3d:
                rejected['transition_3d_clearance'] += 1
                continue
            crossing_eval = self.evaluate(task, prims)
            if not crossing_eval.valid:
                rejected[crossing_eval.reason or 'invalid'] += 1
                continue
            legal += 1
            blockers = self._blocking_count(prims, exclude_key=task['key'])
            metrics = candidate_metrics(prims, crossing_eval.crossings,
                                        blockers, self.weights['theta_ref'])
            score = score_of(metrics, score_weights or self.weights)
            record = dict(key=task['key'], route_id=task['route_id'],
                          primitives=prims,
                          meta=dict(meta, score=score, metrics=metrics,
                                    family='radius_body'))
            if acceptance is not None and not acceptance(record, best):
                rejected['acceptance'] += 1
                continue
            if choose == 'first':
                best = record
                break
            if best is None or record['meta']['score'] < best['meta']['score'] - 1e-12:
                best = record
            if legal >= int(pool):
                break
        self.counters['candidates_generated'] += evaluated
        self.counters['legal_candidates'] += legal
        if best is None:
            self.failed[task['key']] = dict(
                key=task['key'], route_id=task['route_id'],
                reason=_primary_reason(rejected),
                evaluated=evaluated,
                rejection_counts={str(k): int(v) for k, v in rejected.items()})
            return None
        self._remove(task['key'])
        self._add(task['key'], best['primitives'])
        self.meta[task['key']] = best['meta']
        self.failed.pop(task['key'], None)
        radii_used = best['meta'].get('radii_used') or []
        if radii_used:
            self.radius_context[task['key']] = max(radii_used)
        return best

    # -- ordering ---------------------------------------------------------
    def order(self, seed=0):
        """Deterministic difficulty order (most interfering first)."""
        boxes = {}
        for key, task in self.tasks.items():
            reference = (task.get('reference_primitives')
                         or task.get('frozen_primitives'))
            boxes[key] = G.chain_bbox(reference)
        keys = sorted(self.tasks)
        interference = {}
        for key in keys:
            count = 0
            for other in keys:
                if other == key:
                    continue
                if G.bbox_gap(boxes[key], boxes[other]) <= 0.0:
                    count += 1
            interference[key] = count
        jitter = _stable_jitter(seed)

        def sort_key(key):
            task = self.tasks[key]
            hard = interference[key]
            arc = len(task.get('frozen_pattern') or ())
            return (-hard, -arc, jitter(key), key)

        return sorted(keys, key=sort_key)

    # -- main loops -------------------------------------------------------
    def run_greedy(self, seed=0, log=None):
        started = time.time()
        for key in self.order(seed):
            self.try_place(self.tasks[key], choose='best')
        self.seconds += time.time() - started
        if log:
            log(f'[router] z={self.z_mm:+.3f} greedy placed '
                f'{len(self.placed)}/{len(self.tasks)}')
        return self.result()

    def run_polish(self, rounds=2, top_k=24, seed=0, log=None):
        """Crossing-aware rip-up/reroute on the highest-crossing routes."""
        started = time.time()
        for round_index in range(int(rounds)):
            burden = self.crossing_burden()
            order = sorted(self.placed, key=lambda key: (-burden.get(key, 0), key))
            improved = 0
            for key in order[:int(top_k)]:
                if key not in self.placed:
                    continue
                old_prims = self.placed[key]
                old_eval = self.check(old_prims, exclude=(key,))
                old_metrics = candidate_metrics(old_prims, old_eval.crossings,
                                                self._blocking_count(old_prims),
                                                self.weights['theta_ref'])
                old_score = score_of(old_metrics, self.weights)
                self._remove(key)
                record = self.try_place(
                    self.tasks[key], choose='best',
                    acceptance=lambda record, best: record['meta']['score']
                    < old_score - 1e-12)
                if record is not None and record['meta']['score'] < old_score - 1e-12:
                    improved += 1
                else:
                    self._remove(key)
                    self._add(key, old_prims)
                    self.meta[key] = dict(pattern_tag='keep', score=old_score,
                                          metrics=old_metrics)
            if log:
                log(f'[router] z={self.z_mm:+.3f} polish round {round_index}: '
                    f'improved={improved}')
            if improved == 0:
                break
        self.seconds += time.time() - started
        return self.result()

    def run_from_scratch(self, seed=0, polish_rounds=2, top_k=24, log=None):
        """Full greedy placement followed by crossing-aware polish."""
        started = time.time()
        self.run_greedy(seed=seed, log=log)
        if polish_rounds:
            self.run_polish(rounds=polish_rounds, top_k=top_k, seed=seed,
                            log=log)
        self.seconds = time.time() - started
        return self.result()

    def seed_frozen(self):
        """Place the frozen geometry of every task (the R15 control start)."""
        for key in sorted(self.tasks):
            task = self.tasks[key]
            if key in self.placed:
                continue
            self._add(key, task['frozen_primitives'])
            prims = task['frozen_primitives']
            self.meta[key] = dict(pattern_tag='frozen',
                                  radii_used=[self.contract['frozen_radius_mm']],
                                  metrics=P.chain_metrics(prims))
        return self.result()

    def run_local_search(self, rounds=2, top_k=None, seed=0, pool=32,
                         log=None):
        """Equal-budget local search from the current layout.

        Each move rips up one body, re-generates the policy's candidates,
        scores them against the *rest* of the current layout and accepts the
        best one if and only if the composite score improves.  The frozen
        geometry is always part of the candidate stream when its radius is
        among the policy's radii, so a run can never do worse than its start.
        """
        started = time.time()
        jitter = _stable_jitter(seed)
        for round_index in range(int(rounds)):
            burden = self.crossing_burden()
            keys = sorted(self.placed, key=lambda key: (-burden.get(key, 0),
                                                        jitter(key), key))
            if top_k is not None:
                keys = keys[:int(top_k)]
            improved = 0
            for key in keys:
                if key not in self.placed:
                    continue
                old_prims = self.placed[key]
                old_eval = self.check(old_prims, exclude=(key,))
                old_metrics = candidate_metrics(
                    old_prims, old_eval.crossings,
                    self._blocking_count(old_prims, exclude_key=key),
                    self.weights['theta_ref'])
                old_score = score_of(old_metrics, self.weights)
                self._remove(key)
                record = self.try_place(
                    self.tasks[key], choose='best', pool=pool,
                    acceptance=lambda record, best: record['meta']['score']
                    < old_score - 1e-12)
                if record is not None and \
                        record['meta']['score'] < old_score - 1e-12:
                    improved += 1
                else:
                    self.failed.pop(key, None)
                    self._remove(key)
                    self._add(key, old_prims)
                    self.meta[key] = dict(pattern_tag='keep', score=old_score,
                                          metrics=old_metrics)
            self.counters['local_search_improved'] += improved
            if log:
                log(f'[router] z={self.z_mm:+.3f} local search round '
                    f'{round_index}: improved={improved}')
            if improved == 0:
                break
        self.seconds += time.time() - started
        return self.result()

    def run_best_effort(self, config, seed=0, log=None):
        """Start from the frozen layout and run the policy local search."""
        self.seed_frozen()
        return self.run_local_search(
            rounds=int(config.get('polish_rounds', 2)),
            top_k=config.get('top_k'), seed=seed,
            pool=int(config.get('pool', 32)), log=log)

    def seed_by_rescale(self, radius, seed=0):
        """Initialise a layout by re-solving the frozen topology at ``radius``.

        Used when the frozen geometry cannot be kept (E4: the body landing pose
        changed with the new layer assignment).  Bodies whose rescaled geometry
        is infeasible or illegal stay unplaced and are routed by the policy
        afterwards.
        """
        placed = 0
        for key in self.order(seed):
            task = self.tasks[key]
            prims, _reason = self.rescale_candidate(task, radius)
            if prims is None:
                continue
            evaluation = self.check(prims, exclude=(key,))
            if not evaluation.valid:
                continue
            ok3d, _blockers3d = self.obstacles.check(prims, task['route_id'])
            if not ok3d:
                continue
            self._add(key, prims)
            self.meta[key] = dict(pattern_tag='rescaled_frozen_topology',
                                  radii_used=[radius], score=None,
                                  metrics=P.chain_metrics(prims))
            placed += 1
        self.counters['seed_rescaled'] += placed
        return placed

    def run_init_then_search(self, config, seed=0, log=None):
        """E4 protocol: rescale-seeded start, then the policy local search."""
        radius = float(config.get('seed_radius_mm', self.contract[
            'frozen_radius_mm']))
        self.seed_by_rescale(radius, seed)
        for key in self.order(seed):
            if key in self.placed:
                continue
            self.try_place(self.tasks[key], choose='best',
                           pool=int(config.get('pool', 32)))
        return self.run_local_search(
            rounds=int(config.get('polish_rounds', 2)),
            top_k=config.get('top_k'), seed=seed,
            pool=int(config.get('pool', 32)), log=log)

    # -- frozen-topology radius rescale + minimal repair -------------------
    def rescale_candidate(self, task, radius):
        """Re-solve the FROZEN topology at ``radius`` (exact control at R=15)."""
        frozen_pattern = task.get('frozen_pattern')
        if frozen_pattern is None:
            return None, 'no_frozen_pattern'
        group_radii = self._uniform_groups(frozen_pattern, radius)
        solved, info = P.solve_pattern(
            frozen_pattern, task['A'], task['dA'], task['B'],
            task['end_direction'], radius, group_radii=group_radii,
            preference=task.get('frozen_lengths'))
        if solved is None:
            return None, str(info)
        prims = P.render(frozen_pattern, task['A'], task['dA'], solved,
                         radius, group_radii=group_radii)
        if not prims:
            return None, 'render_empty'
        errors = G.chain_errors(
            prims, start=task['A'], start_dir=task['dA'],
            end=task['B'], end_dir=task['end_direction'],
            radius_min=self.min_radius_mm, board=self.board)
        if errors:
            return None, errors[0].split(':')[0]
        return prims, None

    def run_rescale(self, radius, repair=True, seed=0, log=None):
        """Enlarge the frozen topology to ``radius`` and repair what breaks.

        This is the protocol of the fixed-radius sweep: the ONLY intended change
        is the arc radius, so every body that can keep its frozen topology is
        kept; bodies whose rescaled geometry becomes infeasible or illegal are
        re-routed at the SAME radius (never silently falling back to 15 mm).
        """
        started = time.time()
        repair_list = []
        reasons = Counter()
        order = self.order(seed)
        replaced = 0
        for key in order:
            task = self.tasks[key]
            prims, reason = self.rescale_candidate(task, radius)
            if prims is None:
                reasons[reason] += 1
                repair_list.append(key)
                continue
            evaluation = self.check(prims, exclude=(key,))
            if not evaluation.valid:
                reasons[evaluation.reason or 'invalid'] += 1
                repair_list.append(key)
                continue
            ok3d, _blockers3d = self.obstacles.check(prims, task['route_id'])
            if not ok3d:
                reasons['transition_3d_clearance'] += 1
                repair_list.append(key)
                continue
            self._add(key, prims)
            self.meta[key] = dict(pattern_tag='rescaled_frozen_topology',
                                  radii_used=[radius], score=None,
                                  metrics=P.chain_metrics(prims), replaced=False)
        rescaled = len(self.placed)
        repaired = 0
        repair_failed = 0
        if repair:
            for key in repair_list:
                record = self.try_place(self.tasks[key], choose='best', pool=48)
                if record is None:
                    repair_failed += 1
                else:
                    repaired += 1
                    replaced += 1
        else:
            for key in repair_list:
                self.failed[key] = dict(key=key,
                                        route_id=self.tasks[key]['route_id'],
                                        reason=reasons.get('needs_repair')
                                        or 'rescale_infeasible',
                                        evaluated=0, rejection_counts={})
            repair_failed = len(repair_list)
        self.counters['rescale_ok'] += rescaled
        self.counters['rescale_repaired'] += repaired
        self.counters['rescale_failed'] += repair_failed
        self.counters['rescale_reasons'] = dict(reasons)
        self.seconds = time.time() - started
        result = self.result()
        result['rescale'] = dict(
            radius_mm=float(radius),
            rescaled_bodies=rescaled,
            repaired_bodies=repaired,
            failed_bodies=repair_failed,
            repair_required=len(repair_list),
            reasons=dict(reasons))
        return result

    def violating_keys(self, theta_deg):
        """Placed bodies involved in a same-plane crossing below ``theta_deg``.

        This is deliberately computed with the INDEPENDENT analytic crossing
        routine (``vbr.geometry.crossings_between``), never with the constrained
        D56 index: that index rejects a sub-threshold crossing as
        ``tangent_touch`` and returns no crossing record, so using it for
        violation detection would silently report "no violation" and the repair
        would never rip anything up.
        """
        keys = sorted(self.placed)
        boxes = {key: G.chain_bbox(self.placed[key]) for key in keys}
        violating = set()
        detail = []
        for i, key_a in enumerate(keys):
            for key_b in keys[i + 1:]:
                if G.bbox_gap(boxes[key_a], boxes[key_b]) > 1e-6:
                    continue
                hits = G.crossings_between(self.placed[key_a],
                                           self.placed[key_b])
                seen = []
                for hit in hits:
                    if hit['tangent']:
                        continue
                    if any(abs(hit['x'] - other['x']) < 1e-6 and
                           abs(hit['y'] - other['y']) < 1e-6 for other in seen):
                        continue
                    seen.append(hit)
                    if hit['angle_deg'] < float(theta_deg) - 1e-9:
                        violating.add(key_a)
                        violating.add(key_b)
                        detail.append(dict(key_a=key_a, key_b=key_b,
                                           x=hit['x'], y=hit['y'],
                                           angle_deg=hit['angle_deg']))
        return violating, detail

    def run_angle_repair(self, rounds=2, top_k=None, seed=0, pool=32,
                         log=None, theta_deg=45.0):
        """Make an existing layout satisfy a minimum crossing angle.

        The frozen baseline is only legal at the historical 5 deg gate, so a
        45 deg experiment starts by ripping up EVERY route involved in a
        crossing below the new gate (detected independently) and re-routing it
        with the constrained index; the same-budget local search then continues.
        Routes that cannot be re-placed are reported as failures (never silently
        kept).
        """
        started = time.time()
        self.seed_frozen()
        violating, detail = self.violating_keys(theta_deg)
        self.counters['angle_violating_crossings_detected'] += len(detail)
        for key in sorted(violating):
            self._remove(key)
        self.counters['angle_violating_routes_ripped'] += len(violating)
        if log:
            log(f'[router] z={self.z_mm:+.3f} angle repair: {len(detail)} '
                f'sub-{theta_deg:g} deg crossings, ripped {len(violating)} '
                f'routes')
        order = self.order(seed)
        for key in order:
            if key in self.placed:
                continue
            self.try_place(self.tasks[key], choose='best', pool=pool)
        self.seconds += time.time() - started
        if rounds:
            self.run_local_search(rounds=rounds, top_k=top_k, seed=seed,
                                  pool=pool, log=log)
        return self.result()

    def crossing_burden(self):
        burden = Counter()
        for key in self.placed:
            evaluation = self.check(self.placed[key], exclude=(key,))
            for crossing in evaluation.crossings:
                burden[key] += 1
        return burden

    def result(self):
        crossings = Counter()
        events = 0
        for key in self.placed:
            evaluation = self.check(self.placed[key], exclude=(key,))
            events += len(evaluation.crossings)
            for crossing in evaluation.crossings:
                other = int(crossing['other'])
                crossings[key] += 1
        routed = len(self.placed)
        return dict(
            z_mm=self.z_mm,
            tasks=len(self.tasks),
            routed=routed,
            failed=len(self.tasks) - routed,
            failed_records=list(self.failed.values()),
            crossings=events // 2,
            crossings_by_route=dict(crossings),
            placed=OrderedDict(self.placed),
            meta=OrderedDict(self.meta),
            counters=dict(self.counters),
            seconds=self.seconds,
            min_cross_angle_deg=self.min_cross_angle_deg,
            policy=self.policy.describe(),
        )


def _stable_jitter(seed):
    import hashlib

    def jitter(key):
        if not seed:
            return 0
        raw = f'{int(seed)}:{int(key)}'.encode('utf-8')
        return int(hashlib.sha1(raw).hexdigest()[:10], 16)
    return jitter


def _primary_reason(rejected):
    if not rejected:
        return 'no_candidate_generated'
    order = ('closure_overdetermined', 'negative_straight_length',
             'short_s_infeasible', 'outside_board', 'self_intersection',
             'radius_below_min', 'spacing', 'overlap', 'tangent_touch',
             'crossing_window_overlap', 'endpoint_touch', 'double_cross',
             'acceptance')
    for key in order:
        if rejected.get(key):
            return key
    return str(max(rejected.items(), key=lambda item: item[1])[0])


def _structure_class(pattern):
    arcs = P.pattern_arc_count(pattern)
    if arcs == 0:
        return 'straight'
    if arcs == 1:
        return 'single_arc'
    if arcs == 2:
        return 'double_arc'
    return 'multi_arc'


def _class_of_chain(prims):
    arcs = [prim for prim in prims if prim['kind'] == 'arc']
    if not arcs:
        return 'straight'
    if len(arcs) == 1:
        return 'single_arc'
    if len(arcs) == 2:
        return 'double_arc'
    return 'multi_arc'


def _has_combo_arc(pattern):
    return any(move[0] in ('S', 'X') for move in pattern)


def structure_allowed(structure_filter, pattern=None, prims=None):
    """Structure-class gate of the E3 G0-G5 comparison."""
    if not structure_filter or structure_filter == 'all':
        return True
    if prims is not None:
        cls = _class_of_chain(prims)
    else:
        cls = _structure_class(pattern)
    if structure_filter == 'combo_arc':
        return bool(pattern is not None and _has_combo_arc(pattern))
    if structure_filter == 'double_90':
        # exactly two quarter arcs in two separate turn groups (classic S)
        if prims is not None:
            arcs = [prim for prim in prims if prim['kind'] == 'arc']
            return (len(arcs) == 2
                    and all(abs(abs(float(a['sweep'])) - math.pi / 2.0) <= 1e-6
                            for a in arcs))
        return _structure_class(pattern or []) == 'double_arc' and \
            not _has_combo_arc(pattern or [])
    if structure_filter in ('single_arc', 'double_arc', 'multi_arc'):
        return cls == structure_filter
    if structure_filter == 'not_combo':
        return not _has_combo_arc(pattern or [])
    return True
