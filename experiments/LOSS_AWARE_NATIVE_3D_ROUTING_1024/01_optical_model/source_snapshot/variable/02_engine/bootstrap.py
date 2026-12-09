# -*- coding: utf-8 -*-
"""Path bootstrap for the variable-bend-radius experiment scripts.

Every script in ``experiments/variable_bend_radius_1024`` starts with

    import sys, pathlib
    EXP = pathlib.Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(EXP / '02_engine'))
    import bootstrap
    bootstrap.setup()

which adds the pinned router checkout and the engine package to ``sys.path``
and exposes the small shared helpers used to write reproducible artifacts.
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import sys
from pathlib import Path

EXP_DIR = Path(__file__).resolve().parents[1]
DEFAULT_ROUTER_ROOT = Path(
    r'C:\Users\lihao\Desktop\Graduation Project\OpticalWaveguideRouter2D')
ROUTER_ROOT: Path | None = None


def setup(exp_dir=None, router_root=None):
    """Idempotent ``sys.path`` bootstrap; returns the router root in use."""
    global ROUTER_ROOT
    exp_dir = Path(exp_dir) if exp_dir is not None else EXP_DIR
    router_root = Path(router_root) if router_root is not None else Path(
        os.environ.get('WAVEGUIDE_ROUTER_ROOT', str(DEFAULT_ROUTER_ROOT)))
    for path in (str(exp_dir / '02_engine'), str(router_root)):
        if path not in sys.path:
            sys.path.insert(0, path)
    ROUTER_ROOT = router_root
    try:
        import four_side_1024  # noqa: F401
    except Exception as exc:  # pragma: no cover
        raise RuntimeError(
            'cannot import the pinned router package four_side_1024 from '
            f'{router_root}: {exc}') from exc
    return router_root


# ---------------------------------------------------------------------------
# shared artifact helpers
# ---------------------------------------------------------------------------
def exp_dir():
    return EXP_DIR


def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def write_json(path, obj, indent=1):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=indent,
                               default=_json_default), encoding='utf-8')
    return path


def _json_default(value):
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, (set, tuple)):
        return list(value)
    try:
        import numpy as np
        if isinstance(value, np.integer):
            return int(value)
        if isinstance(value, np.floating):
            return float(value)
        if isinstance(value, np.ndarray):
            return value.tolist()
    except Exception:
        pass
    return str(value)


def write_csv(path, rows, fieldnames=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = list(rows)
    if fieldnames is None:
        fieldnames = list(rows[0].keys()) if rows else []
    with path.open('w', newline='', encoding='utf-8-sig') as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    return path


def read_csv(path):
    return list(csv.DictReader(
        Path(path).read_text(encoding='utf-8-sig').splitlines()))


def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def sha256_text(text):
    return hashlib.sha256(text.encode('utf-8')).hexdigest()


def log_line(log_path, message):
    path = Path(log_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('a', encoding='utf-8') as handle:
        handle.write(str(message) + '\n')
    print(message, flush=True)
