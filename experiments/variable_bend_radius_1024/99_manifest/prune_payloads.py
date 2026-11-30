# -*- coding: utf-8 -*-
"""Prune per-arm route payloads so the published repository stays small.

Every arm keeps its authoritative ``layout_summary.json`` (audit geometry,
per-plane counts, failure taxonomy, counters) and every CSV; the multi-megabyte
``routes_l3d.json`` of an arm is kept ONLY when the arm is one of the curated
final candidates (which are compressed and hashed under
``04_validation/candidates/``) or the top-level final scheme.

Everything pruned here is exactly reproducible by re-running the corresponding
driver script (documented in README.md), so no scientific information is lost.
This script records every pruned file with its SHA256 in
``99_manifest/pruned_payloads.csv``.
"""
from __future__ import annotations

import sys
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP / '02_engine'))
import bootstrap  # noqa: E402
bootstrap.setup()

KEEP_TOP_LEVEL = {EXP / 'routes_l3d.json'}


def main():
    keep_paths = set(KEEP_TOP_LEVEL)
    candidates_dir = EXP / '04_validation' / 'candidates'
    for path in candidates_dir.glob('*/routes_l3d.json.gz'):
        keep_paths.add(path)
    rows = []
    protected = (EXP / '00_baseline_frozen').resolve()
    for path in sorted(EXP.rglob('routes_l3d.json')):
        if path in keep_paths:
            continue
        if path.parent == EXP:
            continue
        if protected in path.resolve().parents:
            continue
        rows.append(dict(path=str(path.relative_to(EXP)),
                         bytes=path.stat().st_size,
                         sha256=bootstrap.sha256_file(path)))
        path.unlink()
    # per-arm repaired payloads: their metrics are kept in repaired_summary.json
    # and the validated candidates keep a gzipped copy under 04_validation
    keep_repaired = set()
    final_dir = bootstrap.read_json(EXP / 'final_scheme.json')['source'] \
        if (EXP / 'final_scheme.json').exists() else None
    for path in sorted(EXP.rglob('routes_l3d_repaired.json')):
        relative = str(path.relative_to(EXP))
        if final_dir and relative.startswith(str(Path(final_dir))):
            keep_paths.add(path)
            continue
        rows.append(dict(path=relative, bytes=path.stat().st_size,
                         sha256=bootstrap.sha256_file(path)))
        path.unlink()
    # stale validation candidate directories (superseded labels)
    candidates_dir = EXP / '04_validation' / 'candidates'
    valid_labels = set()
    index_path = EXP / '04_validation' / 'candidate_index.json'
    if index_path.exists():
        for record in bootstrap.read_json(index_path).get('candidates') or []:
            valid_labels.add(record['label'])
    for directory in sorted(candidates_dir.glob('*')):
        if not directory.is_dir() or directory.name in valid_labels:
            continue
        import shutil
        for child in directory.rglob('*'):
            if child.is_file():
                rows.append(dict(path=str(child.relative_to(EXP)),
                                 bytes=child.stat().st_size,
                                 sha256=bootstrap.sha256_file(child)))
        shutil.rmtree(directory)
    bootstrap.write_csv(EXP / '99_manifest' / 'pruned_payloads.csv', rows)
    total = sum(row['bytes'] for row in rows)
    print('[prune] removed %d per-arm payloads (%.1f MB); hashes recorded' % (
        len(rows), total / 1e6), flush=True)
    # also drop python caches
    for cache in EXP.rglob('__pycache__'):
        for child in cache.glob('*'):
            child.unlink()
        cache.rmdir()
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
