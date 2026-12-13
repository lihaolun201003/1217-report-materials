"""Offline figure replay outside the release tree, with source-data checks.

Only the final plotting entry points listed by fig_index are used. No layout
drafts, simulations or background jobs. A single number redraws its group.
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import runpy
import sys
import tempfile

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / '13_figures'
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name] = '1'


def digest(p, uncompressed=False):
    if uncompressed and p.suffix == '.gz':
        with gzip.open(p, 'rb') as stream:
            raw = stream.read()
    else:
        raw = p.read_bytes()
    return hashlib.sha256(raw).hexdigest()


def replay(out, numbers):
    import fig_index
    import common
    original = common.cwrite
    tables = {}

    def redirected(p, data, cols=None):
        p = Path(p).resolve()
        if p.is_relative_to(ROOT):
            new = out / 'tables' / p.relative_to(ROOT)
            tables[p] = new
            p = new
        if not p.is_relative_to(out):
            raise ValueError('unexpected output location')
        original(p, data, cols)

    common.cwrite = redirected
    import figstyle
    figstyle.FIG = out / '13_figures'
    with (FIG/'index.csv').open(encoding='utf-8-sig', newline='') as f:
        items = {int(q['number']):q for q in csv.DictReader(f)}
    assert set(items) == set(range(1, 50))
    audited = []
    sources = {}
    for stem, group in fig_index.GROUPS:
        if numbers and not set(group).intersection(numbers):
            continue
        script, *flags = fig_index.command(stem)
        assert script.startswith('scripts/fig_') and script.endswith('.py')
        assert all(k in ('--modes', '--registration') for k in flags)
        assert all(items[n]['replay'] == ' '.join(['python',script,*flags]) for n in group)
        sources[script] = digest(ROOT/script)
        old = sys.argv
        try:
            sys.argv = [script,*flags]
            runpy.run_path(str(ROOT/script),run_name='__main__')
        finally:
            sys.argv = old
        for n in group:
            item = items[n]
            result = dict(number=n)
            for k in ('image','vector','source'):
                p = ROOT/item[k]
                assert p.resolve().is_relative_to(FIG)
                assert digest(p) == item[k+'_sha256'], item[k]
                dest = out/item[k]
                result[k+'_equal'] = digest(dest) == item[k+'_sha256']
                if k == 'source':
                    result['decoded_data_equal'] = digest(p,True) == digest(dest,True)
                    if not result['decoded_data_equal']:
                        print('different data',item[k],flush=True)
            audited.append(result)
    checks = {}
    for old, new in tables.items():
        checks[old.relative_to(ROOT).as_posix()] = digest(old) == digest(new)
    if not numbers:
        assert len(audited)==49
        fig_index.F = figstyle.FIG
        fig_index.R = out
        fig_index.check(set(items))
    for script in ['scripts/replay_figures.py','scripts/fig_index.py','scripts/figstyle.py','13_figures/index.csv']:
        sources[script] = digest(ROOT/script)
    summary = dict(groups=len(sources)-4, figures=len(audited),
                   equal_decoded_source=sum(r['decoded_data_equal'] for r in audited),
                   equal_png=sum(r['image_equal'] for r in audited),
                   equal_pdf=sum(r['vector_equal'] for r in audited))
    print(summary, 'tables',checks, flush=True)
    return dict(summary=summary, plotted_data_checks=audited, auxiliary_csv_equal=checks,
                inputs=sources, scope='Redrawn from published tables and field samples in a temporary workspace. Binary equality can vary with font and renderer.')


def main():
    if not __debug__:
        raise RuntimeError('Do not use -O')
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,help='new directory outside this experiment (otherwise temporary)')
    ap.add_argument('--record',action='store_true',help='create research receipt only after complete replay')
    ap.add_argument('numbers',nargs='*',type=int)
    opt = ap.parse_args()
    if any(n<1 or n>49 for n in opt.numbers) or opt.record and opt.numbers:
        ap.error('use 1..49 or no numbers for the complete replay')
    with tempfile.TemporaryDirectory(prefix='figure-replay-') as scratch:
        os.environ['SP3D'] = scratch
        out = Path(scratch).resolve()/'plots'
        if opt.out:
            out = opt.out.resolve()
            if out.exists() or out.is_relative_to(ROOT):
                ap.error('select an unused output directory outside the experiment')
        out.mkdir(parents=True,exist_ok=False)
        result = replay(out,opt.numbers)
        raw = (json.dumps(result,indent=2,ensure_ascii=False)+'\n').encode()
        if opt.out:
            (out/'checks.json').write_bytes(raw)
        assert all(r['decoded_data_equal'] for r in result['plotted_data_checks'])
        if opt.record:
            assert all(result['auxiliary_csv_equal'].values())
            (ROOT/'evidence/audit/figure_replay.json').write_bytes(raw)


if __name__=='__main__':
    main()
