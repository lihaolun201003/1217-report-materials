"""Extract an exact certified board and both per-route loss budgets offline.

Run from this experiment. Uses only Python's standard library and files in
the repository. --check with no tag reconstructs all 74 designs in memory.
The target of a named export is a new directory outside this experiment.
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LIBRARY = ROOT / '11_loss_aware_milp'
HISTORY = ROOT.parent / 'ZERO_CROSSING_1024' / 'result'
BASELINE = '2085cb2507fa1202e3116ccbefea6fbcb6d74416edb3a10d66e3b21960f5d624'


def require(test, detail):
    if not test:
        raise ValueError(detail)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def encode(data, canonical=False):
    return json.dumps(data, allow_nan=False, separators=(',', ':'), sort_keys=canonical).encode()


def signed(path, hashes):
    key = path.relative_to(ROOT.parent).as_posix()
    raw = path.read_bytes()
    require(sha(raw) == hashes[key], key)
    return raw


def get_library(certificate):
    files = certificate['files']
    config = json.loads(signed(LIBRARY / 'basis.json', files))
    require(config['release'] == certificate['release'], 'inconsistent v3 release')
    require(config['baseline_sha256'] == certificate['verified_baseline_sha256'] == BASELINE, 'wrong O0')
    baseline = (HISTORY / 'routes_ramp.json').read_bytes()
    require(sha(baseline) == BASELINE, 'Z1778')
    raw = (HISTORY / 'proof.json').read_bytes()
    require(sha(raw) == config['proof_sha256'], 'historical proof')
    proof = json.loads(raw)
    require(proof['board_sha256'] == BASELINE and len(proof['inputs']) == 24, 'wrong archive')
    by_hash = {}
    for item in proof['inputs']:
        path = (HISTORY / item['directory'] / item['file']).resolve()
        require(path.is_relative_to(HISTORY.parent), 'unexpected input location')
        data = path.read_bytes()
        require(sha(data) == item['board_sha256'], path.name)
        historical = json.loads(data)
        require(historical['units'] == 'mm' and len(historical['routes']) == 1024, path.name)
        for index, route in enumerate(historical['routes'], 1):
            require(index == route['route_id'], 'historical route order')
            by_hash[sha(encode(route, canonical=True))] = route
    candidates = [v['sha256'] for domain in proof['domains'] for v in domain]
    require(len(set(candidates)) == len(candidates) == 9427 and set(candidates) <= set(by_hash), 'catalogue')
    budgets = {}
    compressed = signed(LIBRARY / 'library_budgets.csv.gz', files)
    with gzip.open(io.BytesIO(compressed), 'rt', encoding='utf-8-sig', newline='') as f:
        for row in csv.DictReader(f):
            rid, var = int(row['route_id']), int(row['variant'])
            key = (row['route_hash'], row['scope'])
            require(key not in budgets and row['scope'] in ('fund', 'guided'), key)
            require(1 <= rid <= 1024 and 0 <= var < len(proof['domains'][rid-1]), key)
            require(candidates[int(row['index'])] == key[0] == proof['domains'][rid-1][var]['sha256'], key)
            require(row['unknown_terms'] == row['crossing_events'] == '0' and
                    math.isfinite(float(row['total_db'])), key)
            budgets[key] = row
    require(len(budgets) == 18854, 'incomplete library')
    return proof, by_hash, budgets, baseline


def extract(tag, certificate, library):
    proof, by_hash, budgets, baseline = library
    info = certificate['groups'][tag]
    record = info['result']
    folder = LIBRARY / ('robust32/R4' if tag == 'R4' else tag)
    files = {**certificate['files'], **info['files']}
    solution = signed(folder / 'solution.json', files)
    check = json.loads(signed(folder / 'validation.json', files))
    require(check['solution_sha256'] == sha(solution) and check['experimental_geometry_pass'], tag)
    selected = json.loads(solution)['selected_indices']
    require(len(selected) == 1024, tag)
    ids = []
    for i, j in enumerate(selected):
        require(type(j) is int and 0 <= j < len(proof['domains'][i]), (tag, i))
        ids.append(proof['domains'][i][j]['sha256'])
    routes = [by_hash[h] for h in ids]
    schema = ('through_ramp_board_v1' if any(q['kind'] == 'through_ramp'
              for route in routes for q in route['parts']) else 'inclined_biarc_and_long_ramp_v1')
    geometry = encode(dict(schema=schema, units='mm', routes=routes))
    if tag == 'O0':
        require(routes == json.loads(baseline)['routes'] and selected == proof['selected_indices'], tag)
        geometry = baseline
    require(sha(geometry) == check['board_sha256'] == record['board_sha256'], tag + ' geometry')
    if (folder / 'routes_ramp.json').is_file():
        require((folder / 'routes_ramp.json').read_bytes() == geometry, tag + ' stored geometry')
    stream = io.StringIO(newline='')
    writer = csv.DictWriter(stream, list(next(iter(budgets.values()))), lineterminator='\n')
    writer.writeheader()
    summary = {}
    for scope in ('fund', 'guided'):
        costs = []
        lifts = 0
        for i, h in enumerate(ids):
            row = budgets[(h, scope)]
            require(int(row['route_id']) == i+1 and int(row['variant']) == selected[i], (tag, i))
            writer.writerow(dict(row, board=tag))
            costs.append(float(row['total_db']))
            lifts += int(row['lifts'])
        require(lifts == check['lifts'], tag + ' lifts')
        summary[scope] = dict(mean_db=math.fsum(costs)/1024, max_db=max(costs), worst_id=costs.index(max(costs))+1)
    data = stream.getvalue().encode('utf-8-sig')
    meta = dict(board=tag, release=certificate['release'], baseline_sha256=BASELINE, lifts=check['lifts'],
                geometry_sha256=sha(geometry), per_route_sha256=sha(data), solution_sha256=sha(solution),
                statistics=summary, finite_objective=record,
                note='Engineering budget. End-to-end crosstalk and fabrication are not certified.')
    return {'routes_ramp.json': geometry, 'per_route_loss.csv': data,
            'summary.json': (json.dumps(meta, indent=2, allow_nan=False)+'\n').encode()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('tag', nargs='?')
    parser.add_argument('destination', type=Path, nargs='?')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--check', action='store_true')
    mode.add_argument('--list', action='store_true')
    args = parser.parse_args()
    certificate = json.loads((ROOT / 'optimality_certificate.json').read_bytes())
    tags = list(certificate['groups'])
    require(len(tags) == 74, 'certificate')
    if args.list:
        if args.tag or args.destination:
            parser.error('--list takes no additional arguments')
        print(' '.join(tags))
        return
    if args.tag and args.tag not in tags:
        parser.error('unknown design, see --list')
    if args.check:
        if args.destination:
            parser.error('--check uses no output directory')
    else:
        if not args.tag or args.destination is None:
            parser.error('use TAG NEW_DIRECTORY, --check [TAG] or --list')
        dest = args.destination.resolve()
        if dest.exists() or dest.is_relative_to(ROOT):
            parser.error('choose a new directory outside this experiment')
    library = get_library(certificate)
    chosen = [args.tag] if args.tag else tags
    for name in chosen:
        payload = extract(name, certificate, library)
        if not args.check:
            dest.mkdir(parents=True, exist_ok=False)
            for filename, value in payload.items():
                with (dest / filename).open('xb') as f:
                    f.write(value)
            print(payload['summary.json'].decode(), end='')
    print('Reconstructed', len(chosen), 'boards,', len(chosen)*2048, 'budget rows')


if __name__ == '__main__':
    main()
