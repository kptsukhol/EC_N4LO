"""Reduce all five-body source columns with one shared set of tangent pivots."""
import argparse
import concurrent.futures as futures
import gzip
from hashlib import sha256
import json
import lzma
from pathlib import Path

from flint import fmpz_poly as Poly

import tagged
from tangent.__main__ import encode, integrate
from tangent.reduce import coefficients, known, ordinary
from weight import val
from .source import assemble, CHANNELS, ROOT, paths
from .descent import level, complete


def report(tables, m):
    """Diagnose missing scalar maps and master orders immediately after each level."""
    missing = []
    needed = {}
    d = Poly([4, -2])
    for c, t in tables.items():
        for k, (row, D) in t.remainders.items():
            if len(k) != m:
                continue
            for z, p in row.items():
                ids = known(k, z)
                if not ids:
                    missing.append((c, k, z))
                elif isinstance(ids[0], int):
                    i = ids[0]
                    order = 1 + val(D(d)) - val(p(d))
                    supplied = 9 if i == 71 else tagged.table().get(i, {}).get('depth')
                    if supplied is None or order > supplied:
                        needed[i] = max(needed.get(i, order), order)
    if missing:
        print('unmapped scalar indices', missing, flush=True)
    if needed:
        print('additional tagged orders', needed, flush=True)
    return missing


def load(path):
    return json.loads(lzma.decompress(path.read_bytes()))


def check_sources(data):
    """Reject any mismatch in the uncompressed source tables or their color order."""
    assert set(data['coverage']) == set(CHANNELS)
    for c, info in data['coverage'].items():
        for src, file in zip(info['sources'], paths(c), strict=True):
            raw = gzip.decompress(file.read_bytes())
            assert src['path'] == str(file.relative_to(ROOT))
            assert src['sha256'] == sha256(raw).hexdigest()
            assert src['groups'] == len(json.loads(raw))


def reduce(tables, workers, store=None):
    missing = []
    for m in range(max(len(k) for t in tables.values() for k in t.data), -1, -1):
        level(tables, m, workers)
        missing.extend(report(tables, m))
        if store is not None:
            store(m, tables)
    if missing:
        complete(tables, workers)
    return {c: encode(coefficients(t)) for c, t in tables.items()}


def get_moments(tables, control):
    moments = {}
    for t in tables.values():
        for k, (u, D) in t.remainders.items():
            for z in u:
                row = known(k, z)[0]
                if isinstance(row, int) and row != 71:
                    for j in range(tagged.table()[row]['shift']):
                        name = f'{row},{j}'
                        if name not in moments:
                            moments[name] = control.get(name) or encode(ordinary(k, z, j))
    return moments


def finish(tables, info, weights):
    old = load(ROOT/'tangent/coefficients.json.xz')
    if weights['FFF'] != old['weights']:
        diff = {k for k in weights['FFF'].keys() | old['weights'].keys()
                if weights['FFF'].get(k) != old['weights'].get(k)}
        raise ValueError(('FFF generic-d weight mismatch', sorted(diff)))
    print('All FFF coefficients agree at generic d.', flush=True)
    return dict(coverage=info, weights=weights, ordinary=get_moments(tables, old['ordinary']))


def evaluate(data, output):
    check_sources(data)
    values = {}
    for c in CHANNELS:
        value = integrate(dict(weights=data['weights'][c], ordinary=data['ordinary']))
        if value['unresolved']:
            raise ValueError((c, value['unresolved']))
        if c == 'FFF':
            control = json.loads((ROOT/'tangent/cut.json').read_text())
            assert json.loads(json.dumps(value)) == control
        else:
            values[c] = value
    (output/'cut.json').write_text(json.dumps(values, indent=2)+'\n')


def save(data, output):
    check_sources(data)
    blob = json.dumps(data, sort_keys=True).encode()
    (output/'coefficients.json.xz').write_bytes(lzma.compress(blob))


def run(output, workers):
    with futures.ProcessPoolExecutor(workers) as pool:
        src = dict(zip(CHANNELS, pool.map(assemble, CHANNELS), strict=True))
    tables = {c: t for c, (t, _) in src.items()}
    info = {c: s for c, (_, s) in src.items()}
    data = finish(tables, info, reduce(tables, workers))
    save(data, output)
    return data


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--workers', type=int, default=3)
    parser.add_argument('--reuse', action='store_true')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    path = args.output/'coefficients.json.xz'
    data = load(path) if args.reuse else run(args.output, args.workers)
    evaluate(data, args.output)
