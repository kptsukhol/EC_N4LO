"""Run via PYTHONPATH=scripts/lean/n4lo_x31 python -B -m tangent PATH/rrr.json OUTPUT."""
from collections import defaultdict
import argparse
import hashlib
import json
import lzma
from pathlib import Path

from flint import fmpq, fmpq_poly as Poly
import sympy as sp
import catalog
import tagged
from weight import evaluate, pair, rational_series, val

from .reduce import Table, reduce_level, empty, coefficients, known, ordinary

ROOT = Path(__file__).resolve().parents[4]/'results/lean/n4lo_x31'


def encode(weights):
    return {name: pair(p, q) for name, (p, q) in sorted(weights.items())}


def decode(weights):
    return {name: tuple(Poly(list(map(fmpq, c))) for c in pq) for name, pq in weights.items()}


def dx(weights, end):
    total = defaultdict(int)
    d = Poly([4, -2])
    for name, (p, q) in weights.items():
        a, b = p(d), q(d)
        master = catalog.values(name, end + val(b) - val(a))
        if not master:
            continue
        series = rational_series(a, b, end - min(master))
        for i, x in master.items():
            for j, y in series.items():
                if i + j <= end:
                    total[i+j] += x*y
    return {k: v.expand() for k, v in total.items() if v.expand() != 0}


def integrate(data):
    full71 = json.loads((ROOT/'charge/tag71.json').read_text())
    # Both sources sum with decreasing indices, using different symbol names.
    mzv = {f"mz{w}": sp.Symbol("z" + "_".join(w)) for w in ("53", "73", "533", "93", "733", "553")}

    def value(row, through):
        if row == 71:
            assert through <= max(map(int, full71))
            return {int(i): sp.sympify(v, locals=mzv) for i,v in full71.items() if int(i)<=through}
        return tagged.values(row, through,
                             lambda n, e: dx(decode(data['ordinary'][f'{row},{n}']), e))
    return evaluate(decode(data['weights']), 'RRR', tagged_values=value)


def reduce(src, workers):
    t = Table()
    t.load(src)
    for m in range(max(map(len, t.data)), 0, -1):
        reduce_level(t, m, workers)
    t.level(0, empty)
    weights = coefficients(t)
    moments = {}
    for k, (u, D) in t.remainders.items():
        for z in u:
            row = known(k, z)[0]
            if isinstance(row, int) and row != 71:
                for j in range(tagged.table()[row]['shift']):
                    moments[f'{row},{j}'] = encode(ordinary(k, z, j))
    return dict(weights=encode(weights), ordinary=moments)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--reuse', action='store_true')
    args = parser.parse_args()
    digest = hashlib.sha256(args.source.read_bytes()).hexdigest()
    args.output.mkdir(parents=True, exist_ok=True)
    table = args.output/'coefficients.json.xz'
    if args.reuse:
        data = json.loads(lzma.decompress(table.read_bytes()))
        assert data['sha256'] == digest
    else:
        data = dict(sha256=digest, **reduce(args.source, args.workers))
        table.write_bytes(lzma.compress(json.dumps(data, sort_keys=True).encode()))
    result = integrate(data)
    print('unresolved', result['unresolved'])
    (args.output/'cut.json').write_text(json.dumps(result, indent=2)+'\n')
