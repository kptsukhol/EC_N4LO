"""Assemble a color column and check numerator routing at a rational S5 orbit."""
from hashlib import sha256
from itertools import combinations, permutations
from math import lcm, prod
import gzip
import json
from pathlib import Path

from flint import fmpq, fmpq_mpoly

from sectors import Sectors, canonical
from tangent.algebra import Poly, e, expo
from tangent.reduce import Table, basis, label, move, space

ROOT = Path(__file__).resolve().parents[4] / 'results/lean/n4lo_x31'
CHANNELS = ('FFF', 'FFA', 'FAA', 'FFf', 'FAf', 'S')


def paths(channel):
    if channel not in CHANNELS:
        raise ValueError(channel)
    files = [ROOT/'rrr'/'exchange.json.gz' if channel == 'FFF' else ROOT/'rrr_pairs'/f'{channel}.json.gz']
    if channel == 'FFF':
        files.append(ROOT/'rrr/ggg.json.gz')
    if channel in ('FFA', 'FAA'):
        files.append(ROOT/'rrr_gluon'/f'{channel}.json.gz')
    return files


def orbit():
    """This is a rational algebra check. Positivity is unnecessary here."""
    s = (-9, 2, 11, 4, -4, 10, -7, -2, 8, -12)
    assert sum(s) == 1
    pairs = tuple(combinations('12345', 2))
    values = dict(zip(pairs, s))
    for p in permutations('12345'):
        permuted = {ij: values[tuple(sorted(p[int(i)-1] for i in ij))] for ij in pairs}
        masses = {'x1': sum(v for ij, v in permuted.items() if '1' in ij)}
        for n in (2, 3, 4):
            for t in combinations('12345', n):
                masses['s'+''.join(t)] = sum(permuted[ij] for ij in combinations(t, 2))
        assert all(masses.values())
        yield tuple(permuted.values()), masses


ORB = tuple(orbit())
DIM = 13


def raw_sum(groups):
    result = fmpq(0)
    for key, num in groups.items():
        den = key.split(',')
        poly = fmpq_mpoly(num, space.ctx)
        for x, mass in ORB:
            result += poly(*x, DIM) / prod(mass[v] for v in den)
    return result


def table_sum(t):
    result = fmpq(0)
    for k, (u, D) in t.data.items():
        names = tuple(map(label, basis(k)[0]))
        m = len(k)
        row = [(p(DIM), tuple(expo(z, i + (i >= m)) - (i < m)
                              for i in range(9))) for z, p in u.items()]
        for x, mass in ORB:
            v = [fmpq(mass[a]) for a in names]
            result += sum(c * prod(x**n for x, n in zip(v, powers) if n)
                          for c, powers in row) / D(DIM)
    return result


def append(t, g):
    den = tuple(map(tuple, g['den']))
    keys = tuple(map(label, den))
    assert basis(keys)[0] == den + tuple(map(tuple, g['extra']))
    assert all(1 <= n <= 8 for n in g['pow'])
    dots = sum((1-n)*e(i) for i, n in enumerate(g['pow']))
    terms = {}
    lcd = lcm(*(int(fmpq(x).q) for a, c in g['terms'] for x in c.values()))
    for powers, coeff in g['terms']:
        assert len(powers) == 9-len(keys) and all(0 <= n < 8 for n in powers)
        k = dots + sum(n*e(i) for i, n in enumerate(powers, len(keys)+1))
        assert k not in terms
        p = Poly([])
        for j, v in coeff.items():
            x = fmpq(v)*lcd
            assert x.q == 1
            p[int(j)] = x.p
        terms[k] = p
    best, _ = canonical(5, tuple(sorted(den)))
    if den != best:
        keys, terms = move(keys, tuple(range(len(keys))), terms)
    t.put(keys, terms, Poly([lcd]))


def assemble(channel, files=None):
    """Use the common scalarization with its exact factor-restoration assertions."""
    files = files or paths(channel)
    sources = []
    check = fmpq(0)
    sectors = Sectors(5)
    for file in files:
        raw = gzip.decompress(file.read_bytes())
        groups = json.loads(raw)
        check += raw_sum(groups)
        sources.append(dict(path=str(Path(file.parent.name)/file.name), groups=len(groups),
                            sha256=sha256(raw).hexdigest()))
        sectors.load(file)
    t = Table()
    count = terms = 0
    for row in sectors.collect():
        append(t, row)
        count += 1
        terms += len(row['terms'])
    assert not sectors.zero
    assert check == table_sum(t), channel
    print(channel, count, 'groups', terms, 'terms', len(t.data),
          'supports, orbit check passed', flush=True)
    return t, dict(sources=sources, groups=count, terms=terms, supports=len(t.data),
                   orbit=str(check))
