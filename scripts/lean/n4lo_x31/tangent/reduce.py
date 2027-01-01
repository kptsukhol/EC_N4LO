"""Canonical exact descent of the projected RRR integrand."""
from collections import defaultdict
import concurrent.futures as futures
import copyreg
from functools import cache
import json
from pathlib import Path
from time import monotonic

from flint import fmpz_poly as Poly, fmpq_poly as Qpoly
from sectors import Sectors, U, X, canonical
from catalog import match, inclusive
from catalog.collect import add

from .algebra import (
    Solver, axby, cw, e, expo, gcd, gen, hybrid, module, norm, one, ps, scaled,
)

copyreg.pickle(Poly, lambda x: (Poly, (list(map(int, x.coeffs())),)))
space = Sectors(5)


def read(path):
    data = json.loads(Path(path).read_text())

    def key(x):
        return 'x1' if not any(x) else 's' + ''.join((str(i + 1) for i, v in enumerate(x) if v))
    for g in data:
        keys = tuple((key(v) for v in g['den']))
        assert basis(keys)[0] == tuple(map(tuple, g['den'] + g['extra']))
        dots = tuple((p - 1 for p in g['pow']))
        terms = {}
        for k, c in g['terms']:
            p = Poly([int(c.get(str(j), 0)) for j in range(max(map(int, c)) + 1)])
            terms[sum((v * e(i) for i, v in enumerate(k, len(keys) + 1))) - sum((v * e(i) for i, v in enumerate(dots)))] = p
        yield (keys, dots, terms)


@cache
def vector(key):
    return X if key == 'x1' else tuple((int(i in key) for i in ps))


@cache
def label(v):
    return 'x1' if not any(v) else 's' + ''.join((str(i + 1) for i, z in enumerate(v) if z))


@cache
def basis(keys):
    ds = tuple(map(vector, keys))
    _, (extra, subs) = space.basis(ds)
    return (ds + extra, subs)


@cache
def daughter(keys, keep):
    """Compose the new permutation on scalar products, including a pinched x1."""
    ds, subs = basis(keys)
    new, M = canonical(5, tuple(sorted((ds[i] for i in keep))))
    names = tuple(map(label, new))
    ds1, subs1 = basis(names)
    perm = tuple((M.index(u) for u in U))

    def image(v):
        return tuple((v[i] for i in perm))

    def sub(v):
        return space.linear(space.sq(v)).compose(*space.change(M)).compose(*subs1)
    mp = tuple((sub(v) for v in ds)) + (space.ctx.constant(0), space.v[-1])
    indices = tuple((new.index(image(ds[i])) for i in keep))
    assert all((mp[i] == space.v[j] for i, j in zip(keep, indices)))
    return (names, mp, indices)


def move(keys, keep, row):
    """Re-expand a sector in canonical daughter denominators and scalar products."""
    names, subs, indices = daughter(keys, keep)
    m = len(keys)
    lo = [0] * 9
    for i, j in zip(keep, indices):
        lo[j] = min((expo(k, i) for k in row))
    pre = [1] * m + [0] * (9 - m)
    for i, j in zip(keep, indices):
        pre[i] = lo[j]
    rep = {}
    for k, p in row.items():
        a = tuple((expo(k, i + (i >= m)) - pre[i] for i in range(9))) + (0,)
        for h, c in enumerate(p.coeffs()):
            if c:
                rep[a + (h,)] = c
    r = space.ctx.from_dict(rep).compose(*subs)
    out = {}
    for idx, c in r.terms():
        assert all(-8 <= int(b)+v < 8 for b, v in zip(idx, lo))
        k = sum(((int(b) + v) * e(i + (i >= len(names))) for i, (b, v) in enumerate(zip(idx, lo))))
        if k not in out:
            out[k] = Poly([])
        assert c.denominator == 1
        out[k][int(idx[-1])] = c.numerator
    return (names, out)


class Table:

    def __init__(self):
        self.data = {}
        self.remainders = {}

    def put(self, keys, row, D=one):
        """Accumulate coefficients with a shared polynomial denominator."""
        if not row:
            return
        g = gcd(row, D)
        row = norm(row, g)
        D = D // g
        old, Y = self.data.get(keys, ({}, one))
        if old:
            g = Y.gcd(D)
            A = D // g
            B = Y // g
            old = scaled(old, A)
            axby(old, -B, row)
            self.data[keys] = (old, Y * A)
        else:
            self.data[keys] = (row, D)

    def load(self, path):
        """Restore parent sectors including the literal numerator basis."""
        for k, dots, u in read(path):
            ds = tuple(map(vector, k))
            best, _ = canonical(5, tuple(sorted(ds)))
            if ds != best:
                k, u = move(k, tuple(range(len(k))), u)
            self.put(k, u)

    def level(self, m, solve=hybrid):
        """Separate pinches, reduce the top sector and distribute the new pinches."""
        for k in sorted([x for x in self.data if len(x) == m]):
            input, D = self.data.pop(k)
            reduced = {}
            pinches = defaultdict(dict)

            def distribute(row):
                for z, p in row.items():
                    keep = tuple((i for i in range(m) if expo(z, i) <= 0))
                    if len(keep) == m:
                        reduced[z] = p
                    else:
                        pinches[keep][z] = p
            distribute(input)

            def emit():
                for keep, row in pinches.items():
                    sub, out = move(k, keep, row)
                    self.put(sub, out, D)
                pinches.clear()
            emit()
            if not reduced:
                continue
            g = gcd(reduced, D)
            reduced = norm(reduced, g)
            D = D // g
            s = Solver(k)
            cap = max((s.weight(t)[1] for t in reduced))
            if solve:
                out, mul = solve(s, reduced, cap)
                D *= mul
                reduced = {}
                distribute(out)
                emit()
            if reduced:
                self.remainders[k] = (reduced, D)


@cache
def known(k, z):
    """Match literal scalar integrals in published normalizations."""
    if any((expo(z, i) > 0 for i in range(len(k) + 1, 10))):
        return []
    ds = [vector(w) for i, w in enumerate(k) for _ in range(1 - expo(z, i))]
    x = ds.count(X)
    if not x:
        return list(inclusive(5, ds))
    return match(5, ds[1:], 1) if x == 1 else []


def unknown(k, row):
    return any((not known(k, z) for z in row))


class Preferred(Solver):

    def weight(self, z):
        w = super().weight(z)
        if w is None:
            return
        return (0,) + w if known(self.keys, z) else (1,) + w


def more(s, u, r):
    """Extend unrestricted seeds, preferring matched scalar masters."""
    m = s.m
    zero = (0,) * m
    v = Preferred(s.keys)

    def done():
        return all((v.weight(z) is None or known(s.keys, z) for z in out))
    for row in v.generate(zero, max(2, r)):
        v.pivot(row, False)
    out, A = v.pivot(u, True)
    if done():
        return (out, A)
    for t, h in [(1, 0), (1, 1), (2, 0), (1, 2), (2, 1)]:
        for a in cw(range(m), t):
            dots = tuple((a.count(j) for j in range(m)))
            for row in v.generate(dots, h):
                v.pivot(row, False)
        out, A = v.pivot(u, True)
        if done():
            return (out, A)
    return (out, A)


def rescue(s, u, r):
    m = s.m
    zero = (0,) * m
    mod = list(module(s, 2))
    for dots in [zero] + [tuple((int(i == j) for i in range(m))) for j in range(m)]:
        for row in gen(s, mod, dots, max(2, r + 1)):
            s.pivot(row, False)
    for row in s.generate(zero, min(r + 1, 3)):
        s.pivot(row, False)
    out, A = s.pivot(u, True)
    if not all((s.weight(v) is None or v == 0 for v in out)):
        for h in range(0, 3):
            for j in range(m):
                dots = tuple((int(i == j) for i in range(m)))
                for row in s.generate(dots, h):
                    s.pivot(row, False)
            out, A = s.pivot(u, True)
            if all((s.weight(v) is None or v == 0 for v in out)):
                break
    return (out, A)


def corner(s, u, r):
    """Extend unrestricted seeds, preferring matched scalar masters."""
    m = s.m
    zero = (0,) * m
    for row in s.generate(zero, 2):
        s.pivot(row, False)
    for h in [0, 1, 2]:
        for j in range(m):
            dots = tuple((int(i == j) for i in range(m)))
            for row in s.generate(dots, h):
                s.pivot(row, False)
        if 0 in s.bas:
            break
    if 0 not in s.bas:
        den = list(map(vector, s.keys[1:]))
        for i, v in enumerate(den, 1):
            if match(5, den + [v], 1) and -e(i) in s.bas:
                row, L = s.pivot({-e(i): one}, True)
                if 0 in row and all((q == 0 or s.weight(q) is None for q in row)):
                    w = row.pop(0)
                    row[-e(i)] = -L
                    return (scaled(row, -u[0]), w)
    return s.pivot(u, True)


def empty(S, r, h):
    for row in S.generate((), max(0, h - 1)):
        S.pivot(row, False)
    out, D = S.pivot(r, True)
    if any((z for z in out)):
        for row in S.generate((), h):
            S.pivot(row, False)
        out, D = S.pivot(r, True)
    assert all((z == 0 for z in out))
    return (out, D)


def coefficients(t):
    assert not t.data
    weights = {}
    for L, (row, D) in t.remainders.items():
        for y, p in row.items():
            a = known(L, y)
            if not a:
                raise ValueError((L, y))
            key = f'tag[{a[0]}]' if type(a[0]) == int else a[0]
            add(weights, key, Qpoly(p), Qpoly(D))
    return weights


def worker(arg):
    k, (row, D), solve = arg
    t = Table()
    t.data[k] = row, D
    t.level(len(k), solve)
    return t.data, t.remainders


def reduce_level(t, m, jobs):
    start = monotonic()
    keys = sorted(k for k in t.data if len(k) == m)
    stages = [(hybrid, keys)]
    if m == 6:
        stages += [(rescue, None), (corner, None)]
    elif m < 6:
        stages += [(more, None)]
    for solve, support in stages:
        if support is None:
            support = sorted(
                k for k, (row, D) in t.remainders.items()
                if len(k) == m and (
                    any(row) if solve is rescue else
                    (k[0] == 'x1' and set(row) == {0} and unknown(k, row))
                    if solve is corner else unknown(k, row)
                )
            )
            for k in support:
                t.put(k, *t.remainders.pop(k))
        if not support:
            continue
        with futures.ProcessPoolExecutor(jobs) as pool:
            args = [(k, t.data.pop(k), solve) for k in support]
            for data, rem in pool.map(worker, args):
                t.remainders.update(rem)
                for k, (v, d) in data.items():
                    t.put(k, v, d)
    n = sum(len(row) for k, (row, _) in t.remainders.items() if len(k) == m)
    print(m, 'lines,', len(keys), 'sectors,', n, 'survivors,',
          round(monotonic() - start, 2), 's', flush=True)


def ordinary(k, z, n):
    """Cancel 1/x1 and multiply by x1**n before the first permutation."""
    assert k[0] == 'x1' and expo(z, 0) == 0
    t = Table()
    t.put(*move(k, tuple(range(1, len(k))), {z + e(0)*(1+n): one}))
    for m in range(len(k)-1, 0, -1):
        t.level(m)
        for L, (val, D) in list(t.remainders.items()):
            if len(L) == m and unknown(L, val):
                t.put(L, val, D)
                t.remainders.pop(L)
        t.level(m, more)
    t.level(0, empty)
    return coefficients(t)
