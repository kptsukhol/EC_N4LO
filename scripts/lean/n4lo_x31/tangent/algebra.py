"""Tangent IBP at fixed total invariant mass on five- and six-particle cuts."""
import itertools as it
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement as cw
from math import gcd as igcd

from flint import fmpz_poly as Poly
import sympy as s

ps = '12345'


def coords(tag, pairs):
    return [int(tag[1] in ij if tag[0] == 'x' else all((i in tag for i in ij))) for ij in pairs]


def e(n):
    """Unit in the signed exponent packing. Denominator slots store 1−ν, ISPs store −ν."""
    return 1 << n * 4


def pmul(p, q):
    f = Counter()
    for i, a in p.items():
        for j, b in q.items():
            f[i + j] += a * b
    return {k: v for k, v in f.items() if v}


def diff(p, q):
    return {k: p.get(k, 0) - q.get(k, 0) for k in set(p) | set(q) if p.get(k, 0) != q.get(k, 0)}


def basis(keys, legs):
    pairs = [''.join(t) for t in it.combinations(legs, 2)]
    cols = tuple(keys) + ('s'+legs,) + tuple('s'+ij for ij in pairs)
    M = s.Matrix([coords(k, pairs) for k in cols])
    order = M.T.rref()[1]
    if tuple(order[:len(keys) + 1]) != tuple(range(len(keys) + 1)):
        raise ValueError('linearly dependent sector')
    A = M.extract(order, list(range(len(pairs))))
    return pairs, [cols[i] for i in order], A


def frames(keys, ps):
    """Yield (degree, velocities) for dilations and null rotations."""
    pairs, _, A = basis(keys, ps)
    B = A.inv()

    def v(i, j):
        return ''.join(sorted((i, j)))
    u = {a: {e(j): p for j, c in enumerate(B.row(i)) if (p := int(c))} for i, a in enumerate(pairs)}
    if any((int(a) != a for a in B)):
        raise ValueError(A)
    for t, (i, j, k) in enumerate([(i, None, None) for i in ps] + [(i, j, k) for i in ps for j, k in it.combinations(ps.replace(i, ''), 2)]):
        ds = {}
        for a in pairs:
            if i not in a:
                continue
            if j is None:
                ds[a] = u[a]
            else:
                h = a.replace(i, '')
                ds[a] = diff(pmul(u[v(i, j)], u.get(v(h, k), {})), pmul(u[v(i, k)], u.get(v(h, j), {})))
        yz = []
        for row in A.tolist():
            poly = Counter()
            for name, c in zip(pairs, row):
                if c:
                    poly.update(ds.get(name, {}))
            yz.append({k: v for k, v in poly.items() if v})
        yield (int(bool(j)), yz)


d = Poly([0, 1])


def expo(k, i):
    return (((k + 0x888888888888888) >> (4 * i)) & 15) - 8


class Relations:

    def __init__(self, keys, legs=ps):
        assert legs in ('12345', '123456')
        self.n = len(legs)
        self.size = self.n * (self.n - 1) // 2
        self.keys = keys
        self.m = m = len(keys)
        self.Q = e(m)
        self.P = list(frames(keys, legs))
        assert self.P
        self.bas = {}
        self.weight = cache(self.weight)

    def weight(self, k):
        m = self.m
        vals = tuple((expo(k, i) for i in range(m)))
        assert expo(k, m) == 0 and all(expo(k, i) >= 0 for i in range(m+1, self.size))
        if any((v > 0 for v in vals)):
            return None
        return (-sum(vals), sum((expo(k, i) for i in range(m + 1, self.size))), k)

    def generate(self, dots, r):
        """Unrestricted tangent identities with seed grade up to r."""
        m = self.m
        den = -sum((v * e(i) for i, v in enumerate(dots)))
        for h in range(r + 1):
            for b, P in self.P:
                if h < b:
                    continue
                for a in cw(range(m + 1, self.size), h - b):
                    mon = den + sum((e(i) for i in a))
                    row = {}
                    if not b:
                        row[mon] = 2 * d - 4
                    for i, t in enumerate(P):
                        c = -2 * (dots[i] + 1) if i < m else self.n * (2 - d) - 2 * (h - m - sum(dots)) if i == m else 2 * a.count(i)
                        if not c:
                            continue
                        for k, w in t.items():
                            v = mon + k - (0 if i == m else e(i))
                            v -= expo(v, m) * e(m)
                            row[v] = row.get(v, 0) + c * w
                    yield {k: v if isinstance(v, Poly) else Poly([v]) for k, v in row.items() if v}


one = Poly([1])


def axby(row, B, Y):
    for z, v in Y.items():
        a = row.get(z, 0) - B * v
        if a:
            row[z] = a
        else:
            row.pop(z, None)


def scaled(row, A):
    return {z: v * A for z, v in row.items()}


def gcd(row, g=Poly([])):
    for v in row.values():
        g = g.gcd(v)
        if g == 1:
            break
    return g


def norm(row, G):
    return {k: v // G for k, v in row.items()} if G != 1 else row


class Solver(Relations):

    def __init__(self, keys, legs=ps):
        super().__init__(keys, legs)
        self.log = {}

    def pivot(self, rhs, source):
        """Append a relation or return the reduction of a source, with its multiplier."""
        row = {k: v for k, v in rhs.items() if self.weight(k) is not None}
        log = {}
        A = one
        D = one
        # row = A * top(rhs) − Σ log[k] * top(basis[k]).
        while row:
            k = max(row, key=self.weight)
            if k not in self.bas:
                if source:
                    row.pop(k)
                    continue
                D = gcd(row)
                self.bas[k] = norm(row, D)
                self.log[k] = (A, D, log, rhs)
                return
            b = self.bas[k]
            g = b[k].gcd(row[k])
            a = b[k] // g
            c = row[k] // g
            if a != 1:
                row = scaled(row, a)
                log = scaled(log, a)
                A *= a
            log[k] = c
            axby(row, c, b)
        if not source:
            return
        # Transport the one weighted combination through the pivot history.
        out = scaled(rhs, A)
        for k, (F, G, Z, W) in reversed(self.log.items()):
            v = log.pop(k, None)
            if v is None:
                continue
            g = v.gcd(G)
            a = G // g
            b = v // g
            if a != 1:
                A *= a
                out = scaled(out, a)
                log = scaled(log, a)
            axby(log, b, Z)
            axby(out, b * F, W)
        assert not log and (not any((k in self.bas for k in out)))
        g = gcd(out, A)
        return (norm(out, g), A // g)


def mulsub(U, V, a, b):
    if a != 1:
        U = {k: a * x for k, x in U.items()}
    for k, x in V.items():
        t = U.get(k, 0) - b * x
        if t:
            U[k] = t
        else:
            U.pop(k, None)
    return U


def module(s, h=2):
    """Eliminate forbidden velocities δD mod D and δQ mod Q over the integers."""
    m = s.m
    rows = []
    for b, P in s.P:
        for a in cw(range(s.size), h - b):
            mon = sum((e(i) for i in a))
            rel = {}
            row = Counter()
            if not b:
                row[0, mon] -= 4
                row[1, mon] += 2
            for i, pos in enumerate(P):
                for y, w in pos.items():
                    k = mon + y
                    if i <= m and (not k & 15 * e(i)):
                        rel[k + ((i + 1) << (4 * s.size))] = w
                        continue
                    if i <= m:
                        row[i + 2, k - e(i)] += w
                    else:
                        row[i + 2, k] += w
                    if a.count(i):
                        row[0, k - e(i)] += 2 * a.count(i) * w
            rows.append((rel, dict(row)))
    piv = {}
    for u, v in sorted(rows, key=lambda p: len(p[0])):
        while u:
            k = max(u)
            r = u[k]
            if k not in piv:
                piv[k] = (u, v)
                break
            A, B = piv[k]
            a = A[k]
            g = igcd(a, r)
            a //= g
            b = r // g
            u = mulsub(u, A, a, b)
            v = mulsub(v, B, a, b)
        if not u and v:
            g = igcd(*v.values())
            if g > 1:
                v = {k: x // g for k, x in v.items()}
            out = [{} for _ in range(s.size + 2)]
            for (i, k), x in v.items():
                if x:
                    out[i][k - expo(k, m) * e(m)] = x
            if any(out):
                yield out


def gen(s, mod, dots, R, h=2):
    """Apply logarithmic fields to monomial seeds at a fixed vector of dots."""
    m = s.m
    den = -sum((v * e(i) for i, v in enumerate(dots)))
    for rank in range(R - h + 1):
        for a in cw(range(m + 1, s.size), rank):
            mon = den + sum((e(i) for i in a))
            cs = [1, d] + [-2 * (v + 1) for v in dots] + [s.n * (2 - d) - 2 * (h + rank - m - sum(dots))] + [2 * a.count(i) for i in range(m + 1, s.size)]
            for v in mod:
                row = {}
                for j, (arr, c) in enumerate(zip(v, cs)):
                    if c:
                        sh = mon - (e(j - 2) if j > m + 2 else 0)
                        for k, w in arr.items():
                            t = sh + k
                            row[t] = row.get(t, 0) + c * w
                if any((x and s.weight(k) is not None for k, x in row.items())):
                    yield {k: v if isinstance(v, Poly) else Poly([v]) for k, v in row.items() if v}


def hybrid(s, u, r):
    """Use grade-two logarithmic fields, then unrestricted fields as needed."""
    bydot = {}
    for k in u:
        dots = tuple((-expo(k, i) for i in range(s.m)))
        bydot[dots] = max(bydot.get(dots, 0), s.weight(k)[1])
    zero = (0,) * s.m
    allp = {}
    for dots, h in bydot.items():
        for sub in it.product(*(range(x + 1) for x in dots)):
            allp[sub] = max(allp.get(sub, 0), h - sum(dots) + sum(sub))
    mod = list(module(s, 2))
    for dots, h in sorted(allp.items()):
        for row in gen(s, mod, dots, max(2, h)):
            s.pivot(row, False)

    def done():
        return all((s.weight(v) is None or v == 0 for v in out))
    out, A = s.pivot(u, True)
    if not done():
        for row in s.generate(zero, min(r, 1)):
            s.pivot(row, False)
        out, A = s.pivot(u, True)
    if not done():
        for row in s.generate(zero, r):
            s.pivot(row, False)
        out, A = s.pivot(u, True)
    return (out, A)
