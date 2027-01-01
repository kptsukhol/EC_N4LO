#!/usr/bin/env python3
"""Exact-arithmetic core for the F4_J5_P105 canonicalization (zero sectors + numerator-aware symmetry maps).

Momentum basis B = (L, K1, K2, K3, K4, p).  A slot D_a (a = 1..20) is the quadratic form b^T Q_a b over B.
A loop-momentum substitution phi is a 6x6 integer matrix Phi with  b_k -> sum_m Phi[k][m] b_m  (row k = image of
basis momentum k; the p row is e_p).  Under phi,  Q_a -> Phi^T Q_a Phi.  Every quadratic form over B is uniquely
sum_b c_b D_b + c_0 p^2 (the 20 slots span the 20 loop scalar products; p^2 = 1), computed with the exact inverse of
the family matrix.  All arithmetic is Fraction / int.
"""
import json, re
from fractions import Fraction
from functools import lru_cache

MOMS = ['L', 'K1', 'K2', 'K3', 'K4', 'p']
IDX = {m: i for i, m in enumerate(MOMS)}
NL = 14   # lines
NS = 20   # slots


def parse_lin(s):
    """'p+2*K1+K3-2*L+2*K2' -> integer 6-vector over B."""
    s = s.replace(' ', '')
    v = [0] * 6
    for sign, c, m in re.findall(r'([+-]?)(\d*)\*?(K1|K2|K3|K4|L|p)', s):
        k = int(c) if c else 1
        v[IDX[m]] += -k if sign == '-' else k
    # sanity: rebuild must not lose characters
    chk = re.sub(r'([+-]?)(\d*)\*?(K1|K2|K3|K4|L|p)', '', s)
    assert chk == '', (s, chk)
    return v


def outer_sym(u, w):
    return [[Fraction(u[i] * w[j] + u[j] * w[i], 2) for j in range(6)] for i in range(6)]


def parse_form(f):
    """'(-K1 + L - p)^2' or 'L.K2' -> symmetric 6x6 Q."""
    f = f.replace(' ', '')
    if f.endswith(')^2'):
        v = parse_lin(f[1:-3])
        return outer_sym(v, v)
    a, b = f.split('.')
    return outer_sym(parse_lin(a), parse_lin(b))


def mat_inv(M):
    n = len(M)
    A = [[Fraction(x) for x in row] + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        f = A[c][c]
        A[c] = [x / f for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                g = A[r][c]
                A[r] = [x - g * y for x, y in zip(A[r], A[c])]
    return [row[n:] for row in A]


def det_int(M):
    n = len(M)
    A = [[Fraction(x) for x in row] for row in M]
    d = Fraction(1)
    for c in range(n):
        p = next((r for r in range(c, n) if A[r][c] != 0), None)
        if p is None:
            return Fraction(0)
        if p != c:
            A[c], A[p] = A[p], A[c]; d = -d
        d *= A[c][c]
        for r in range(c + 1, n):
            if A[r][c]:
                g = A[r][c] / A[c][c]
                A[r] = [x - g * y for x, y in zip(A[r], A[c])]
    return d


# scalar-product coordinates: loop-loop (i<=j, i,j<5) in the family's order, then loop.p, then p.p
SP = [('L', 'L'), ('L', 'K1'), ('L', 'K2'), ('L', 'K3'), ('L', 'K4'), ('K1', 'K1'), ('K1', 'K2'), ('K1', 'K3'),
      ('K1', 'K4'), ('K2', 'K2'), ('K2', 'K3'), ('K2', 'K4'), ('K3', 'K3'), ('K3', 'K4'), ('K4', 'K4'),
      ('L', 'p'), ('K1', 'p'), ('K2', 'p'), ('K3', 'p'), ('K4', 'p')]


def q_coords(Q):
    """symmetric Q -> (20 scalar-product coefficients, p.p coefficient)."""
    out = []
    for a, b in SP:
        i, j = IDX[a], IDX[b]
        out.append(Q[i][i] if i == j else 2 * Q[i][j])
    return out, Q[5][5]


class Family:
    def __init__(self, family_json):
        fam = json.load(open(family_json))
        assert fam['scalar_product_coordinates'] == ['%s.%s' % ab for ab in SP]
        self.forms = fam['forms']
        self.Q = [parse_form(f) for f in self.forms]
        # coordinates of every slot; must equal the family's own matrix / p2 offsets
        rows, offs = [], []
        for a, Q in enumerate(self.Q):
            c, pp = q_coords(Q)
            rows.append(c); offs.append(pp)
            assert c == [Fraction(x) for x in fam['matrix'][a]], a
            assert pp == Fraction(fam['p2_offsets'][a]), a
        self.M = rows
        self.off = offs
        self.Minv = mat_inv(rows)          # c_D = v_sp . Minv
        # the family's own inverse_matrix: sp_i = sum_a inv[i][a] (D_a - off_a)  (checked, either orientation)
        inv = [[Fraction(x) for x in r] for r in fam['inverse_matrix']]
        tr = [list(r) for r in zip(*self.Minv)]
        self.inverse_matrix_orientation = 'sp_from_D' if inv == tr else ('D_from_sp' if inv == self.Minv else 'MISMATCH')
        assert self.inverse_matrix_orientation != 'MISMATCH'

    def _prep_fast(self):
        from math import lcm
        den = 1
        for r in self.Minv:
            for x in r:
                den = lcm(den, x.denominator)
        self.den = den
        self.MinvI = [[int(x * den) for x in r] for r in self.Minv]
        self.offI = [int(o) for o in self.off]
        assert all(o == int(o) for o in self.off)
        # slot a as a pair of momentum rows (u, w): D_a = (u.b)(w.b)
        self.pairs = []
        for f in self.forms:
            f = f.replace(' ', '')
            if f.endswith(')^2'):
                v = parse_lin(f[1:-3]); self.pairs.append((v, v))
            else:
                a, b = f.split('.'); self.pairs.append((parse_lin(a), parse_lin(b)))

    def express_pair(self, u, w):
        """(u.b)(w.b) -> (const, {slot: coeff}) exactly (integer arithmetic, one final division)."""
        v = []
        for a, b in SP:
            i, j = IDX[a], IDX[b]
            v.append(u[i] * w[i] if i == j else u[i] * w[j] + u[j] * w[i])
        pp = u[5] * w[5]
        cI = [0] * 20
        for i in range(20):
            if v[i]:
                vi = v[i]; row = self.MinvI[i]
                for a in range(20):
                    if row[a]:
                        cI[a] += vi * row[a]
        constI = pp * self.den - sum(cI[a] * self.offI[a] for a in range(20) if cI[a])
        D = {a + 1: Fraction(cI[a], self.den) for a in range(20) if cI[a]}
        return Fraction(constI, self.den), D

    def image_table_fast(self, Phi):
        if not hasattr(self, 'den'):
            self._prep_fast()
        out = []
        for u, w in self.pairs:
            uu = [sum(u[k] * Phi[k][m] for k in range(6)) for m in range(6)]
            ww = uu if w is u else [sum(w[k] * Phi[k][m] for k in range(6)) for m in range(6)]
            out.append(self.express_pair(uu, ww))
        return out

    def express(self, Q):
        """quadratic form -> (const, {slot(1-based): coeff}) exactly, with p^2 = 1."""
        v, pp = q_coords(Q)
        c = [sum(v[i] * self.Minv[i][a] for i in range(20) if v[i]) for a in range(20)]
        const = pp - sum(c[a] * self.off[a] for a in range(20) if c[a])
        # exactness check: reconstruct
        for i in range(20):
            assert sum(c[a] * self.M[a][i] for a in range(20)) == v[i]
        return const, {a + 1: c[a] for a in range(20) if c[a]}

    def image_table(self, Phi):
        """20-slot image of the substitution Phi (6x6 int)."""
        PT = [list(r) for r in zip(*Phi)]
        out = []
        for Q in self.Q:
            # Phi^T Q Phi
            QP = [[sum(Q[i][k] * Phi[k][j] for k in range(6)) for j in range(6)] for i in range(6)]
            Qn = [[sum(PT[i][k] * QP[k][j] for k in range(6)) for j in range(6)] for i in range(6)]
            out.append(self.express(Qn))
        return out


def sector_lines(S):
    return [j + 1 for j in range(NL) if S >> j & 1]


def check_map(fam, Phi, S, R, fast=True):
    """exact proof that Phi sends the lines of S one-to-one onto the lines of R.
    returns (ok, info) with info = {'perm': {i: j}, 'det': int, 'table': image table}."""
    info = {}
    if [int(x) for x in Phi[5]] != [0, 0, 0, 0, 0, 1]:
        return False, {'why': 'p not fixed'}
    dt = det_int([r[:5] for r in Phi[:5]])
    info['det'] = int(dt)
    if abs(dt) != 1:
        return False, {'why': 'det %s' % dt}
    # cheap necessary condition first: every line momentum of S must go to +- a line momentum of R
    if not hasattr(fam, 'den'):
        fam._prep_fast()
    Rl = set(sector_lines(R))
    Rmom = {}
    for j in Rl:
        u = fam.pairs[j - 1][0]
        Rmom[tuple(u)] = j; Rmom[tuple(-x for x in u)] = j
    for i in sector_lines(S):
        u = fam.pairs[i - 1][0]
        uu = tuple(sum(u[k] * Phi[k][m] for k in range(6)) for m in range(6))
        if uu not in Rmom:
            return False, {'why': 'line %d momentum not +- a line of R' % i}
    tab = fam.image_table_fast(Phi) if fast else fam.image_table(Phi)
    info['table'] = tab
    perm = {}
    for i in sector_lines(S):
        const, D = tab[i - 1]
        if const != 0 or len(D) != 1:
            return False, {'why': 'line %d image not a single slot' % i}
        (j, c), = D.items()
        if c != 1 or j not in Rl:
            return False, {'why': 'line %d -> %s' % (i, D)}
        perm[i] = j
    if sorted(perm.values()) != sorted(Rl):
        return False, {'why': 'not a bijection'}
    info['perm'] = perm
    return True, info


def parse_kira_line(line):
    t = line.split()
    s = int(t[0])
    Phi = []
    for k in range(5):
        lhs, rhs = t[1 + 2 * k], t[2 + 2 * k]
        assert lhs == MOMS[k], (lhs, k)
        Phi.append(parse_lin(rhs))
    Phi.append([0, 0, 0, 0, 0, 1])
    det, tgt, nprops, ext = int(t[11]), int(t[12]), int(t[13]), int(t[14])
    ing = [int(x) for x in t[17:37]]
    symdots, topo = int(t[37]), int(t[38])
    assert len(t) == 39, len(t)
    return {'sector': s, 'Phi': Phi, 'det_field': det, 'target': tgt, 'nprops': nprops, 'ext': ext,
            'ext_str': (t[15], t[16]), 'ing': ing, 'symDOTS': symdots, 'topology': topo}


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def table_to_json(tab):
    return [{'const': str(c), 'D': {str(k): str(v) for k, v in sorted(D.items())}} for c, D in tab]


def phi_to_json(Phi):
    """substitution as strings, e.g. {'L': 'p+K4+K1+K3-L+K2', ...} in canonical order."""
    out = {}
    for k in range(5):
        terms = []
        for m in range(6):
            c = Phi[k][m]
            if c:
                terms.append(('%+d*%s' % (c, MOMS[m])).replace('+1*', '+').replace('-1*', '-'))
        s = ''.join(terms)
        out[MOMS[k]] = s[1:] if s.startswith('+') else s
    return out


def fmt_image(c, D):
    """image (const, {slot: coeff}) -> 'D4-D5+1/2*D6+1' (same format as select_maps.py)."""
    s = ''
    for k, v in sorted(D.items()):
        if v == 1:
            s += '+D%d' % k
        elif v == -1:
            s += '-D%d' % k
        else:
            s += ('+' if v > 0 else '-') + str(abs(v)) + '*D%d' % k
    if c:
        s += str(c) if c < 0 else '+' + str(c)
    s = s.lstrip('+')
    return s if s else '0'
