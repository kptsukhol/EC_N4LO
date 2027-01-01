#!/usr/bin/env python3
"""Generic exact IBP system for the bubble-free lower-loop families of task BI (task RED).

A family (results/lean/n4lo_capability/bubbles_all/families/<F>.json, or an entry of the scratch
plans/families.json) has L <= 4 loop momenta r_1..r_L, external p (p^2 = 1) and N = L(L+1)/2 + L slots
S_i = q_i^2, q_i = sum_a Q_ia r_a + Q_ip p.  Slot kinds:
  line        integer index n_i (removable: absent if n_i <= 0)
  delta line  power nu_i = m_i + k_i*delta, delta = 2 - d/2 exact (never removable; label m_i)
  isp         integer index n_i <= 0
J(n) = Int prod_l d^d r_l / pi^(d/2) prod_i S_i^(-nu_i).

IBP_{a,v}(n): 0 = Int d/dr_a . (v f) for v in {r_1..r_L, p}:
    d [v == r_a] J(n) + sum_i (-nu_i) 2 Q_ia sum_j c_ij(v) J(n + e_i - e_j)   (j = 0: constant, no lowering)
with v.q_i = sum_j c_ij(v) S_j + c_i0(v) from the exact inverse scalar-product table.  Every identity is
multiplied by s = 2 lcm(denominators) so that all coefficients are integers c0 + c1 d:
    integer slot:  -nu_i = -n_i
    delta slot:    -nu_i = -m_i - 2 k_i + (k_i/2) d.
Only exact integer arithmetic is used.  Zero sectors come from the exact Lee-Pomeransky table of task BI
(family.json zero_sectors); every other integral is kept.  No symmetry is used (all sectors are kept
separately), so the masters are the unsymmetrised ones and each must be the image of a published placement.

The system is generated vectorised (numpy): integrals are encoded as mixed-radix int64 keys.
"""
import itertools, json, math, os, sys, time
from fractions import Fraction as Fr
import numpy as np


def _lcm(a, b):
    return a * b // math.gcd(a, b)


def _inv(M):
    """exact inverse of a square Fraction matrix (Gauss-Jordan)"""
    n = len(M)
    A = [list(row) + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        pv = A[c][c]
        A[c] = [x / pv for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [row[n:] for row in A]


class Family:
    def __init__(self, spec, fid=None):
        self.spec = spec
        self.fid = fid or spec.get("family") or spec.get("id")
        self.L = int(spec["loops"] if "loops" in spec else spec["L"])
        L = self.L
        slots = spec["slots"]
        self.N = len(slots)
        self.kind, self.k, self.Q = [], [], []
        for s in slots:
            kd, k = s["kind"], int(s.get("k", 0))
            if kd == "isp":
                kind = "isp"
            elif kd == "delta_line" or k > 0:
                kind = "delta"
            else:
                kind = "line"
            if kind != "delta":
                assert k == 0
            self.kind.append(kind)
            self.k.append(k)
            w = s.get("vector_over_r1..rL_p", s.get("w"))
            assert len(w) == L + 1
            self.Q.append([Fr(x) for x in w])
        assert self.N == L * (L + 1) // 2 + L, "slot count"
        self.lines = [i for i in range(self.N) if self.kind[i] == "line"]
        self.deltas = [i for i in range(self.N) if self.kind[i] == "delta"]
        self.isps = [i for i in range(self.N) if self.kind[i] == "isp"]
        self.bit = {i: b for b, i in enumerate(self.lines)}
        self._sp_table()
        self._templates()
        self._zero_table()

    # ------------------------------------------------------------ scalar products
    def _sp_table(self):
        L, N = self.L, self.N
        self.sp_pairs = [(a, b) for a in range(L) for b in range(a, L)] + [(a, L) for a in range(L)]
        pos = {pr: j for j, pr in enumerate(self.sp_pairs)}
        M = [[Fr(0)] * N for _ in range(N)]
        c = [Fr(0)] * N
        for i, q in enumerate(self.Q):
            for a in range(L):
                for b in range(a, L):
                    M[i][pos[(a, b)]] += (q[a] * q[a]) if a == b else 2 * q[a] * q[b]
                M[i][pos[(a, L)]] += 2 * q[a] * q[L]
            c[i] = q[L] * q[L]
        Mi = _inv(M)
        # SP_j = sum_i Mi[j][i] (S_i - c_i)  -> linear form {0: const, i+1: coeff}
        self.SP = {}
        for j, pr in enumerate(self.sp_pairs):
            f = {}
            const = Fr(0)
            for i in range(N):
                if Mi[j][i] != 0:
                    f[i + 1] = Mi[j][i]
                    const -= Mi[j][i] * c[i]
            if const != 0:
                f[0] = const
            self.SP[pr] = f
        # check: every slot is reproduced exactly
        for i, q in enumerate(self.Q):
            acc = {0: q[L] * q[L]}
            for a in range(L):
                for b in range(L):
                    for kk, v in self.sp(a, b).items():
                        acc[kk] = acc.get(kk, 0) + q[a] * q[b] * v
                for kk, v in self.sp(a, L).items():
                    acc[kk] = acc.get(kk, 0) + 2 * q[a] * q[L] * v
            acc = {kk: v for kk, v in acc.items() if v != 0}
            assert acc == {i + 1: 1}, ("sp table", i, acc)

    def sp(self, x, y):
        """linear form of v_x . v_y (x, y in 0..L; L = p) in {0: const, i: coeff of S_i (1-based)}"""
        if x == self.L and y == self.L:
            return {0: Fr(1)}
        a, b = min(x, y), max(x, y)
        return self.SP[(a, b)]

    def vdot_q(self, v, i):
        acc = {}
        for b in range(self.L + 1):
            qb = self.Q[i][b]
            if qb == 0:
                continue
            for kk, val in self.sp(v, b).items():
                acc[kk] = acc.get(kk, 0) + qb * val
        return {kk: val for kk, val in acc.items() if val != 0}

    # ------------------------------------------------------------ IBP templates
    def _templates(self):
        """per (a, v): scale s, d-term flag, zero-shift list [(i, f)], shift list [(i, j, f)] (j = -1: const)"""
        self.templates = []
        for a in range(self.L):
            for v in range(self.L + 1):
                terms = []
                for i in range(self.N):
                    qa = self.Q[i][a]
                    if qa == 0:
                        continue
                    for kk, cj in self.vdot_q(v, i).items():
                        terms.append((i, kk - 1, 2 * qa * cj))
                den = 1
                for (_, _, f) in terms:
                    den = _lcm(den, f.denominator)
                s = 2 * den
                zero = [(i, int(f * s)) for (i, j, f) in terms if j == i]
                shift = [(i, j, int(f * s)) for (i, j, f) in terms if j != i]
                for (_, _, f) in terms:
                    assert (f * s).denominator == 1 and (f * s / 2).denominator == 1
                self.templates.append({"a": a, "v": v, "s": s, "dterm": (v == a), "zero": zero, "shift": shift})

    # ------------------------------------------------------------ sectors
    def _zero_table(self):
        zs = self.spec.get("zero_sectors")
        nb = len(self.lines)
        self.nonzero = np.zeros(1 << nb, dtype=bool)
        if zs is None:
            raise ValueError("family spec has no zero_sectors table")
        for pres in zs["nonzero_subsectors_present_line_slots"]:
            m = 0
            for sl in pres:
                i = sl - 1
                if self.kind[i] == "line":
                    m |= 1 << self.bit[i]
                else:
                    assert self.kind[i] == "delta"
            self.nonzero[m] = True
        assert zs["subsectors_tested"] == (1 << nb), "zero table incomplete"
        self.nonzero_sectors = [m for m in range(1 << nb) if self.nonzero[m]]

    def sector(self, nu):
        m = 0
        for i in self.lines:
            if nu[i] > 0:
                m |= 1 << self.bit[i]
        return m

    def sectors_arr(self, A):
        m = np.zeros(A.shape[0], dtype=np.int64)
        for i in self.lines:
            m |= (A[:, i] > 0).astype(np.int64) << self.bit[i]
        return m

    def is_zero(self, nu):
        return not self.nonzero[self.sector(nu)]

    def measures(self, nu):
        dots = sum(nu[i] - 1 for i in self.lines if nu[i] > 1)
        rank = sum(-nu[i] for i in self.lines + self.isps if nu[i] < 0)
        mp = sum(nu[i] for i in self.deltas if nu[i] > 0)
        mm = sum(-nu[i] for i in self.deltas if nu[i] < 0)
        return (dots, rank, mp, mm)

    def measures_arr(self, A):
        z = np.zeros(A.shape[0], dtype=np.int64)
        dots, rank, mp, mm = z.copy(), z.copy(), z.copy(), z.copy()
        for i in self.lines:
            x = A[:, i].astype(np.int64)
            dots += np.maximum(x - 1, 0)
            rank += np.maximum(-x, 0)
        for i in self.isps:
            rank += np.maximum(-A[:, i].astype(np.int64), 0)
        for i in self.deltas:
            x = A[:, i].astype(np.int64)
            mp += np.maximum(x, 0)
            mm += np.maximum(-x, 0)
        return dots, rank, mp, mm

    def fmt(self, nu):
        parts = []
        for i, x in enumerate(nu):
            if self.kind[i] == "delta":
                kd = "delta" if self.k[i] == 1 else "%d*delta" % self.k[i]
                parts.append(kd if x == 0 else "%s%+d" % (kd, x))
            else:
                parts.append(str(x))
        return "J(" + ",".join(parts) + ")"

    # ------------------------------------------------------------ seeds
    def corners(self, targets, margin=(0, 0, 0, 0)):
        """per nonzero sector: Pareto corners (dots, rank, m+, m-) of the targets in the sector or in any
        supersector, enlarged by margin"""
        per = {}
        for nu in targets:
            per.setdefault(self.sector(nu), set()).add(self.measures(nu))
        out = {}
        for s in self.nonzero_sectors:
            cs = set()
            for t, ms in per.items():
                if (s & t) == s:
                    cs |= ms
            if cs:
                out[s] = [tuple(c[i] + margin[i] for i in range(4)) for c in pareto_max(cs)]
        return out

    def seeds(self, s, corners):
        """all labels of sector s whose measures are dominated by one of the corners (numpy int16 array)"""
        present = [i for i in self.lines if s >> self.bit[i] & 1]
        absent = [i for i in self.lines if not (s >> self.bit[i] & 1)] + self.isps
        nd = len(self.deltas)
        D = max(c[0] for c in corners)
        R = max(c[1] for c in corners)
        P = max(c[2] for c in corners)
        M = max(c[3] for c in corners)
        blocks = []
        mvecs = {}
        if nd:
            for mv in itertools.product(range(-M, P + 1), repeat=nd):
                key = (sum(x for x in mv if x > 0), sum(-x for x in mv if x < 0))
                mvecs.setdefault(key, []).append(mv)
        else:
            mvecs[(0, 0)] = [()]
        for ds in range(D + 1):
            c1 = [c for c in corners if c[0] >= ds]
            if not c1:
                continue
            A = compositions(len(present), ds)
            for rs in range(R + 1):
                c2 = [c for c in c1 if c[1] >= rs]
                if not c2:
                    continue
                B = compositions(len(absent), rs)
                for (mp, mm), mvl in mvecs.items():
                    if not any(c[2] >= mp and c[3] >= mm for c in c2):
                        continue
                    C = np.array(mvl, dtype=np.int16).reshape(len(mvl), nd)
                    na, nb_, nc = A.shape[0], B.shape[0], C.shape[0]
                    X = np.zeros((na * nb_ * nc, self.N), dtype=np.int16)
                    ia = np.repeat(np.arange(na), nb_ * nc)
                    ib = np.tile(np.repeat(np.arange(nb_), nc), na)
                    ic = np.tile(np.arange(nc), na * nb_)
                    for col, i in enumerate(present):
                        X[:, i] = 1 + A[ia, col]
                    for col, i in enumerate(absent):
                        X[:, i] = -B[ib, col]
                    for col, i in enumerate(self.deltas):
                        X[:, i] = C[ic, col]
                    blocks.append(X)
        if not blocks:
            return np.zeros((0, self.N), dtype=np.int16)
        return np.concatenate(blocks)

    # ------------------------------------------------------------ split seeding (task RED, L = 4)
    def measures5(self, nu):
        """(dots, rank on ISPs, rank on absent integer lines, m+, m-)"""
        dots = sum(nu[i] - 1 for i in self.lines if nu[i] > 1)
        ri = sum(-nu[i] for i in self.isps if nu[i] < 0)
        ra = sum(-nu[i] for i in self.lines if nu[i] < 0)
        mp = sum(nu[i] for i in self.deltas if nu[i] > 0)
        mm = sum(-nu[i] for i in self.deltas if nu[i] < 0)
        return (dots, ri, ra, mp, mm)

    def corners5(self, targets, margin=(0, 0, 0, 0, 0)):
        """per nonzero sector: Pareto corners of measures5 over the targets in the sector or any supersector,
        enlarged by margin.  A corner inherited from a supersector T keeps its own absent-line rank, so the
        lines removed in going from T to the sector get no extra numerator window beyond it (+ margin)."""
        per = {}
        for nu in targets:
            per.setdefault(self.sector(nu), set()).add(self.measures5(nu))
        out = {}
        for s in self.nonzero_sectors:
            cs = set()
            for t, ms in per.items():
                if (s & t) == s:
                    cs |= ms
            if cs:
                out[s] = [tuple(c[i] + margin[i] for i in range(5)) for c in pareto_max(cs, 5)]
        return out

    def seeds5(self, s, corners):
        present = [i for i in self.lines if s >> self.bit[i] & 1]
        absent = [i for i in self.lines if not (s >> self.bit[i] & 1)]
        isps = self.isps
        nd = len(self.deltas)
        D = max(c[0] for c in corners)
        RI = max(c[1] for c in corners)
        RA = max(c[2] for c in corners)
        P = max(c[3] for c in corners)
        M = max(c[4] for c in corners)
        mvecs = {}
        if nd:
            for mv in itertools.product(range(-M, P + 1), repeat=nd):
                key = (sum(x for x in mv if x > 0), sum(-x for x in mv if x < 0))
                mvecs.setdefault(key, []).append(mv)
        else:
            mvecs[(0, 0)] = [()]
        blocks = []
        for ds in range(D + 1):
            c1 = [c for c in corners if c[0] >= ds]
            if not c1:
                continue
            A = compositions(len(present), ds)
            for ri in range(RI + 1):
                c2 = [c for c in c1 if c[1] >= ri]
                if not c2:
                    continue
                B1 = compositions(len(isps), ri)
                for ra in range(RA + 1):
                    c3 = [c for c in c2 if c[2] >= ra]
                    if not c3:
                        continue
                    B2 = compositions(len(absent), ra)
                    if B2.shape[0] == 0:
                        continue
                    for (mp, mm), mvl in mvecs.items():
                        if not any(c[3] >= mp and c[4] >= mm for c in c3):
                            continue
                        C = np.array(mvl, dtype=np.int16).reshape(len(mvl), nd)
                        sizes = [A.shape[0], B1.shape[0], B2.shape[0], C.shape[0]]
                        tot = int(np.prod(sizes))
                        X = np.zeros((tot, self.N), dtype=np.int16)
                        idx = np.indices(sizes).reshape(4, -1)
                        for col, i in enumerate(present):
                            X[:, i] = 1 + A[idx[0], col]
                        for col, i in enumerate(isps):
                            X[:, i] = -B1[idx[1], col]
                        for col, i in enumerate(absent):
                            X[:, i] = -B2[idx[2], col]
                        for col, i in enumerate(self.deltas):
                            X[:, i] = C[idx[3], col]
                        blocks.append(X)
        if not blocks:
            return np.zeros((0, self.N), dtype=np.int16)
        return np.concatenate(blocks)


_COMP = {}


def compositions(n, tot):
    """array of all n-tuples of non-negative ints with sum == tot"""
    key = (n, tot)
    if key not in _COMP:
        if n == 0:
            arr = np.zeros((1 if tot == 0 else 0, 0), dtype=np.int16)
        else:
            rows = []
            for c in itertools.combinations(range(tot + n - 1), n - 1):
                prev = -1
                r = []
                for x in c:
                    r.append(x - prev - 1)
                    prev = x
                r.append(tot + n - 1 - prev - 1)
                rows.append(r)
            arr = np.array(rows, dtype=np.int16).reshape(len(rows), n)
        _COMP[key] = arr
    return _COMP[key]


def pareto_max(tuples, n=4):
    tl = sorted(set(tuples))
    return [a for a in tl if not any(b != a and all(b[i] >= a[i] for i in range(n)) for b in tl)]


class Codec:
    """mixed-radix int64 encoding of labels within per-slot bounds [lo_i, hi_i]"""

    def __init__(self, lo, hi):
        self.lo = np.array(lo, dtype=np.int64)
        self.span = np.array(hi, dtype=np.int64) - self.lo + 1
        self.rad = np.ones(len(lo), dtype=np.int64)
        tot = 1
        for i in range(len(lo) - 1, -1, -1):
            self.rad[i] = tot
            tot *= int(self.span[i])
        assert tot < (1 << 62), "label range too large for int64 keys"

    def enc(self, A):
        return ((A.astype(np.int64) - self.lo) * self.rad).sum(axis=1)

    def dec(self, keys):
        keys = np.asarray(keys, dtype=np.int64)
        out = np.empty((keys.shape[0], len(self.lo)), dtype=np.int64)
        r = keys.copy()
        for i in range(len(self.lo)):
            out[:, i] = r // self.rad[i] + self.lo[i]
            r = r % self.rad[i]
        return out


def generate(fam, corners, log=print, split=False):
    """vectorised IBP generation over all seeds of all sectors.
    Returns dict with codec, eq arrays (row_len, keys, c0, c1) and counts."""
    t0 = time.time()
    seeds_all = []
    for s, cs in sorted(corners.items()):
        X = fam.seeds5(s, cs) if split else fam.seeds(s, cs)
        if X.shape[0]:
            seeds_all.append(X)
    S = np.concatenate(seeds_all) if seeds_all else np.zeros((0, fam.N), dtype=np.int16)
    del seeds_all
    return generate_seeds(fam, S, log=log, t0=t0)


def generate_seeds(fam, S, log=print, t0=None):
    t0 = t0 or time.time()
    ns = S.shape[0]
    lo = S.min(axis=0).astype(np.int64) - 1
    hi = S.max(axis=0).astype(np.int64) + 1
    codec = Codec(lo, hi)
    kS = codec.enc(S)
    secS = fam.sectors_arr(S)
    S64 = S.astype(np.int64)
    # -nu_i coefficient parts per slot (times 1): integer: (-n_i, 0); delta: (-m_i - 2k_i, k_i/2) (x s f)
    lineb = {i: (1 << fam.bit[i]) for i in fam.lines}
    rows_k, rows_c0, rows_c1, rows_eq = [], [], [], []
    neq = 0
    for t in fam.templates:
        s = t["s"]
        ent_k, ent_c0, ent_c1 = [], [], []
        # zero-shift term
        z0 = np.zeros(ns, dtype=np.int64)
        z1 = np.full(ns, s if t["dterm"] else 0, dtype=np.int64)
        for (i, f) in t["zero"]:
            if fam.kind[i] == "delta":
                z0 += f * (-S64[:, i] - 2 * fam.k[i])
                z1 += (f * fam.k[i]) // 2
            else:
                z0 += f * (-S64[:, i])
        ok = ((z0 != 0) | (z1 != 0)) & fam.nonzero[secS]
        ent_k.append(np.where(ok, kS, -1))
        ent_c0.append(z0)
        ent_c1.append(z1)
        for (i, j, f) in t["shift"]:
            if fam.kind[i] == "delta":
                c0 = f * (-S64[:, i] - 2 * fam.k[i])
                c1 = np.full(ns, (f * fam.k[i]) // 2, dtype=np.int64)
            else:
                c0 = f * (-S64[:, i])
                c1 = np.zeros(ns, dtype=np.int64)
            k = kS + codec.rad[i]
            sec = secS
            if j >= 0:
                k = k - codec.rad[j]
                if fam.kind[j] == "line":
                    sec = np.where(S64[:, j] == 1, secS & ~lineb[j], secS)
            ok = ((c0 != 0) | (c1 != 0)) & fam.nonzero[sec]
            ent_k.append(np.where(ok, k, -1))
            ent_c0.append(c0)
            ent_c1.append(c1)
        K = np.stack(ent_k, axis=1)
        C0 = np.stack(ent_c0, axis=1)
        C1 = np.stack(ent_c1, axis=1)
        del ent_k, ent_c0, ent_c1
        valid = K >= 0
        rl = valid.sum(axis=1)
        keep = rl > 0
        rows_eq.append(rl[keep].astype(np.uint32))
        rows_k.append(K[valid])       # row-major: grouped by seed, in term order
        rows_c0.append(C0[valid])
        rows_c1.append(C1[valid])
        neq += int(keep.sum())
        del K, C0, C1, valid
    row_len = np.concatenate(rows_eq)
    keys = np.concatenate(rows_k)
    c0 = np.concatenate(rows_c0)
    c1 = np.concatenate(rows_c1)
    del rows_eq, rows_k, rows_c0, rows_c1
    log("  seeds %d, equations %d, nonzeros %d, generation %.1f s" % (ns, neq, keys.shape[0], time.time() - t0))
    return {"codec": codec, "row_len": row_len, "keys": keys, "c0": c0, "c1": c1, "seeds": ns,
            "equations": neq, "gen_s": time.time() - t0}


def load_family(path_or_id, fam_dir=None):
    if os.path.exists(path_or_id):
        spec = json.load(open(path_or_id))
    else:
        fam_dir = fam_dir or os.path.join(os.path.dirname(__file__), "../../../../../results/lean/n4lo_capability/bubbles_all/families")
        spec = json.load(open(os.path.join(fam_dir, path_or_id + ".json")))
    return Family(spec)


if __name__ == "__main__":
    f = load_family(sys.argv[1])
    print(f.fid, "L", f.L, "N", f.N, "lines", len(f.lines), "deltas", f.deltas, "isps", f.isps,
          "templates", len(f.templates), "scales", sorted({t["s"] for t in f.templates}),
          "nonzero sectors", len(f.nonzero_sectors))
