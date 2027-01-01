"""Exact five-loop sector equivalence with a distinguished external momentum.

All input rows are momenta on a chord graph (or cotree-routed literature
graph). Over GF(2) they represent the regular cographic matroid with p
adjoined. The binary representation is used for candidate search only.
Acceptance always uses an integer affine substitution at fixed p.
"""
from collections import Counter, defaultdict
from functools import lru_cache

UNIT = tuple(tuple(int(j == i) for j in range(6)) for i in range(6))
P = UNIT[5]
Z = (0,)*6


def mul(rows, phi):
    return tuple(tuple(sum(a*b for a,b in zip(r,c)) for c in zip(*phi)) for r in rows)


def scale(r, sign):
    return tuple(sign*x for x in r)


def inv(rows):
    # A basis of a network matrix is totally unimodular.
    a = [list(r)+list(e) for r,e in zip(rows, UNIT, strict=True)]
    for i in range(6):
        j = next(j for j in range(i,6) if a[j][i])
        a[i],a[j] = a[j],a[i]
        assert abs(a[i][i]) == 1
        if a[i][i] < 0:
            a[i] = [-x for x in a[i]]
        for k,r in enumerate(a):
            if k != i and (v := r[i]):
                a[k] = [x-v*y for x,y in zip(r,a[i])]
    return tuple(tuple(r[6:]) for r in a)


def binary(row):
    return sum((x&1)<<i for i,x in enumerate(row))


BP = binary(P)
PARITY = tuple(tuple(i for i in range(64) if (i & j).bit_count() & 1) for j in range(64))


def connected(points):
    """No scale if a loop direction drops out or an independent block lacks p.

    Eliminate the binary rows in the order p, then propagators. Keep the
    coordinates in the independent basis as a bit mask. Join basis directions
    that occur together in some line. On these regular matroids the same
    supports hold over Q (minors 0,+1,-1).
    """
    basis = {}
    edges = []
    for value in (BP, *points):
        coord = 0
        while value:
            i = value.bit_length()
            if i not in basis:
                basis[i] = value, coord | 1 << len(basis)
                break
            pivot,mask = basis[i]
            value ^= pivot
            coord ^= mask
        else:
            edges.append(coord)
    if len(basis) < 6:
        return False
    reached = 1
    while True:
        before = reached
        for edge in edges:
            if edge & reached:
                reached |= edge
        if reached == before:
            return reached == 63


class Support:
    def __init__(self, rows):
        self.rows = rows
        self.bits = tuple(map(binary,rows))
        self.pos = {b:i for i,b in enumerate(self.bits)}
        assert len(self.pos) == len(rows) and BP not in self.pos and 0 not in self.pos
        # Cardinality of the cut by each binary functional, coloured by
        # its value on p. Frozenset-free signatures keep repeated checks cheap.
        counts = [i&BP for i in range(64)]
        for b in self.bits:
            for i in PARITY[b]:
                counts[i] += 1
        self.key = bytes(sorted(counts))
        self.counts = counts

    @property
    @lru_cache(maxsize=2048)
    def colours(self):
        return {b:bytes(sorted(self.counts[i] for i in PARITY[b])) for b in self.bits}


def match(src, dst, all_maps=False):
    """Yield (phi, signed slots) with src @ phi = signed permutation of dst."""
    if src.key != dst.key:
        return
    if src.rows == dst.rows and not all_maps:
        yield UNIT,tuple(range(1,len(src.rows)+1))
        return
    sc,dc = src.colours,dst.colours
    if Counter(sc.values()) != Counter(dc.values()):
        return
    cand = defaultdict(list)
    for b in dst.bits:
        cand[dc[b]].append(b)
    # Order a source basis to expose as many constraints as possible.
    span = [0,BP]
    steps = []
    while len(span) < 64:
        x = min((b for b in src.bits if b not in span),
                key=lambda b:(len(cand[sc[b]]), -sum(b^s in sc for s in span)))
        new = [s^x for s in span]
        steps.append((x, [sc.get(b) for b in new], cand[sc[x]]))
        span += new
    ib = inv((P, *(src.rows[src.pos[b]] for b,_,_ in steps)))
    a = mul(src.rows,ib)

    def extend(k, target):
        if k == 5:
            # Binary lift. Signs on independent basis rows determine every
            # line sign. Propagate from p and verify every momentum exactly.
            perm = tuple(dst.pos[target[span.index(b)]] for b in src.bits)
            db = (P, *(dst.rows[perm[src.pos[x]]] for x,_,_ in steps))
            d = mul(tuple(dst.rows[i] for i in perm), inv(db))
            signs = [1,0,0,0,0,0]
            while 0 in signs:
                old = signs[:]
                for v,w in zip(a,d):
                    s = next((u*t*f for u,t,f in zip(v,w,signs) if u*t*f),0)
                    if s:
                        for i,(u,t) in enumerate(zip(v,w)):
                            if u*t:
                                if signs[i] not in (0,u*t*s):
                                    return
                                signs[i] = u*t*s
                assert signs != old, 'disconnected support'
            assert all(abs(s)==1 for s in signs)
            phi = mul(ib, tuple(scale(r,s) for r,s in zip(db,signs)))
            assert phi[-1] == P
            mapping = []
            for r,i in zip(mul(src.rows,phi),perm):
                if r == dst.rows[i]:
                    mapping.append(i+1)
                else:
                    assert r == scale(dst.rows[i],-1)
                    mapping.append(-i-1)
            yield phi,tuple(mapping)
            return
        _, expected, options = steps[k]
        for y in options:
            if y in target:
                continue
            new = [y^s for s in target]
            if all(dc.get(q)==sig for q,sig in zip(new,expected)):
                yield from extend(k+1,target+new)
    yield from extend(0,[0,BP])


class Registry:
    def __init__(self):
        self.classes = []
        self.bucket = defaultdict(list)
        self.origin = []
        self.deletions = []

    def intern(self, rows, origin=None):
        if not connected(tuple(map(binary,rows))):
            return None
        src = Support(rows)
        for cid in self.bucket[src.key]:
            result = next(match(src,self.classes[cid]), None)
            if result is not None:
                return (cid,*result)
        if origin is None:
            return None
        cid = len(self.classes)
        self.classes.append(src)
        self.origin.append(origin)
        self.bucket[src.key].append(cid)
        return cid, UNIT, tuple(range(1,len(rows)+1))

    def close(self):
        for cid,(sup,(fid,slots)) in enumerate(zip(self.classes,self.origin,strict=True)):
            if len(self.deletions) > cid:
                continue
            self.deletions.append([
                self.intern(sup.rows[:i]+sup.rows[i+1:],(fid,slots[:i]+slots[i+1:]))
                for i in range(len(slots))
            ])
