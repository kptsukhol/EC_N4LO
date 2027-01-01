"""Lookup and simultaneous numerator transport for the 63 CF^4 families.

Indices are I(nu) = integral product D^(-nu), ordered as in registry.json.
A bit mask uses bit 0 for physical slot 1. Slots and signed maps are 1-based.
This module requires only Python's standard library and the local canon_lib.
"""
import gzip
import json
import sys
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
OUT = ROOT/'results/lean/n4lo_cf4/families'
sys.path[:0] = [str(HERE),str(ROOT/'scripts/lean/n4lo_capability/canon')]
from sector import UNIT, Support, match, mul
import canon_lib


def mask(nu):
    if len(nu)!=20 or any(x>0 for x in nu[14:]):
        raise ValueError('20 integer indices with nonpositive slots 15-20 required')
    return sum(1<<i for i,n in enumerate(nu[:14]) if n>0)


def sg(x):
    return 1 if x>0 else -1


class Basis(canon_lib.Family):
    def __init__(self, fam):
        self.forms = fam['forms']
        self.off = list(map(int,fam['p2_offsets']))
        self.Minv = [[Fraction(x) for x in r] for r in fam['inverse_matrix']]
        self._prep_fast()


class Shared:
    def __init__(self,out=OUT):
        reg = json.loads((out/'registry.json').read_text())
        self.parents,self.families = reg['parents'],reg['families']
        self.lib = json.loads((out/'masters.json').read_text())
        with gzip.open(out/'sectors.json.gz','rt') as fh:
            self.sectors = json.load(fh)
        self.by_sector = defaultdict(list)
        for i,m in self.lib['int'].items():
            if m is not None:
                self.by_sector[m['sector']].append((int(i),tuple(m['index'])))

    @lru_cache(None)
    def basis(self,fid):
        return Basis(self.families[fid])

    @lru_cache(32768)
    def path(self,fid,bits):
        """Return None if scaleless, else (cid, signed slots, list of phi).

        Signed slots are in the destination family, ordered like the surviving
        physical lines in fid. Matrices act left to right on row vectors.
        """
        if bits<0 or bits>=1<<14:
            raise ValueError('invalid sector')
        cid = self.families[fid]['sector']
        # to_source[j] gives the signed original slot for local row j.
        to_source = list(range(1,15))
        steps = []
        while True:
            j = next((i for i,s in enumerate(to_source) if not bits>>(abs(s)-1)&1),None)
            if j is None:
                break
            node = self.sectors[cid]['drop'][j]
            if node is None:
                return None
            cid,phi,pm = node
            if phi:
                steps.append(phi)
            to_source.pop(j)
            if pm:
                tmp = [None]*len(pm)
                for v,s in zip(pm,to_source,strict=True):
                    tmp[abs(v)-1] = s*sg(v)
                to_source = tmp
        slots = self.sectors[cid]['slots']
        pm = tuple(sg(s)*slot for s,slot in sorted(zip(to_source,slots),key=lambda z:abs(z[0])))
        return cid,pm,steps

    def sector(self,fid,bits):
        """Return None (zero integral) or (class_id, family, phi, signed slots)."""
        path = self.path(fid,bits)
        if path is None:
            return None
        cid,pm,steps = path
        phi = UNIT
        for step in steps:
            phi = mul(phi,step)
        return cid,self.sectors[cid]['family'],phi,pm

    @lru_cache(8192)
    def factor(self,fid,dst,phi,slot):
        """Image of D_slot as (constant, {1-based destination slot: coeff})."""
        u,w = self.basis(fid).pairs[slot-1]
        return self.basis(dst).express_pair(*mul((u,w),phi))

    def image(self,fid,nu,recursive=True):
        """Canonical linear combination {(family, 20-tuple): rational}.

        Only lower-sector terms newly produced by numerator cancellation are
        transported again. No IBPs, master assumptions or d-specialization.
        """
        b = mask(nu)
        item = self.sector(fid,b)
        if item is None:
            return {}
        cid,dst,phi,pm = item
        if fid==dst and phi==UNIT:
            return {(fid,tuple(nu)):Fraction(1)}
        base = [0]*20
        for n,slot in zip((n for n in nu if n>0),pm,strict=True):
            base[abs(slot)-1] = n
        poly = {tuple(base):Fraction(1)}
        for i,n in enumerate(nu,1):
            if n>=0:
                continue
            c0,D = self.factor(fid,dst,phi,i)
            for _ in range(-n):
                tmp = defaultdict(Fraction)
                for ix,coeff in poly.items():
                    if c0:
                        tmp[ix] += coeff*c0
                    for slot,c in D.items():
                        tmp[ix[:slot-1]+(ix[slot-1]-1,)+ix[slot:]] += coeff*c
                poly = {k:c for k,c in tmp.items() if c}
        out = defaultdict(Fraction)
        for ix,coeff in poly.items():
            if recursive and mask(ix) != mask(base):
                for k,c in self.image(dst,ix,True).items():
                    out[k] += coeff*c
            else:
                out[dst,ix] += coeff
        return {k:c for k,c in out.items() if c}

    @lru_cache(None)
    def dotted(self,cid):
        """All weighted support images of the ordinary literature masters."""
        sector = self.sectors[cid]
        fid,slots = sector['family'],sector['slots']
        out = {}
        for i,nu in self.by_sector[cid]:
            if max(nu)==1:
                assert nu not in out
                out[nu] = i
        dots = [(i,n) for i,n in self.by_sector[cid] if max(n)>1]
        if dots:
            rows = self.families[fid]['physical_momentum_rows']
            sup = Support(tuple(tuple(map(int,rows[k-1])) for k in slots))
            for _,pm in match(sup,sup,all_maps=True):
                for i,nu in dots:
                    x = [0]*20
                    for a,b in zip(slots,pm,strict=True):
                        x[slots[abs(b)-1]-1] = nu[a-1]
                    assert out.setdefault(tuple(x),i)==i
        return out

    def master(self,fid,nu):
        """0 if proved zero, Int number for a direct match, else None."""
        path = self.path(fid,mask(nu))
        if path is None:
            return 0
        if min(nu)<0:
            return None
        cid,pm,_ = path
        n = [0]*20
        for slot,x in zip(pm,(x for x in nu if x>0),strict=True):
            n[abs(slot)-1] = x
        return self.dotted(cid).get(tuple(n))
