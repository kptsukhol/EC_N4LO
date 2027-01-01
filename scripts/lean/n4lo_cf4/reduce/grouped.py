"""Intern lower-loop integral charts with exact p-preserving momentum maps.

Pass a common Groups instance to all source sectors that share an output.
Keep history as tuples of pairs (ka,kb), one per factor G(1+ka eps,1+kb eps).
The returned signed permutation is one-based. Group IDs are allocated in
insertion order. Reduced numerator coefficients already include the map.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import product
from bubble import _project,_reduced_basis,write_bubble
from triangle import canon_lib,inverse


def _bits(row):
    return sum((x&1)<<i for i,x in enumerate(row))


def _sgn(row,s):
    return tuple(s*x for x in row)


@lru_cache(16384)
def _identity(dim):
    return tuple(tuple(int(i==j) for j in range(dim)) for i in range(dim))


@lru_cache(16384)
def _signatures(rows,slopes):
    # A GL(Z) map fixes p. Its mod-2 action permutes the dual functionals
    # preserving h(p) and the histogram of epsilon slopes on h(q_i)=1.
    size=1<<len(rows[0])
    bits=tuple(map(_bits,rows))
    assert len(set(bits))==len(rows) and 0 not in bits and size//2 not in bits
    hist=[int(h>=size//2) for h in range(size)]
    cuts=[[] for _ in rows]
    for j,(b,s) in enumerate(zip(bits,slopes,strict=True)):
        assert s>=0
        for h in range(size):
            if (b&h).bit_count()&1:
                hist[h]+=2*(len(rows)+1)**s
                cuts[j].append(h)
    colors=tuple((s,tuple(sorted(hist[h] for h in c))) for s,c in zip(slopes,cuts))
    return (len(rows[0]),tuple(sorted(hist)),tuple(sorted(colors))),colors


@lru_cache(8192)
def _basis(src,colors):
    dim=len(src[0])
    p=_identity(dim)[-1]
    count=Counter(colors)
    order=sorted(range(len(src)),key=lambda j:count[colors[j]])
    span={0,_bits(p)}
    ids=[]
    for j in order:
        b=_bits(src[j])
        if b not in span:
            ids.append(j)
            span.update([v^b for v in span])
        if len(ids)==dim-1:break
    assert len(ids)==dim-1
    inv=inverse(tuple(src[j] for j in ids)+(p,))
    assert all(x.denominator==1 for row in inv for x in row)
    inv=tuple(tuple(map(int,r)) for r in inv)
    return ids,inv,tuple(_project(r,inv) for r in src)


def _lift(src,slopes,dst,dslopes):
    """Find one exact lift, including dot orientations and epsilon slopes."""
    if (src,slopes)==(dst,dslopes):
        return _identity(len(src[0])),tuple(range(1,len(src)+1))
    skey,sc=_signatures(src,slopes)
    dkey,dc=_signatures(dst,dslopes)
    if skey!=dkey:return None
    dim=len(src[0])
    p=_identity(dim)[-1]
    ids,inv,coords=_basis(src,sc)
    supports=[tuple(j for j,x in enumerate(r) if x) for r in coords]
    options=[tuple(i for i,c in enumerate(dc) if c==sc[j]) for j in ids]
    target={_bits(row):i for i,row in enumerate(dst)}
    bp=_bits(p)
    for chosen in product(*options):
        if len(set(chosen))<dim-1:continue
        bits=tuple(_bits(dst[j]) for j in chosen)+(bp,)
        perm=[]
        for c,s in zip(sc,supports):
            b=0
            for j in s:b^=bits[j]
            if b not in target or dc[target[b]]!=c:break
            perm.append(target[b])
        if len(perm)!=len(src) or len(set(perm))!=len(src):continue
        for signs in product((1,-1),repeat=dim-1):
            db=tuple(_sgn(dst[i],s) for i,s in zip(chosen,signs))+(p,)
            pm=[]
            for j,r in zip(perm,coords):
                image=_project(r,db)
                if image==dst[j]:pm.append(j+1)
                elif image==_sgn(dst[j],-1):pm.append(-j-1)
                else:break
            if len(pm)!=len(src):continue
            phi=tuple(_project(r,db) for r in inv)
            assert phi[-1]==p and abs(canon_lib.det_int(phi))==1
            assert all(_project(row,phi)==_sgn(dst[abs(i)-1],1 if i>0 else -1)
                       and slopes[j]==dslopes[abs(i)-1] for j,(row,i) in enumerate(zip(src,pm)))
            return phi,tuple(pm)
    return None


class Groups:
    def __init__(self,records=()):
        self.records=[]
        self._bucket=defaultdict(list)
        self._cache={}
        self._data=[]
        for i,rec in enumerate(records):
            gid,*_=self.match(rec['basis']['physical'],rec['shifts'],rec['history'])
            assert gid==i and self.records[gid]['basis']==rec['basis']

    def match(self,physical,shifts,history=()):
        """Intern a set of distinct active rows. Return gid, phi, signed slots.

        For a representative with slot j, source momentum r_i satisfies
        r_i phi = sign(pm_i) r'_j, with j = abs(pm_i) and external p fixed.
        """
        rows=tuple(map(tuple,physical))
        slopes=tuple(shifts)
        assert len(rows)==len(slopes) and all(len(r)==len(rows[0]) for r in rows)
        gamma=tuple(sorted(tuple(sorted(pair)) for pair in history))
        cachekey=rows,slopes,gamma
        if cachekey in self._cache:return self._cache[cachekey]
        key=gamma,_signatures(rows,slopes)[0]
        for gid in self._bucket[key]:
            dst,ds=self._data[gid]
            result=_lift(rows,slopes,dst,ds)
            if result is not None:break
        else:
            gid=len(self.records)
            self._bucket[key].append(gid)
            self._data.append((rows,slopes))
            basis=_reduced_basis(rows)[0]
            self.records.append(dict(basis=basis,shifts=list(slopes),history=gamma))
            result=_identity(len(rows[0])),tuple(range(1,len(rows)+1))
        self._cache[cachekey]=gid,*result
        return self._cache[cachekey]

    def write_bubble(self,out,basis,shifts,mask,op,history=()):
        """As bubble.write_bubble, prepending gid and mapping all factors."""
        gid=None
        def group(rows,slopes,ka,kb):
            nonlocal gid
            gid,phi,pm=self.match(rows,slopes,(*history,(ka,kb)))
            dst,ds=self._data[gid]
            return dst,list(ds),phi,pm
        result=write_bubble(out,basis,shifts,mask,op,_group=group)
        return gid,*result


def first_m3(m3,output):
    """Registry for the first cuts.cuts bubble option in m3 input order."""
    import json
    from collections import Counter
    from cuts import physical_shifts,cuts
    class Sink:
        def write(self,_):
            pass
    groups=Groups()
    sink=Sink()
    maps={}
    for key,d in json.loads((m3/'index.json').read_text()).items():
        b=d['basis']
        rows=tuple(map(tuple,b['physical']))
        shifts=physical_shifts(d['powers'])
        child={}
        for mask,typ in json.loads((m3/(key+'.cuts')).read_text())['classes'].items():
            if typ!='bubble':continue
            m=int(mask)
            op=cuts(rows,m,shifts)[1][0]
            gid,*_=groups.write_bubble(sink,b,shifts,m,op)
            child[mask]=gid
        maps[key]=child
    output.write_text(json.dumps(dict(records=groups.records,maps=maps),separators=(',',':'))+'\n')
    print('sectors',sum(map(len,maps.values())),'distinct',len(groups._cache),
          'groups',len(groups.records),Counter((sum(r['shifts']),r['history']) for r in groups.records))


if __name__=='__main__':
    import sys
    from pathlib import Path
    first_m3(Path(sys.argv[1]),Path(sys.argv[2]))
