"""Reduce one modular point of the four-loop bubble output into five-loop images."""
from collections import defaultdict
from functools import lru_cache
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import numpy as np
from chart import Chart,serialize
from solve import TEMP,sha
from assemble import F,e,restored,product,powers_diff,SCALE

WORK = Path(os.getenv('LOWER3_WORK','/tmp/cf4_lower3'))
RECORD = np.dtype([('gid','<i4'),('n','i1',20),('w','<i4')])
assert RECORD.itemsize==28


def sources(paths,p,limit=None):
    """Group and collect duplicate coefficients, skipping four-loop output."""
    parts = []
    counts = {}
    for path in paths:
        assert path.stat().st_size%28==0
        raw = np.memmap(path,dtype=RECORD,mode='r')
        lower = raw[raw['gid']>=0]
        assert (lower['n'][:,9:]==0).all() and ((lower['w']>0)&(lower['w']<p)).all()
        counts[str(path)] = [sha(path),len(raw),len(lower)]
        if limit is not None:
            lower = lower[np.isin(lower['gid'],limit)]
        parts.append(lower)
    data = np.concatenate(parts)
    if not len(data):return counts,{}
    fields = np.empty((len(data),10),dtype=np.int32)
    fields[:,0] = data['gid']
    fields[:,1:] = data['n'][:,:9]
    ix = np.lexsort(fields.T[::-1])
    rows = fields[ix]
    ptr = np.r_[0,1+np.flatnonzero((rows[1:]!=rows[:-1]).any(axis=1))]
    weights = np.add.reduceat(data['w'][ix].astype(np.int64),ptr)%p
    vec = np.column_stack([rows[ptr],weights])[weights!=0]
    by_gid = {}
    if len(vec):
        for a in np.split(vec,1+np.flatnonzero(vec[1:,0]!=vec[:-1,0])):
            by_gid[int(a[0,0])] = a[:,1:]
    return counts,by_gid


def seeds(fam,V,stage):
    if stage==0:
        return fam.seeds_for(V)
    more = [V]
    for j in range(fam.N):
        for direction in (-1,1):
            mask = V[:,j]>=2 if direction==-1 else V[:,j]<0
            if j in fam.deltas:
                mask |= (V[:,j]>0) if direction==-1 else (V[:,j]<1)
            new = V[mask].copy()
            new[:,j] += direction
            more.append(new)
    pool = np.unique(np.concatenate(more),axis=0)
    if stage==1:
        return fam.seeds_for(pool)
    if stage==2:
        return seeds(fam,pool,1)
    extra = fam.corners5(V)
    return fam.seeds_for(np.concatenate([pool]+[fam.seeds5(s,c) for s,c in extra.items()]))


@lru_cache(None)
def relative(history,nested,indices):
    # m3 has one bubble and the c1 dressing, (eps-1) B(1,1). m4 has
    # two bubbles and no dressing. The source projectors use different
    # common denominators. Divide by restoring bubbles exactly once.
    assert len(history) in (1,2)
    tags=tuple(sorted(tuple(sorted(pair)) for pair in history))
    if len(history)==1:
        assert tags[0] in ((0,0),(0,1),(-6,0),(-6,1))
    else:
        # Bubble and carpet histories are unordered. After the first
        # contraction an unshifted four-loop carpet contributes (-5,0).
        assert tags in (((0,0),(0,0)),((0,0),(0,1)),((-6,0),(0,0)),
                        ((-6,1),(0,0)),((-5,0),(0,0)),((-6,0),(-5,0)))
    factors = [(1+x*e,1+y*e) for x,y in history]
    if len(history)==1:
        factors.append((1,1))
        multiplier = (e-1)/SCALE
    else:
        multiplier = F.one/1024
    num,k = product(factors)
    den,h = restored(nested,indices)
    return multiplier*num/den,powers_diff(k,h)


@lru_cache(None)
def normalize(history,nested,indices,p,d):
    r,k=relative(history,nested,indices)
    ep = (4-d)*pow(2,-1,p)%p
    def polynomial(poly):
        return sum(int(c.numerator)*pow(int(c.denominator),-1,p)*pow(ep,j,p)
                   for (j,),c in poly.items())%p
    return polynomial(r.numer)*pow(polynomial(r.denom),-1,p)%p,k


def reduce(path,gid,item,targets,p,d):
    fam = Chart(item)
    assert len(item['history']) in (1,2) and targets[:,len(fam.basis['physical']):9].max()<=0
    kept = targets[fam.nonzero[fam.sectors_arr(targets[:,:9])]]
    if not len(kept):return [],dict(rows=len(targets),kept=0)
    z = np.zeros((len(kept),22),dtype=np.int64)
    z[:,:10] = kept
    for stage in range(4):
        U = seeds(fam,z[:,:9],stage)
        labels,stats = serialize(path,fam,fam.preferred,U,z,len(targets),stage)
        proc = subprocess.run([TEMP/'reduce',path,str(p),str(d),'1'],capture_output=True,text=True)
        if proc.returncode==0: break
        print(gid,stage,proc.stderr[-300:],flush=True)
        if proc.returncode!=1:proc.check_returncode()
    else: raise ArithmeticError(f'unresolved labels on gid {gid}')
    weights = list(map(int,proc.stdout.split()))
    return [(nu,w,fam.preferred[tuple(nu)]) for nu,w in zip(labels,weights,strict=True) if w],stats


def run(registry,p,d,paths,out,limit=None):
    records = json.loads(registry.read_text())
    counts,groups = sources(paths,p,limit)
    start = time.time()
    results,total = {},defaultdict(int)
    print(len(groups),'groups',sum(map(len,groups.values())),'collected terms',flush=True)
    with tempfile.TemporaryDirectory(dir=WORK) as tmp:
        for gid,src in groups.items():
            item = records[gid]
            raw,stats = reduce(Path(tmp)/'rows.bin',gid,item,src,p,d)
            results[gid] = dict(stats=stats,terms=raw)
            for nu,w,images in raw:
                m,nested,bubbles = images[0]
                ratio,k = normalize(tuple(map(tuple,item['history'])),nested,bubbles,p,d)
                total[m,k] = (total[m,k]+w*ratio)%p
            print(gid,stats,len(raw),round(time.time()-start,2),flush=True)
    rec = dict(p=p,d=d,inputs=counts,registry=sha(registry),groups=results,
               normalized=[[m,k,v] for (m,k),v in sorted(total.items()) if v])
    out.write_text(json.dumps(rec,separators=(',',':'))+'\n')


if __name__=='__main__':
    assert __debug__
    WORK.mkdir(exist_ok=True)
    registry,out,p,d,*paths = sys.argv[1:]
    run(Path(registry),int(p),int(d),list(map(Path,paths)),Path(out))
