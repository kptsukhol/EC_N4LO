"""Exact weighted 3-loop epsilon-shifted IBP with restored five-loop master images."""
import hashlib
import json
from pathlib import Path
import os
import subprocess
import sys
import time
import numpy as np
import sympy as sp

from placements import HERE,placements
ROOT = HERE.parents[3]
WORK = ROOT/'results/lean/n4lo_cf4'
TEMP = Path(os.getenv('DRESSED2_WORK','/tmp/cf4_dressed2'))
SRC = Path(os.getenv('DRESSED2_SOURCE','/tmp/cf4_src/m2'))
sys.path[:0] = [str(HERE.parents[1]/'n4lo_f48_conformal/rational_check'),str(HERE.parent/'nonplanar'),
                str(HERE.parents[1]/'n4lo_capability/bubbles_all/reduce')]
import gfam
from check import join
from series import pade, evaluate
PRIMES = [int(sp.prevprime(1000000100-3000*j)) for j in range(7)]
CENTER = 819781


def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def plan(item):
    j,ch,slopes = item['j'],item['chords'],item['powers']
    lines = [[1,*(-int(a<=i<b) for a,b in ch),-int(i<j)] for i in range(6)]
    lines.extend([[0,1,0,0],[0,0,1,0]])
    assert lines==item['basis']['physical'] and len(slopes) in (6,8)
    assert sum(slopes)==2 and all(type(k) is int and k>=0 for k in slopes)
    slopes = slopes+[0]*(8-len(slopes))
    preferred,masks = placements(lines,slopes,1)
    isp = [0,0,1,-1] if j==2 else [0,-1,1,0]
    for row,vec in zip(item['basis']['matrix'],lines+[isp],strict=True):
        assert row==[vec[a]*vec[b] for a,b in item['basis']['coordinates']]+[vec[-1]**2]
    slots = [dict(w=x,k=k,kind='line' if i<8 else 'isp')
             for i,(x,k) in enumerate(zip(lines+[isp],slopes+[0],strict=True))]
    zero = dict(nonzero_subsectors_present_line_slots=[[i+1 for i in range(8) if mask>>i&1] for mask in masks],
                subsectors_tested=1<<(8-sum(x!=0 for x in slopes)))
    return gfam.Family(dict(loops=3,slots=slots,zero_sectors=zero)), preferred


def prepare(key,item,path,extra=0):
    fam,pref = plan(item)
    t = np.loadtxt(SRC/(key+'.txt'),dtype=np.int64)
    assert t.shape[1]==22 and np.max(t[:,8])<=0
    z = t[fam.nonzero[fam.sectors_arr(t[:,:9])]]
    V = z[:,:9]
    corners = fam.corners({(1,)*8+(0,)},(1,1,0,1))
    windows = [V]+[fam.seeds(s,c) for s,c in corners.items()]
    if extra:
        for j in range(8):
            m = V[V[:,j]>=2].copy()
            m[:,j] -= 1
            windows.append(m)
    seeds = np.unique(np.concatenate(windows),axis=0)
    return serialize(path,fam,pref,seeds,z,len(t),extra)


def serialize(path,fam,pref,seeds,z,count,extra=0):
    """Share a 3-loop shifted IBP matrix with the lower m3 reductions."""
    import gsolve as G
    V = z[:,:9]
    assert z.shape[1]==22
    gen = gfam.generate_seeds(fam,seeds)
    codec = gen['codec']
    keys = gen.pop('keys')
    labels, idx = np.unique(keys,return_inverse=True)
    a = codec.dec(labels)
    order = G.order_columns(fam,a,[])[::-1]
    mp = np.isin(labels[order],codec.enc(np.array(sorted(pref),dtype=np.int64)))
    assert mp.sum()==len(pref)
    order = np.concatenate((order[mp],order[~mp]))
    num = np.zeros_like(order,dtype=np.int32)
    num[order] = np.arange(len(order))
    idx = num[idx]
    target = codec.enc(V)
    ti = np.searchsorted(labels,target)
    assert (labels[ti]==target).all()
    vi = num[ti]
    # Serialize gfam's integer pencil in host byte order for reduce.cpp.
    data = np.empty((len(keys),4),dtype=np.int16)
    data[:,:2] = idx.view(np.int16).reshape(-1,2)
    for i0,s in enumerate(['c0','c1']):
        assert np.abs(gen[s]).max()<32767
        data[:,2+i0] = gen[s]
    m = int(mp.sum())
    with path.open('wb') as out:
        np.array([len(V),len(a),len(gen['row_len']),len(data),m],dtype=np.int32).tofile(out)
        gen['row_len'].tofile(out)
        data.tofile(out)
        vi.tofile(out)
        z[:,9:].copy().tofile(out)
    return a[order[:m]].tolist(),dict(rows=count,kept=len(V),seeds=len(seeds),equations=gen['equations'],
                                     columns=len(a),preferred=m,extra=extra)


def sample(path,p,d,n):
    with path.with_suffix('.log').open('a') as log:
        ret = subprocess.run([TEMP/'reduce',path,str(p),str(d),str(n)],
                             stdout=subprocess.PIPE,stderr=log,check=True,text=True)
    rows = [list(map(int,line.split())) for line in ret.stdout.splitlines()]
    assert len(rows)==n
    return rows


def solve(key):
    start = time.time()
    item = json.loads((SRC/'index.json').read_text())[key]
    stamp = json.loads((SRC/'done.json').read_text())[key]
    assert stamp['output']==sha(SRC/(key+'.txt')) and stamp['input']==sha(SRC/(key+'.in'))
    path = TEMP/(key+'.ibp')
    out = TEMP/(key+'.sol')
    if out.exists():
        assert json.loads(out.read_text())['stamp']==stamp
        return
    for extra in (0,1):
        labels,stats = prepare(key,item,path,extra)
        try:
            # One new prime and dimension reserved for a direct sparse check.
            control = sample(path,PRIMES[-1],5813891,1)[0]
            break
        except subprocess.CalledProcessError as err:
            if extra or err.returncode!=1: raise
    assert len(control)==len(labels)
    images = []
    n = 76
    for i,p in enumerate(PRIMES[:-1]):
        while True:
            rows = sample(path,p,CENTER,n)
            assert all(len(row)==len(labels) for row in rows)
            try:
                # Shift the result to x=d-4 to keep CRT heights small.
                a = [pade(list(col),p,CENTER-4) for col in zip(*rows)]
                break
            except (AssertionError,ValueError):
                if i or n>=128: raise
                n += 32
        images.append(a)
        if i==0:
            n = 2*max(len(poly) for pair in a for poly in pair)+8
        print(key,i,p,n,round(time.time()-start,1),flush=True)
        if i<2:continue
        try:
            ans = []
            for sample_set in zip(*images,strict=True):
                pair = []
                for polys in zip(*sample_set,strict=True):
                    pair.append([join(col,PRIMES[:i+1],skew=True) for col in zip(*polys,strict=True)])
                ans.append(pair)
            q = PRIMES[-1]
            def check(pair):
                red = [[v.numerator*pow(v.denominator,-1,q)%q for v in poly] for poly in pair]
                return evaluate(red,5813891-4,q)
            if list(map(check,ans))==control:break
        except (AssertionError,ZeroDivisionError,ValueError):
            continue
    else:
        raise ArithmeticError('CRT or check failed '+key)
    data = dict(key=key,item=item,stamp=stamp,stats=stats,primes=PRIMES[:len(images)],center=CENTER,
                check=[PRIMES[-1],5813891,control],labels=labels,
                coefficients_x_d_minus_4=[[[str(v) for v in poly] for poly in pair] for pair in ans])
    out.write_text(json.dumps(data,separators=(',',':'))+'\n')
    path.unlink()
    print('finished',key,round(time.time()-start,1),flush=True)


if __name__=='__main__':
    assert __debug__
    TEMP.mkdir(exist_ok=True)
    jobs = sys.argv[1:] or list(json.loads((SRC/'index.json').read_text()))
    for key in jobs:
        solve(key)
