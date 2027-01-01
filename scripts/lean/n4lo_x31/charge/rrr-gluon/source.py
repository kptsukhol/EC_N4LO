"""CDR q qbar ggg color-ordered partial amplitudes with Ward spin subtraction."""
from collections import defaultdict, Counter
from itertools import permutations, product
from pathlib import Path
import json
import gzip
import re
import subprocess
import sys

import os
ROOT=Path(os.environ.get('EC_N4LO',Path.home()/'EC_N4LO')).resolve()
sys.path.insert(0,str(ROOT/'scripts/lean/n4lo_x31'))
from rrr.source import LEGS, PAIRS, MOMENTA, FORM, canonical, line

from rrr_gluon.source import diagrams, COLORS

def groups():
    grouped=defaultdict(Counter)
    maps=[]
    for order in COLORS:
        for ward in ['']+[''.join(ij) for ij in permutations('345',2)]:
            for L,R in product(diagrams('345','L',ward),diagrams(order,'R',ward[::-1])):
                il,wl,dl,cl,vl=L
                ir,wr,dr,cr,vr=R
                den=tuple(sorted(dl+dr))
                sign=cl*cr*(1 if ward else -1)
                word=('1',)+wl+('2',)+wr[::-1]
                for tag in '12':
                    ds,image=canonical(tag,den)
                    key='x1,x1,'+','.join('s'+d for d in ds)
                    rename=dict(zip(LEGS,image))
                    def leg(t):
                        if t=='J':return 'p1'
                        if t.isdigit():return 'p'+''.join(sorted(rename[k] for k in t))
                        return t
                    gamma=','.join(map(leg,word))
                    vertices=tuple(tuple(map(leg,v))for v in vl+vr)
                    grouped[key][gamma,vertices,COLORS[order]]+=sign
                    maps.append((order,ward,il,ir,tag,sign,''.join(image),key))
    assert len(maps)==2*(6*16**2+(4*7+2*4)**2)
    return grouped,maps

from rrr_gluon.source import run, collect

if __name__=='__main__':
    import concurrent.futures
    path=Path(sys.argv[1]).resolve()
    path.mkdir(parents=True,exist_ok=True)
    grouped,maps=groups()
    ordered=sorted(grouped.items(),key=lambda item:-len(item[1]))
    chunks=[(f'g{i}',dict(ordered[i::3])) for i in range(3)]
    if '--collect' not in sys.argv:
        with concurrent.futures.ThreadPoolExecutor(3) as pool:
            jobs=[pool.submit(run,path,name,g) for name,g in chunks]
            for job in jobs:job.result()
    data={c:{}for c in ('FFF','FFA','FAA')}
    for name,g in chunks:
        for c,key,poly in collect(path,name,g):
            data[c][key]=poly
    data['maps']=maps
    for key,obj in data.items():
        print(key,len(obj))
        (path/(key+'.json.gz')).write_bytes(gzip.compress((json.dumps(obj,sort_keys=True)+'\n').encode(),mtime=0))
