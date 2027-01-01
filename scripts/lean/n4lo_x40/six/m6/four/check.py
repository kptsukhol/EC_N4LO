"""Check each four-child projection against its signed six-particle source at d=12."""
from itertools import combinations_with_replacement
import json
from pathlib import Path
import re
import sys

import numpy as np

six = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(six),str(six/'near')]
from m6.source import partition
from near.check import sample
from nested import ctx, fmpq_mpoly


def mask(g):
    return sum(1<<(int(i)-1) for i in g)


def projected_vars(children,ss):
    def dot(g,h):
        return sum(ss['s'+''.join(sorted((i,j)))] for i in g for j in h if i!=j)
    tagged, = [g for g in children if '1' in g]
    m = {mask(g):dot(g,g)/2 for g in children}
    X = 1 if tagged=='1' else dot('1',tagged)/m[mask(tagged)]
    s = {tuple(sorted((mask(g),mask(h)))):dot(g,h)
         for g,h in combinations_with_replacement(children,2)}
    # The root's slot 1 is p1/X. Singletons already have this normalization.
    for g in children:
        s[1,mask(g)] = dot('1',g)/X
    return m,s,X


def check(work):
    raw,projected = [json.loads((work/f'{key}.json').read_text()) for key in ('source','central')]
    assert len(raw)==78 and raw.keys()==projected.keys()
    d,batches,size,seed = 12,48,2048,628535
    rng = np.random.default_rng(seed)
    sys.setrecursionlimit(30000)
    programs = {}
    for key,num in raw.items():
        root,children,cross = partition(key)[-1]
        assert root=='123456' and len(children)==len(cross)==4
        assert re.fullmatch(r'(?:s[1-6][1-6]|[d0-9*/^+\-])+',num)
        assert re.fullmatch(r'(?:s\[\d+, \d+\]|m\[\d+\]|[ d0-9*/^+()\-])+',projected[key])
        num = str(fmpq_mpoly(num,ctx).subs({'d':d}))
        programs[key] = (tuple(children),cross,compile(num.replace('^','**'),'<raw>','eval'),
                         compile(projected[key].replace('^','**'),'<projected>','eval'))
    assert any('1' in children for children,*_ in programs.values())
    rows = {k:[] for k in raw}
    env = {'__builtins__':{}}
    for _ in range(batches):
        ss = sample(6,rng,d,size)
        inputs = {cs:projected_vars(cs,ss) for cs in {cs for cs,*_ in programs.values()}}
        for key,(cs,cross,source,projection) in programs.items():
            m,s,X = inputs[cs]
            left = eval(source,env,ss)/np.prod([ss[k] for k in key.split(',')],axis=0)
            right = eval(projection,env,dict(d=d,m=m,s=s))/(ss['x1']/X*np.prod([ss['s'+k] for k in cross],axis=0))
            rows[key].append((left.mean(),right.mean()))
    report = {}
    for key,row in rows.items():
        a,b = np.transpose(row)
        err = float(np.std(a-b,ddof=1)/np.sqrt(batches))
        print(key,a.mean(),b.mean(),err,abs((a-b).mean())/(err or 1))
        assert abs((a-b).mean())<=5*err,key
        report[key] = dict(raw=float(a.mean()),projected=float(b.mean()),difference_se=err)
    return dict(d=d,seed=seed,events=size*batches,groups=report)


if __name__=='__main__':
    assert __debug__
    report = check(Path(sys.argv[1]))
    Path(sys.argv[2]).write_text(json.dumps(report,indent=2)+'\n')
