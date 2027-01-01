"""Independent uniform phase-space test of each block of near-diagonal terms."""
from pathlib import Path
from itertools import combinations
import json
import re
import sys
import mpmath as mp
import numpy as np
import sympy as sp

from nested import here  # Load the five-particle modules.
import catalog


def sample(n,rng,d,size):
    u = rng.normal(size=(size,n,d-1))
    u /= np.linalg.norm(u,axis=2,keepdims=True)
    p = rng.gamma(d-2,size=(size,n,1))*np.concatenate((np.ones((size,n,1)),u),axis=2)
    def mass(idx):
        k = p[:,idx,:].sum(1)
        return k[:,0]**2 - (k[:,1:]**2).sum(1)
    scale = mass(range(n))
    ss = {'s'+''.join(str(i+1) for i in idx):mass(idx)/scale
          for k in range(2,n) for idx in combinations(range(n),k)}
    ss['x1'] = 1-ss['s23456' if n==6 else 's2345']
    return ss | {'d':d}


def check(work):
    def read(name):
        return json.loads((work/f'{name}.json').read_text())
    raw,plan,data = map(read,['source','plan','integrated'])
    root=plan.pop('root')
    plan['nested']=list(data['nested_averages'])
    d,batches,size = 12,48,2048
    axis=read('axis')
    assert axis['key'] in root
    plan['axis']=[axis['key']]
    e=mp.mpf(4-d)/2
    F=(2-5*e)/(2-3*e)*mp.hyp3f2(1,-e,2-3*e,2-5*e,3-3*e,1)
    data['axis']={'coefficients':{'RRRR[1]':sp.sympify(axis['phase_factor'])*float(F)}}
    rng=np.random.default_rng(513941)
    sys.setrecursionlimit(30000)
    nums = {}
    for name,keys in plan.items():
        for key in keys:
            assert re.fullmatch(r'(?:s[1-6][1-6]|[d0-9*/^+\-])+',raw[key])
            nums[key]=compile(raw[key].replace('^','**'),'<FORM>','eval')
    coeffs = {name:{k:float(sp.sympify(v).subs(sp.Symbol('d'),d))
              for k,v in data[name]['coefficients'].items()} for name in plan}
    masters={}
    for key,cut,den,_ in catalog.inclusive_rows():
        if key not in data['sum']['coefficients']:
            continue
        vecs=[catalog.apply(v,catalog.inverse(cut)) for v in den]
        assert all(set(v)<={0,1} or set(v)<={0,-1} for v in vecs)
        masters[key]=['s'+''.join(str(i) for i,v in enumerate(row,1) if v) for row in vecs]
    rows={name:[] for name in plan}
    env = {'__builtins__':{}}
    for _ in range(batches):
        six = sample(6,rng,d,size)
        five = sample(5,rng,d,size)
        vals={name:np.mean(1/np.prod([five[k] for k in ds],axis=0)) for name,ds in masters.items()}
        for name,keys in plan.items():
            direct=sum(np.mean(eval(nums[k],env,six)/np.prod([six[l] for l in k.split(',')],axis=0)) for k in keys)
            reduced=sum(c*vals[k] for k,c in coeffs[name].items())
            rows[name].append([direct,reduced])
    report={}
    for name,r in rows.items():
        a,b=np.transpose(r)
        err=float(np.std(a-b,ddof=1)/np.sqrt(batches))
        diff=float(abs(np.mean(a-b))/err)
        print(name,float(a.mean()),float(b.mean()),err,diff,flush=True)
        assert diff < 5
        report[name]=dict(direct=float(a.mean()),reduced=float(b.mean()),difference_se=err)
    (work/'sample.json').write_text(json.dumps(dict(d=d,events=size*batches,blocks=report),indent=2)+'\n')


if __name__=='__main__':
    assert __debug__
    check(Path(sys.argv[1]))
