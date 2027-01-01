"""Compare the six-body source to literal inclusive moments on independent d=12 events."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import re
import sys

import numpy as np
import sympy as sp

from reduce import select
from check import sample
import catalog

d,batches,size=12,24,2048


def batch(seed):
    rng=np.random.default_rng(seed)
    env={'__builtins__':{}}
    rows={name:[] for name in groups}
    for _ in range(batches):
        six=sample(6,rng,d,size)
        five=sample(5,rng,d,size)
        vals={name:np.mean(1/np.prod([five[k] for k in ds],axis=0)) for name,ds in masters.items()}
        for name,keys in groups.items():
            direct=sum(np.mean(eval(nums[k],env,six)/np.prod([six[l] for l in k.split(',')],axis=0)) for k in keys)
            reduced=sum(c*vals[k] for k,c in coeffs[name].items())
            rows[name].append([direct,reduced])
    return rows


if __name__=='__main__':
    import multiprocessing
    assert __debug__
    src,work=map(Path,sys.argv[1:])
    plan,groups=select(src)
    data=json.loads((work/'binary.json').read_text())
    assert data['plan']==plan
    nums={}
    for items in groups.values():
        for k,expr in items.items():
            assert re.fullmatch(r'(?:s[1-6][1-6]|[d0-9*/^+\-])+',expr)
            # Split the signed sum to bound parser recursion for large FORM traces.
            terms=re.findall(r'[+-]?[^+-]+',expr)
            assert ''.join(terms)==expr
            chunks=['('+''.join(terms[i:i+200])+')' for i in range(0,len(terms),200)]
            nums[k]=compile('+'.join(chunks).replace('^','**'),'<FORM>','eval')
    coeffs={name:{k:float(sp.sympify(v).subs(sp.Symbol('d'),d))
            for k,v in data[name]['coefficients'].items()} for name in groups}
    masters={}
    for key,cut,den,_ in catalog.inclusive_rows():
        if key not in data['sum']['coefficients']:
            continue
        vecs=[catalog.apply(v,catalog.inverse(cut)) for v in den]
        assert all(set(v)<={0,1} or set(v)<={0,-1} for v in vecs)
        masters[key]=['s'+''.join(str(i) for i,v in enumerate(row,1) if v) for row in vecs]
    assert masters.keys()==data['sum']['coefficients'].keys()
    seeds=[253021,816734]
    with ProcessPoolExecutor(2,mp_context=multiprocessing.get_context('fork')) as pool:
        runs=list(pool.map(batch,seeds))
    report={}
    for name in groups:
        a,b=np.concatenate([r[name] for r in runs],axis=0).T
        err=float(np.std(a-b,ddof=1)/np.sqrt(len(a)))
        diff=float(abs(np.mean(a-b))/err)
        print(name,float(a.mean()),float(b.mean()),err,diff,flush=True)
        assert diff < 5
        report[name]=dict(direct=float(a.mean()),reduced=float(b.mean()),difference_se=err)
    (work/'sample.json').write_text(json.dumps(dict(d=d,events=size*batches*len(runs),blocks=report),indent=2)+'\n')
