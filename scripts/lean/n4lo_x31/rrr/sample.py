"""Independent d=12 phase-space integration of the seven ggg diagonal groups."""
from itertools import combinations
from pathlib import Path
import json
import re
import sys
import numpy as np


def sample(rng, d, size):
    # e^(-sum E_i) is constant at fixed q, hence unweighted phase space.
    unit = rng.normal(size=(size,5,d-1))
    unit /= np.linalg.norm(unit,axis=2,keepdims=True)
    vec = rng.gamma(d-2,size=(size,5,1))*np.concatenate((np.ones((size,5,1)),unit),axis=2)
    q = vec.sum(1)
    scale = q[:,0]**2-(q[:,1:]**2).sum(1)
    ss = {'d':d}
    for n in (2,3,4):
        for idx in combinations(range(5),n):
            k = vec[:,idx,:].sum(1)
            ss['s'+''.join(str(i+1) for i in idx)] = (k[:,0]**2-(k[:,1:]**2).sum(1))/scale
    ss['x1'] = 1-ss['s2345']
    return ss


def check(work):
    raw = json.loads((work/'ggg.json').read_text())
    analytic = json.loads((work/'diagonal.json').read_text())
    rng = np.random.default_rng(419)
    d=12
    keys=[k for k in raw if len(set(k.split(',')))==4]
    assert len(keys)==7
    batches=[]
    for _ in range(32):
        ss=sample(rng,d,8192)
        means=[]
        for key in keys:
            num=raw[key]
            assert re.fullmatch(r'(?:s[1-5][1-5]|[d0-9*/^+\-])+',num)
            val=eval(num.replace('^','**'),{'__builtins__':{}},ss)
            den=np.prod([ss[k] for k in key.split(',')],axis=0)
            means.append(float(np.mean(val/den/(d-2))))
        batches.append(means+[sum(means)])
    report={}
    for key,arr in zip(keys+['diagonal_sum'],np.transpose(batches)):
        formula=analytic[key]['phase_average']
        assert re.fullmatch(r'[h0-9*/^+\-() ]+',formula)
        value=eval(formula.replace('^','**'),{'__builtins__':{}},{'h':d/2-1})
        mean=float(np.mean(arr))
        err=float(np.std(arr,ddof=1)/np.sqrt(len(arr)))
        print(key,value,mean,err)
        assert abs(mean-value)<=5*err
        report[key]=dict(analytic=value,sampled=mean,standard_error=err)
    (work/'sample.json').write_text(json.dumps(dict(d=d,count=32*8192,values=report),indent=2)+'\n')


if __name__=='__main__':
    check(Path(sys.argv[1]))
