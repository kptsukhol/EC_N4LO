"""Unweighted d=12 test independent of the tree integrations."""
import json
from pathlib import Path
import re
import sys

import numpy as np


def check(work):
    d = 12
    rng = np.random.default_rng(1272)
    analytic = json.loads((work/'diagonal.json').read_text())
    keys = json.loads((work/'keys.json').read_text())
    nums = []
    for _,_,p,_ in json.loads((work/'input.json').read_text()):
        assert re.fullmatch(r'(?:s[1-6][1-6]|[d0-9*/^+\-])+',p)
        nums.append(compile(p.replace('^','**'),'<FORM>','eval'))
    env = {'__builtins__':{}}
    means = []
    batches,size = 160,8192
    for _ in range(batches):
        # The exponential tilt depends only on q, then normalize to q^2 = 1.
        vec = rng.normal(size=(size,6,d-1))
        vec /= np.linalg.norm(vec,axis=2,keepdims=True)
        p = rng.gamma(d-2,size=(size,6,1))*np.concatenate((np.ones((size,6,1)),vec),axis=2)

        def invariant(labels):
            k = p[:,[int(i)-1 for i in labels],:].sum(1)
            return k[:,0]**2 - (k[:,1:]**2).sum(1)

        scale = invariant('123456')
        ss = {'d':d,'x1':1-invariant('23456')/scale}
        for label in {w for key in keys for w in key.split(',')[1:]} | {
                f's{i}{j}' for i in range(1,7) for j in range(i+1,7)}:
            ss[label] = invariant(label[1:])/scale
        group = [float(np.mean(eval(poly,env,ss)/np.prod([ss[w] for w in key.split(',')],axis=0)/(d-2)))
                 for poly,key in zip(nums,keys,strict=True)]
        means.append(group+[sum(group)])
    report = {}
    vals = analytic['phase_average'] | {'sum':analytic['sum']}
    for key,a in zip(keys+['sum'],np.transpose(means),strict=True):
        assert re.fullmatch(r'[d0-9*/^+\-() ]+',vals[key])
        value = eval(vals[key].replace('^','**'),env,{'d':d})
        mean = float(np.mean(a))
        err = float(np.std(a,ddof=1)/np.sqrt(len(a)))
        print(key,value,mean,err,abs(mean-value)/(err or 1))
        assert abs(mean-value)<=5*err
        report[key] = dict(analytic=value,sampled=mean,standard_error=err)
    (work/'sample.json').write_text(json.dumps(dict(d=d,count=size*batches,values=report),indent=2)+'\n')


if __name__=='__main__':
    assert __debug__
    check(Path(sys.argv[1]))
