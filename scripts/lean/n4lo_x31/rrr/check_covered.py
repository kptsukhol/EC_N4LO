"""Evaluate covered sector polynomials on unweighted events without angular reduction."""
import json
from math import prod
import re
import sys
import numpy as np
from sample import sample
from covered import name


def check(groups,values):
    d=16
    rng=np.random.default_rng(125968)
    batches=[]
    for _ in range(32):
        ss=sample(rng,d,8192)
        def read(v):
            key=name(v)
            return ss[key if key=='x1' else 's'+key]
        means=[]
        for idx in values:
            g=groups[int(idx)]
            den=prod(read(v)**k for v,k in zip(g['den'],g['pow'],strict=True))
            total=0
            for nums,cs in g['terms']:
                val=sum(d**int(k)*float(c) for k,c in cs.items())
                for n,v in zip(nums,g['extra'],strict=True):
                    if n:
                        val=val*read(v)**n
                total+=val
            means.append(np.mean(total/den))
        batches.append(means)
    checks=[]
    for (idx,f),r in zip(values.items(),np.transpose(batches),strict=True):
        assert re.fullmatch(r'[d0-9*/^+\-() ]+',f)
        val=eval(f.replace('^','**'),{'__builtins__':{}},{'d':d})
        mean=float(np.mean(r))
        sem=float(np.std(r,ddof=1)/np.sqrt(len(r)))
        assert abs(mean-val)<=5*sem
        checks.append((abs(mean-val)/sem if sem else 0,idx))
    print(len(values),'groups, maximum standard errors and group',max(checks))


if __name__=='__main__':
    with open(sys.argv[1]) as groups, open(sys.argv[2]) as values:
        check(json.load(groups),json.load(values))
