"""Compare each ternary projection and reduction with the original integrand in d=12."""
from itertools import permutations
import json
from pathlib import Path
import sys
import numpy as np
import sympy as sp

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from sample import matrix,sample,catalog


def kernels(ss,d):
    def dot(i,g):
        return sum(ss['s'+''.join(sorted([i,j]))] for j in g)
    a=ss['s1234']
    X=dot('1','234')/a
    x,y,z=ss['s15']/X,ss['s16']/X,ss['s56']
    b,c=dot('5','1234'),dot('6','1234')
    p=(-4*a*x*y-4*a*y*y+2*a*y*b+(d-4)*x*y*b-2*y*y*b+2*a*x*c-(d-4)*x*x*c+
       4*a*y*c+2*x*y*c-2*a*a*z+(d-4)*a*x*z+2*a*y*z)
    inside=p*X/(ss['x1']*ss['s12345']*z*a**3)
    a=ss['s3456']
    outside=(a*ss['s12']-dot('1','3456')*dot('2','3456'))/(ss['x1']*ss['s13456']*a**3)
    return {True:inside.mean(),False:outside.mean()}


def verify(work):
    d,batches,size=12,48,2048
    info=json.loads((work/'integrated.json').read_text())
    raw=json.loads((work/'source.json').read_text())
    rows={k:raw[k] for k in info}
    C,mon=matrix(rows,d)
    print(C.shape,flush=True)
    weights={k:{m:float(sp.sympify(c).subs(sp.Symbol('d'),d)) for m,c in r['coefficients'].items()} for k,r in info.items()}
    names=set().union(*weights.values())
    masters={}
    for name,cuts,den,_ in catalog.inclusive_rows():
        if name not in names:
            continue
        vecs=[catalog.apply(v,catalog.inverse(cuts)) for v in den]
        assert all(set(v)<={0,1} or set(v)<={0,-1} for v in vecs)
        masters[name]=sorted({tuple(sorted('s'+''.join(sorted(p[i] for i,v in enumerate(row) if v))
                                         for row in vecs)) for p in permutations('12345')})
    assert masters.keys()==names
    M=np.empty((len(mon),size))
    rng=np.random.default_rng(131071)
    runs={k:[] for k in rows}
    ms={k:[] for k in names}
    for _ in range(batches):
        six,five=sample(6,rng,d,size),sample(5,rng,d,size)
        roots=kernels(six,d)
        for name,orbit in masters.items():
            ms[name].append(np.mean([np.mean(1/np.prod([five[l] for l in ds],axis=0)) for ds in orbit]))
        for j,factors in enumerate(mon):
            M[j]=np.prod([six[l] for l in factors],axis=0)
        for key,value in zip(rows,C@M,strict=True):
            direct=np.mean(value/np.prod([six[l] for l in key.split(',')],axis=0))
            project=roots[info[key]['tag_inside']]*sum(ms[m][-1]*c for m,c in weights[key].items())
            runs[key].append((direct,project))
    def se(a):
        return float(np.std(a,ddof=1)/np.sqrt(batches))
    report={}
    for key,run in runs.items():
        a,b=np.transpose(run)
        pull=abs((a-b).mean())/se(a-b)
        print(info[key]['index'],a.mean(),b.mean(),pull,flush=True)
        assert pull<5
        report[key]=dict(raw=float(a.mean()),raw_se=se(a),projected=float(b.mean()),projected_se=se(b),difference_se=se(a-b))
    out=dict(d=d,events=batches*size,masters={m:dict(value=float(np.mean(v)),se=se(v)) for m,v in sorted(ms.items())},groups=report)
    (work/'sample.json').write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':
    assert __debug__
    verify(Path(sys.argv[1]))
