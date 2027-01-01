"""Direct noninteger-d check of seven projected singleton-tag integrals, before V6."""
import json
from math import exp, lgamma
from pathlib import Path
import re
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from m6.source import data, partition
from check import mask


def log_beta(*args):
    return sum(lgamma(u) for u in args if u) - lgamma(sum(args))


def sample_pair(rng,h,B,C,progs,batches,size):
    # Bias by 1/(a (a+b) mB^j mC^k), where a,b,c are light-cone fractions.
    j,k = len(B)-1,len(C)-1
    ta,tb,tc = h-1,h+j*(h-1),h+k*(h-1)
    norm = exp(log_beta(ta,tb)+log_beta(ta+tb-1,tc)-log_beta(h,(j+1)*h,(k+1)*h)
               +log_beta(2*h,j*(h-1),k*(h-1),2*h)-log_beta(2*h,j*h,k*h,2*h))
    mb,mc = mask(B),mask(C)
    scope = {'__builtins__':{}}
    rows = []
    for batch in range(batches):
        z = rng.beta(ta+tb-1,tc,size)
        f = rng.beta(ta,tb,size)
        a,b,c = z*f,z*(1-f),1-z
        # X and Y are squared transverse Jacobi lengths for (A,B) and (AB,C).
        r,u,v,X,Y = rng.gamma([[2*h],[j*(h-1)],[k*(h-1)],[h],[h]],size=(5,size))
        total = r+u+v+X+Y
        r,u,v,X,Y = (t/total for t in (r,u,v,X,Y))
        cosine = 2*rng.beta(h-0.5,h-0.5,size)-1
        cross = 2*np.sqrt(a*b*c*X*Y)*cosine
        ab = a*u+z*X
        hab = z*(r+u+X)
        dots = {(1,2):a,(1,mb):b,(1,mc):c,(2,mb):ab}
        # The first two projections are cubic in the tagged dots. Their r^3 leaves
        # r after division by x1 and s12. Mass poles are in the proposal.
        variables = dict(d=2*h+2,m={mb:1,mc:1},s=dots)
        outputs = [0.]*len(progs)
        for sign in (-1,1):
            ac = a*v+(a*Y+b*c*X+sign*cross)/z
            bc = b*v+c*u+(b*Y+a*c*X-sign*cross)/z
            if sign==1:
                assert np.allclose(r+ab+ac+bc+b*u+c*v,1,atol=2e-14,rtol=0)
            dots[2,mc],dots[tuple(sorted((mb,mc)))] = ac,bc
            hac = (a+c)*r+c*v+ac
            for i,pole in enumerate((b*(r+u),z*(u+X))):
                reduced = eval(progs[i],scope,variables)
                if not batch:
                    tagged = {key:(r*t if key[0]==1 else t) for key,t in dots.items()}
                    full = eval(progs[i],scope,dict(d=2*h+2,m={mb:b*u,mc:c*v},s=tagged))
                    assert np.allclose(full*(b*u)**j*(c*v)**k,r**3*reduced,atol=1e-10,rtol=1e-10)
                outputs[i] += np.mean((r*z)*reduced/(pole*hab*hac))
            if len(progs)==3:
                # The third has degree two in r and an explicit factor s23.
                assert B=='3' and C=='456'
                num=eval(progs[2],scope,dict(d=2*h+2,m={mc:c*v},s=dots))*(c*v)**2
                outputs[2]+=np.mean(z*num/(hab*ab*(c*v+bc)))
        rows.append(outputs)
    values = np.asarray(rows)*norm/2
    assert np.isfinite(values).all()
    return values


def check():
    projected = json.loads((data/'m6/four/central.json').read_text())
    roots = {key:partition(key)[-1] for key in projected}
    seed,batches,size = 51852,1024,8192
    rng = np.random.default_rng(seed)
    report = dict(seed=seed,batches=batches,batch_size=size,results={})
    for eps in (-0.3,-0.5):
        h = 1-eps
        groups = {}
        for ids,B,C in [((98,100,107),'3','456'),((99,101),'456','3'),((126,127),'34','56')]:
            progs = []
            for i,lead in zip(ids,('1','2','3')):
                poles={'12','12'+B,'12'+C,lead+B} if i!=107 else {'12','123','23','3456'}
                key, = (k for k,(_,children,cross) in roots.items()
                        if set(children)=={'1','2',B,C} and set(cross)==poles)
                groups[i] = dict(key=key)
                expr = projected[key]
                assert re.fullmatch(r'(?:s\[\d+, \d+\]|m\[\d+\]|[ d0-9*/^+()\-])+',expr)
                progs.append(compile(expr.replace('^','**'),'<projection>','eval'))
            values = sample_pair(rng,h,B,C,progs,batches,size)
            for i,x in zip(ids,values.T):
                avg = float(x.mean())
                se = float(x.std(ddof=1)/np.sqrt(batches))
                groups[i].update(phase_mean=avg,phase_se=se,
                                 before_V6=avg/(2*h),before_V6_se=se/(2*h))
        report['results'][str(eps)] = groups
    return report


if __name__=='__main__':
    assert __debug__
    print(json.dumps(check(),indent=2))
