"""Check the Taylor calculation by quadrature at strictly negative eps."""
from pathlib import Path
import json
import sys

import mpmath as mp
import numpy as np
from scipy.special import roots_jacobi

from roots import real,rule,moments,project,norm,d,src,grid


def jacobi(order,a,b):
    x,wt=roots_jacobi(order,b,a)
    return (x.astype(real)+1)/2,wt.astype(real)/2**(a+b+1)


def direct(reg,order=44):
    groups,indices,coeffs=project()
    x,wt=rule(72,5)
    W=x[None,:,None]
    L=moments(x,wt,W,1-W,reg)[0]
    total=0
    for n,group in groups.items():
        p=4-n
        u,wu=jacobi(order,1-2*(p+1)*reg,-1-n*reg)
        if n==1:
            k,wk=np.ones(1),np.ones(1)
        else:
            k,wk=jacobi(order,1-2*reg,-1-(n-1)*reg)
        U,K=u[:,None,None],k[None,None,:]
        T=moments(x,wt,W*(U+K*(1-U)),K*(1-W),reg)[0]
        vals=sum(v*reg**power*L[i]*T[j] for (i,j,power),v in
                 zip(indices,coeffs(U,U*W,K),strict=True))
        weights=wt[None,:,None]*W**(-p*reg)*(1-W)**(2-2*reg)/(1-U*W)**(1+n*reg)
        integral=wu@(vals*weights).sum(axis=1)@wk
        total+=float(sum(group.values()).subs(d,4-2*reg))*float(norm(n,reg))*integral
    h=1-reg
    volume=mp.exp(4*mp.euler*reg)*mp.gamma(h)**5*mp.gamma(2*h)/(mp.gamma(5*h)*mp.gamma(6*h))
    return float(reg**3*total*float(volume/(2*h)))


def compare(work):
    from sympy import Symbol, sympify
    controls=json.loads((src/'central_sample.json').read_text())['groups']
    ordinary=grid(32,1,-4)
    for key,entry in controls.items():
        assert abs(ordinary[key]/entry['raw']-1)<0.01

    totals={}
    for order in (104,116,122):
        rows=json.loads((work/f'grid{order}.json').read_text())
        assert set(rows)==set(controls) and len(rows)==6
        totals[order]=np.sum(list(rows.values()),axis=0)
    six=totals[122]
    for coarse in (104,116):
        assert np.all(abs(six-totals[coarse])<[1.e-9,1.e-7,1.e-6,3.e-5])
    assert abs(six[0]+14*(8*float(mp.zeta(3))-9)/3)<1.e-10

    # The direct quadrature avoids both endpoint subtractions. Fitting amplifies its error.
    eps=-np.arange(1,21,dtype=float)/300
    samples=[direct(q) for q in eps]
    fits=[np.polynomial.polynomial.polyfit(eps,samples,i)[:4] for i in (9,10)]
    for fit in fits:
        assert np.all(abs(fit-six)<[1.e-7,1.e-5,0.005,0.3])

    axis=json.loads((src/'axis.json').read_text())
    keys=set(json.loads((src/'status.json').read_text()))
    assert len(keys)==54 and keys.issuperset(rows) and axis['key'] in keys-set(rows)
    base=np.array([float(sympify(axis['combined_B4'][str(i)])) for i in range(-3,1)])
    diag=json.loads((src.parent/'diagonal/diagonal.json').read_text())
    assert not keys.intersection(diag['phase_average']) and len(diag['phase_average'])==11
    expr=sympify(diag['B4_through_e0'].replace('Zeta[3]','zeta(3)').replace('Pi','pi').replace('^','**')).expand()
    diagonal=np.array([float(expr.coeff(Symbol('e'),i)) for i in range(-3,1)])
    return dict(order='epsilon^-3 through epsilon^0',crossings=rows,grid_sums={i:t.tolist() for i,t in totals.items()},
                d12=ordinary,negative_eps_scaled=samples,direct_fits=[f.tolist() for f in fits],
                five_masses=(base+six).tolist(),four_and_five_masses=(base+six+diagonal).tolist())


if __name__=='__main__':
    assert __debug__
    mp.mp.dps=40
    print(json.dumps(compare(Path(sys.argv[1])),indent=2))
