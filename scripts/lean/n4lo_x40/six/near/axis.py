"""Exact angular and Dirichlet integration of the root graph with tag B."""
from pathlib import Path
import json
import sys
import subprocess
import sympy as sp
import mpmath as mp

from nested import driver,here,KERNEL
from combine import d,h,expand

key = 'x1,s123,s1456,s23,s23,s45,s45,s456,s456'


def series():
    # Shift each partial fraction by its pole offset, retaining the first two terms.
    n,H,K = sp.symbols('n H K')
    w = 2/(n*(n+1)*(n+2))
    L = 4*H+1/n+5/(n+1)+3/(n+2)-sp.Rational(15,2)
    M = 24*K+1/n**2+25/(n+1)**2+9/(n+2)**2-sp.Rational(125,4)
    z2,z3 = sp.zeta(2),sp.zeta(3)
    sums = {(0,2):z2-sp.Rational(5,4),(0,3):z3-sp.Rational(9,8),
            (1,2):2*z3-sp.Rational(11,8)}
    vals=[]
    for poly in [w,w*L,w*(L**2+M)/2]:
        out=low=0
        for term in sp.Add.make_args(sp.apart(poly,n)):
            j,=sp.solve(term.as_numer_denom()[1],n)
            j=-int(j)
            assert j in [0,1,2]
            out+=term.subs({n:n-j,H:H-sum(1/(n-i) for i in range(j)),
                            K:K-sum(1/(n-i)**2 for i in range(j))},simultaneous=True)
            for m in range(1,3-j):
                low+=term.subs({n:m,H:sp.harmonic(m),K:sp.harmonic(m,2)})
        # Sum H_n/[n(n-1)] from n=3 by telescoping, and H_n/n² via Euler's sum.
        basis=[1/(n*(n-1)),H/(n*(n-1)),1/(n-1)**2,1/n**2,1/n**3,H/n**2]
        values=[sp.Rational(1,2),sp.Rational(5,4),z2-1,sums[0,2],sums[0,3],sums[1,2]]
        cs=sp.symbols('c:6')
        eq=sp.Poly(sp.cancel(out-sum(c*b for c,b in zip(cs,basis))).as_numer_denom()[0],n,H,K)
        sol,=sp.solve(eq.coeffs(),cs,dict=True)
        vals.append(low+sum(sol[c]*v for c,v in zip(cs,values)))
    e = sp.Symbol('e')
    F=sp.series((2-5*e)/(2-3*e),e,0,4).removeO()-sum(v*e**j for j,v in enumerate(vals,1))
    return {j:F.expand().coeff(e,j) for j in range(4)}


def factor():
    rf=sp.rf
    eta=rf(2*h,-1)*rf(3*h,-2)/rf(5*h,-3)
    shift=2*h*rf(h,-1)*rf(2*h,-2)*h/rf(6*h,-1)
    radial=rf(5*h-2,-2)/rf(6*h-1,-2)
    return sp.factor(8*(d-3)*(d-2)**3/(d-4)*eta*shift*radial)


def angular(work):
    text = driver()
    assert text.count('integrate[')==1 and text.count('Factor[ToExpression[num]]/.{')==1
    rules=text.split('Factor[ToExpression[num]]/.{')[1].split('}')[0]
    (work/'prefix.wls').write_text(text.split('integrate[')[0]+'rules={'+rules+'};\n')
    subprocess.run([KERNEL,'-noprompt','-script',here/'axis.wls'],cwd=work,check=True)


if __name__=='__main__':
    assert __debug__
    work = Path(sys.argv[1])
    angular(work)
    F=series()
    rational=factor()
    _,r=expand({'RRRR[1]':rational})
    assert min(r)==-3 and set(F)==set(range(4))
    axis={i:sp.expand(sum(v*r.get(i-j,0) for j,v in F.items())) for i in range(-3,1)}
    partial=json.loads((work/'integrated.json').read_text())['sum']['B4']
    joint={i:sp.expand(sp.sympify(partial[str(i)])+x) for i,x in axis.items()}
    mp.mp.dps=38
    eps=mp.mpf('0.0001')
    exact=(2-5*eps)/(2-3*eps)*mp.hyp3f2(1,-eps,2-3*eps,2-5*eps,3-3*eps,1)
    assert abs(exact-sum(mp.mpf(str(v.evalf(36)))*eps**j for j,v in F.items())) < 6*eps**4
    data=dict(key=key,phase_factor=rational,F=F,B4=axis,combined_B4=joint)
    print(data)
    (work/'axis.json').write_text(json.dumps(data,default=str,indent=2)+'\n')
