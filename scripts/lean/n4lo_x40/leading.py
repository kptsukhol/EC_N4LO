"""Finite leading-flavor longitudinal rate from an analytically regulated pair mass."""
import json
from pathlib import Path
import sys

import mpmath as mp
import sympy as sp

lean=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(lean/'nnnlo_detector_nf'),str(lean/'n4lo_x31')]
from derive import S,a,b,u,v,t,d
from constants import RESULTS, normalize, numeric
from inputs import normalized_gammas, e, z2

r,w,L,s=sp.symbols('r w L s')
p=sp.Rational(4,3)


def secondary():
    # Average the quartic in cos(phi) at generic d before subtraction.
    h,B,y,z=sp.symbols('h B y z')
    mean=(h-t-B*y-(B-(h-t)*y)*z)/2
    var=t*(1-2*h+t)*(1-y*y)*(1-z*z)/4
    num=sp.cancel(S*u**2*v**2).subs({b:h-t-B*z-a,u:h-B*y,v:h+B*y})
    terms=8*d*(d-2)*num+4*d*var*sp.diff(num,a,2)+var**2*sp.diff(num,a,4)
    avg=terms.subs(a,mean)
    radial={h:r*(1+w)/2,B:r*(1-w)/2,t:r**2*w}
    # At either polar endpoint, w times the kernel is bounded uniformly.
    N=sp.Poly(avg.subs(radial),r,w,y,z,d).exquo(sp.Poly(r**6*w,r,w,y,z,d)).as_expr()
    assert sp.expand(N.subs(w,0)-2*d*(1-y*y)**2*(1-r)*(1-z)**2*(d-3+z*z))==0
    for sign in (-1,1):
        corner=sp.Poly(N.subs({y:sign*(1-y),z:1-z}),w,y,z)
        assert all(i+j>=2 and i+k>=2 and i+j+k>=3 for i,j,k in corner.monoms())
    poly=sp.Poly(avg.subs(d,4)/64,y,z)
    # Polar averages of z^j / x and y^(2k) / (u v)^2.
    Z=[L/(2*B)]
    for j in range(1,poly.degree(z)+1):
        Z.append((h*Z[-1]-(sp.Rational(1,j) if j%2 else 0))/B)
    D=[(1/t+Z[0]/h)/(2*h*h),Z[0]/h,sp.S.One]
    assert poly.degree(y)<=4
    Y=[sum(sp.binomial(k,i)*h**(2*(k-i))*(-1)**i*D[i] for i in range(k+1))/B**(2*k)
       for k in range(3)]
    value=sum(c*Y[i//2]*Z[j] for (i,j),c in poly.terms() if i%2==0)
    # h+B=r, h-B=rw. The two angles are normalized, dt du dv supplies 4rB².
    value=sp.cancel(4*r*B**2*value/t**2)
    value=sp.cancel(value.subs(radial))
    assert sp.cancel((value*w).cancel().subs(w,0)-16*(1-r)/3)==0
    return sp.Poly(value,r,L)


def moment(k,rat):
    # Integrate w^s (-log w)^k rat(w) by analytic continuation with
    # common regulator (-log w)^delta. Track the delta pole separately.
    m=sp.Symbol('m')
    direct=tail=alternating=0
    for term in sp.Add.make_args(sp.apart(rat,w)):
        c,dep=term.as_independent(w,as_Add=False)
        if dep in (1,w) or (dep.is_Pow and dep.base==w):
            n=dep.as_powers_dict().get(w,0)
            direct+=c*sp.factorial(k)/(1+n+s)**(k+1)
        elif dep==1/(1+w):
            alternating+=c
        else:
            j=-dep.as_powers_dict().get(w-1,0)
            assert j>0 and dep==(w-1)**(-j)
            tail+=(-1)**j*c*sp.rf(m,j-1)/sp.factorial(j-1)
    ans=sp.series(direct,s,0,3).removeO()
    pole=0
    for i in range(3):
        q=i+k
        pref=(-s)**i*sp.factorial(q)/sp.factorial(i)
        ans+=pref*alternating*sp.dirichlet_eta(q+1).rewrite(sp.zeta)
        for (j,),c in sp.Poly(tail,m).terms():
            if j==q:
                pole+=pref*c
                ans+=pref*c*sp.harmonic(q)
            else:
                ans+=pref*c*sp.zeta(q+1-j)
    return ans,pole


def transforms():
    primary=32/(s*(1+s)**2*(2+s)**3*(3+s))
    weights={}
    for (j,k),rat in secondary().terms():
        val,pole=moment(k,rat)
        prev,check=weights.get(j,(0,0))
        weights[j]=(prev+val,check+pole)
    assert all(sp.expand(check)==0 for val,check in weights.values())
    sec=sum(val/(1+j+2*s) for j,(val,_) in weights.items())
    return {name:normalize(sp.series(expr,s,0,3).removeO()) for name,expr in
            [('primary',primary),('secondary',sec)]}


def primary_cdr(m):
    # Direct CDR primary decay at fixed insertion count, retaining t^(-m e).
    args=[(2-2*e,-1)]
    for x,y in [(-(m+1)*e,4-2*e),(3-2*e,1-(m+2)*e),(1-e,2-e)]:
        args.extend([(x,1),(y,1),(x+y,-1)])
    return (8*(2-2*e)/(3-2*e)*(3-(m+4)*e)/(2-(m+3)*e)
            *normalized_gammas(args,2,2))


def cdr(tree,primary):
    # T_m has pair-mass weight t^(-m e). A second difference removes
    # the constant and linear terms of the subtracted kernel at finite d.
    def read(file):
        return json.loads((RESULTS/file).read_text())
    def cut(row):
        return sum(normalize(v.lower())*e**int(j) for j,v in row.items())
    b1=normalize(read('inputs.json')['B1']).coeff(sp.Symbol('CF'))
    b2=cut(read('lower/B2.json')['B2']['Ff'])
    b3=cut(read('fff_flavor/Fff.json')['cuts']['VRR'])
    A=6*normalized_gammas([(1+e,1),(2-e,2),(4-2*e,-1)],1,3)
    assert A.coeff(e,0)==1 and A.coeff(e,1)==sp.Rational(5,3)
    R=p*A*(1-z2*e**2)*b1
    P=-p*A/e
    t1=b3/(2*P*(1-3*z2*e**2))
    t2=2*t1-b2-R/(3*e)+2*e**2*tree.coeff(s,2)
    def laurent(x):
        y=normalize(sp.series(x,e,0,1).removeO())
        assert (e**3*y).expand().is_polynomial(e)
        return {j:y.coeff(e,j) for j in range(-3,1)}
    bare=laurent(P**2*(3-24*z2*e**2)*t2)
    ct=laurent(3*p*b3/e+3*p**2*b2/e**2+p**3*b1/e**3)
    ren={j:(bare[j]+ct[j]).expand() for j in bare}
    assert all(ren[j]==0 for j in (-3,-2,-1))
    # Resolve the lower-order tag split independently of the Mellin formula.
    b1p=2*normalized_gammas([(1-e,2),(3-3*e,-1)],1,3)
    b2p=primary_cdr(0)
    b3p=2*P*(1-3*z2*e**2)*primary_cdr(1)
    b4p=P**2*(3-24*z2*e**2)*primary_cdr(2)
    for n,x in enumerate([b2p+p*b1p/e, b3p+2*p*b2p/e+p**2*b1p/e**2,
                          b4p+3*p*b3p/e+3*p**2*b2p/e**2+p**3*b1p/e**3],2):
        assert laurent(x)=={-3:0,-2:0,-1:0,0:primary[n]}
    return dict(B4=bare,L4_minus_B4=ct,L4=ren)


def calculate():
    kernels=transforms()
    tags={}
    for label,tree in kernels.items():
        f=sp.series(sp.exp(-5*s/3)*(1-z2*s**2)*s*tree,s,0,4).removeO().expand()
        tags[label]={n+1:sp.expand(p**(n-1)*sp.factorial(n)*f.coeff(s,n)) for n in range(4)}
    total={k:sum(row[k] for row in tags.values()).expand() for k in range(1,5)}
    check=cdr(sum(kernels.values()).expand(),tags['primary'])
    assert total[4]==check['L4'][0]
    assert total[1]==3 and total[2]==-sp.Rational(74,3)
    control=json.loads((RESULTS/'fff_flavor/Fff.json').read_text())
    assert total[3]==normalize(control['L3']['0'])
    x40=-3*total[4]
    shifts=json.loads((RESULTS.parent/'n4lo_x40/shifts.json').read_text())
    assert check['L4_minus_B4']=={int(j):normalize(v) for j,v in shifts['L4_minus_B4']['Ffff'].items()}
    assert (x40+3*check['B4'][0]-normalize(shifts['X40_plus_3B40']['Ffff'])).expand()==0
    # Only the new fourth-order entries of hep-ph/9609266, Eqs. (12)-(13).
    for key,ref in [('primary',164),('secondary',369)]:
        row=tags[key]
        assert round(float(numeric(row[4]/(row[1]*(-p)**3))))==ref
    return dict(color='CF (TF nf)^3',mellin=kernels,finite_L_by_tag=tags,
                **check,ell40=total[4],X40=x40.expand(),A4=(-x40/2).expand(),
                X40_decimal=mp.nstr(numeric(x40,60),40))


if __name__=='__main__':
    print(json.dumps(calculate(),default=str,indent=2))
