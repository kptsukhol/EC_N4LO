"""Evaluate a projected Kira graph in the stripped timelike bubble convention."""
from functools import cache
from match import read,lookup
from pilot import *

def normalization():
    g0=[(1+e,1),(1-e,2),(2-2*e,-1)]
    a,b=1-e,1-4*e
    return 3*g0+[(a,1),(b,1),(2*a+b,-1)]


def control():
    g0=[(1+e,-3),(1-e,-6),(2-2*e,3)]
    for i,args,shift,weight in [(5,m4(),3,1),(10,m6(),1,(1+6*z2*e**2-6*z3*e**3)/2)]:
        seq=(normalized_gammas(args+g0,0,5)*weight*e**shift).expand()
        ref=read()[i]['coeff']
        for j in range(shift-1,shift+3):
            assert seq.coeff(e,j)==ref[j],(i,j,seq.coeff(e,j),ref[j])


@cache
def pref(T):
    p=normalized_gammas(normalization(),4,T).subs({z4:2*z2**2/5,s.zeta(7):s.Symbol('z7')})
    cos=s.series(s.cos(3*s.pi*e),e,0,T+1).removeO().subs(s.pi**2,6*z2)
    out=(4*p*cos).expand().subs(s.pi**2,6*z2)
    assert not out.has(s.pi,s.zeta,s.Float)
    return out


def evaluate_graph(row,ids):
    a,b=1-e,1-4*e
    pieces={}
    lo=0
    needed={}
    for name,key in ids.items():
        alpha,beta=(s.sympify(row[k][name]).subs(d,4-2*e) for k in ('alpha','beta'))
        m=read()[key]
        rat=s.cancel((2*a/(a+b)*alpha+2/(a+b-1)*beta)/e**3)
        if not rat:
            continue
        exp=int(rat.as_leading_term(e).as_coeff_exponent(e)[1])
        if exp+m['lo']>0:
            continue
        lo=min(lo,exp+m['lo'])
        needed[name]=-exp
        if -exp>m['hi']:
            raise ValueError((key,-exp,m['hi']))
        # Polynomial division avoids expanding intermediate SymPy quotients.
        num,den=map(s.expand,s.fraction(s.cancel(rat/e**exp)))
        assert den.coeff(e,0)
        vals={}
        for j in range(-exp-m['lo']+1):
            vals[j]=(num.coeff(e,j)-sum(vals[i]*den.coeff(e,j-i) for i in range(j)))/den.coeff(e,0)
        for j,v in vals.items():
            for k,t in m['coeff'].items():
                idx=j+k+exp
                if idx<=0:
                    pieces[idx]=pieces.get(idx,0)+v*t
    phase=pref(-lo)
    out={j:s.expand(sum(phase.coeff(e,j-i)*pieces.get(i,0) for i in range(lo,j+1)))
         for j in range(lo,1)}
    return dict(needed=needed,bare={j:str(v) for j,v in out.items() if v})


if __name__=='__main__':
    control()
    data=json.loads((RESULTS/'n4lo_x40/vvvr30/ABGCCBAJ.json').read_text())
    ids={k:next(iter(lookup(k,{'vp':(None,data)}))) for k in data['alpha']}
    graph=evaluate_graph(data,ids)
    assert graph['bare']==evaluate()['sum'],graph
    print(graph)
