"""Integrate every terminal-current word with a final self-energy insertion."""
from source import *
import sys,json
import sympy as s

LEAN=Path(__file__).resolve().parents[2]
RESULTS=LEAN.parents[1]/'results/lean'
sys.path[:0]=[str(LEAN/'n4lo_x31'),str(LEAN/'soft_nnnlo_other_colors')]
from inputs import tree, D, x, y, z, ps, q, dot, bilinear
from gamma_series import normalized_gammas,e,z2,z3,z4


def norm_words(w):
    mapping={}
    return ''.join(c if c in 'GJ' else mapping[c] if c in mapping else mapping.setdefault(c,'ABC'[len(mapping)]) for c in w)


def polynomial(data):
    return sum(s.sympify(v.replace('[','(').replace(']',')'),locals={'Pi':s.pi,'Zeta':s.zeta})*e**int(i)
               for i,v in data.items() if int(i)<=1).expand().subs({s.pi**2:6*z2,s.zeta(3):z3})


def coeffs(val):
    p=val.expand().subs({z4:2*z2**2/5}).expand()
    assert not p.has(s.pi,s.Float)
    return {i:str(p.coeff(e,i)) for i in range(-3,1)}


def all_words():
    return set(w for w in words() if not set(route(w)).intersection(EXTERNAL))


def groups(prop,vertex):
    keep=all_words()
    groups={}
    for n in (1,2,3):
        if n==1:
            left=[w[:-1] for w in vertex['transverse_and_ward_traces']]
        else:
            left=['AGA','GAA'] if n==2 else ['G']
        right=prop['irreducible'][str(n)]['words']
        wts=[]
        for u in left:
            for v in right:
                w=norm_words(u+v.lower()+'J')
                wts.extend([w,norm_words(w[::-1])])
        groups[n]=sorted(wts)
    combined=sum(groups.values(),[])
    assert len(combined)==48==len(set(combined))
    assert set(combined)<=keep
    # A last self energy is a nonempty suffix with no chord to the prefix.
    end={w for w in keep if w.endswith('J') and any(
        'G' in w[:i] and not set(w[:i]).intersection(w[i:-1]) for i in range(1,6))}
    assert end==set(w for w in combined if w.endswith('J'))
    return groups


def evaluate():
    prop=json.loads((RESULTS/'n4lo_cf4/propagator/dressing.json').read_text())
    vertex=json.loads((RESULTS/'n4lo_x31/vvr/vertex.json').read_text())
    selected=groups(prop,vertex)
    weights=[s.factor(bilinear(tree(p)[:1],tree(p))/(2*(D-2)*dot(q,p))) for p in ps]
    assert weights==[2*x/(x+y),0,4*x/((D-2)*(y+z))]
    # Remove all external MSbar factors from the loop integrals into the phase.
    # G0 differs from the massless bubble by its overall 1/epsilon.
    g0=[(1+e,1),(1-e,2),(2-2*e,-1)]
    def phase(n,add,tag):
        a,b=1-e,1-(1+n)*e
        arg=g0*add+[(a,-1),(a,2),(b,1),(2*a+b,-1)]
        # <x/(x+y)> = a/(a+b), <x/(y+z)> = a/(a+b-1).
        r=2*a/(a+b) if tag==1 else 2/(a+b-1)
        cos=1-3*n*n*z2*e**2
        return s.series(4*cos*r*normalized_gammas(arg,add+1,3),e,0,4).removeO().expand()
    # For V1, strip G0 using the two traces with the AA suffix in the VVR input.
    d,a22=s.symbols('d a22')
    def traces(w):
        return [s.sympify(vertex['transverse_and_ward_traces'][w][k]) for k in ('T','W')]
    T,W=map(sum,zip(traces('AGABBJ'),traces('GAABBJ')))
    assert s.cancel(W)==0
    assert s.cancel(T/(2*(2-d)*a22)/((2-d)/2)-(d-8)/2)==0
    V1=(-2-e)/e
    V2=polynomial(vertex['L3'])
    assert vertex['ward_sum']=='0'
    # Strip phase including the two MSbar factors and cosine of the VVR series.
    P2=phase(2,0,1)
    sig={n:polynomial(prop['irreducible'][str(n)]['series']) for n in (1,2,3)}
    A=phase(3,3,1)
    B=phase(3,3,3)
    R=s.series(phase(3,1,1)/P2,e,0,4).removeO().expand()
    contributions={1:V2*sig[1]*R,2:V1*sig[2]*A,3:sig[3]*(A+B)}
    return dict(words=selected,by_final_insertion={n:coeffs(v) for n,v in contributions.items()},
                sum=coeffs(sum(contributions.values())))


if __name__=='__main__':
    print(json.dumps(evaluate(),indent=2))
