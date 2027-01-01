"""Physical CF (TF nf)^2 longitudinal coefficient, including all four detector tags."""
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import mpmath as mp
import sympy as s
from flint import fmpq_poly

src=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(src),str(src.parent/'nnnlo_detector_nf')]
from derive import S,a,b,t,u,v,d
from cut_kira import write
from catalog.collect import collect, sympy_poly
from weight import evaluate
from constants import numeric
from assemble import CF,ROOT,e,f,series,z2,z3,z4
from inputs import normalized_gammas,truncate

out=ROOT/'fff_flavor'


def prepare(path):
    # (p3,p4,p1,p2) in slots 1..4. Two equal tags for the secondary pair.
    x=s.Symbol('x')
    numer=s.Poly(s.cancel(S.subs(b,x-a-t)*u**2*v**2),x,t,u,v,a)
    den=[[0]*5,[1,1,0,0,0],[1,1,1,0,0],[1,1,0,1,0],[0,0,0,0,1],[-1,-1,0,0,1]]
    extra=[[1,0,1,0,0],[1,0,0,0,1],[0,0,1,0,1],[0,0,0,1,1]]
    groups=[]
    for (i,j,k,l,m),coef in numer.terms():
        c={str(n):str(v) for (n,),v in s.Poly(2*coef,d).terms()}
        groups.append(dict(den=den,extra=extra,pow=[1-i,2-j,2-k,2-l,1,1],terms=[([m,0,0,0],c)]))
    assert len(groups)==39
    write(path,4,groups[0],[(2,4),(0,3),(1,4),(3,1)],6,groups[1:])


def secondary(path):
    raw=collect(path,raw=True)
    assert set(raw)=={'VRRR[4]','tag[331]'}
    ratios={k:str(s.factor(sympy_poly(p)/sympy_poly(q))) for k,(p,q) in raw.items()}
    # Include 2 Re times the transverse vacuum polarization. The common
    # timelike phase, scalar bubble and Born divisor are in weight.evaluate.
    w={k:(-4*fmpq_poly([-2,1])*p,fmpq_poly([-1,1])*q) for k,(p,q) in raw.items()}
    report=evaluate(w,'VRR')
    assert not report['unresolved'] and report['needed']=={'VRRR[4]':3,'tag[331]':1}
    vals={j:s.sympify(c).subs(z2**2,5*z4/2).expand() for j,c in report['evaluated_part'].items()}
    assert set(vals)==set(range(-2,2))
    return ratios,vals


def primary():
    # Both primary tags. The extra t^(-e) shifts the first two beta moments.
    gammas=[(e,1),(1-e,2),(2-2*e,-2)]
    for p,q in [(-2*e,4-2*e),(3-2*e,1-3*e),(1-e,2-e)]:
        gammas.extend([(p,1),(q,1),(p+q,-1)])
    common=normalized_gammas(gammas,3,1)
    pol=-4*(2-2*e)/(3-2*e)
    gauss=(3-5*e)/(2-4*e)
    p=truncate(pol*8*(2-2*e)/(3-2*e)*gauss*(1-3*z2*e**2)*common,1,-2)
    return series(p,-2,1)


def finish(ratios,sec):
    pri=primary()
    bare={j:(pri[j]+sec[j]).expand() for j in range(-2,2)}
    corr=json.loads((ROOT/'assembly.json').read_text())
    def project(key):
        return {int(j):s.sympify(v).coeff(CF,1).coeff(f,2) for j,v in corr[key].items()}
    ct=project('L3_minus_B3')
    assert all(v==0 for v in project('ell3_minus_L3').values())
    L={j:(bare[j]+ct[j]).expand() for j in range(-2,2)}
    if L[-2]!=0 or L[-1]!=0:
        raise ValueError('residual poles')
    X30=-3*L[0]
    X31=(2*L[0]-3*L[1]).expand()
    # Finite cross-check after summation, docs/one_point_ec_n3lo_complete.tex.
    assert (X30+2*(s.Rational(14752,45)-16*z2+96*z3/5)).expand()==0
    return dict(color='CF (TF nf)^2',secondary_weights=ratios,primary=pri,secondary=sec,
                cuts={'VRR':bare},B3=bare,L3_minus_B3=ct,L3=L,ell3=L,X30=X30.expand(),X31=X31,
                X31_decimal=mp.nstr(numeric(X31,65),50))


if __name__=='__main__':
    with TemporaryDirectory() as tmp:
        path=Path(tmp)
        prepare(path)
        ps=path/'results/ps'
        ps.mkdir(parents=True)
        for name in ('masters','kira_targets.m'):
            (ps/name).write_bytes((out/name).read_bytes())
        print(json.dumps(finish(*secondary(path)),default=str,indent=2))
