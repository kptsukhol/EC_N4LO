"""Replay both weighted reductions and assemble the pure CF^3 physical result."""
import json
import lzma
from pathlib import Path
import sys

import mpmath as mp
import sympy as s
from sympy.parsing.mathematica import parse_mathematica

from assemble import CF, ROOT, corrections, series, z2, z3, z4, z5
from constants import normalize, numeric, vvr, vvstar
from tangent.__main__ import integrate
from weight import evaluate, read, unpack


def checked(report):
    if report['unresolved']:
        raise ValueError(report['unresolved'])
    coeff={int(j):normalize(c) for j,c in report['evaluated_part'].items()}
    if not set(range(-4,2))<=coeff.keys() or max(coeff)!=1:
        raise ValueError('Incomplete Laurent series')
    return coeff


def add(*cuts):
    return {j:s.expand(sum(c.get(j,0) for c in cuts)) for j in range(min(map(min,cuts)),2)}


def rrr():
    data=json.loads(lzma.decompress((ROOT/'tangent/coefficients.json.xz').read_bytes()))
    assert data['sha256']=='68e1c327bfaca23a4a2bc5354a7d258535020030d33625c0d6a3755830b533f4'
    report=integrate(data)
    assert checked(report)==checked(read(ROOT/'tangent/cut.json'))
    return checked(report)


def vrr(data):
    if data['waiting'] or data['unresolved']:
        raise ValueError('VRR exports or masters missing')
    direct=read(ROOT/'vrr/covered.json')
    assert data['analytic_separate']==direct
    assert sorted(direct+data['exported'])==list(range(828))
    inverse=evaluate(unpack(data['weights']),'VRR')
    assert inverse['needed']==data['needed'] and checked(inverse)==checked(data)
    expr=normalize(parse_mathematica((ROOT/'vrr/bubble_series.wl').read_text()))
    return add(series(expr,-6,1),checked(inverse))


def combine(cuts):
    assert set(cuts)=={'RRR','VRR','VVR','VVstarR'}
    total=add(*cuts.values())
    poles={k:v for k,v in total.items() if k<0 and v!=0}
    if poles:
        raise ValueError(f'uncancelled B3 poles {poles}')
    corr=corrections()
    def project(x):
        return x.coeff(CF,3).subs(z4,2*z2**2/5)
    assert all(project(v)==0 for v in corr['L3_minus_B3'].values())
    L={j:total[j] for j in (0,1)}
    ell={j:(L[j]+project(v)).expand() for j,v in corr['ell3_minus_L3'].items()}
    X30=-3*ell[0]
    X31=(2*ell[0]-3*ell[1]).expand()
    # Compare only after both quantities have been evaluated independently.
    assert (L[0]+s.Rational(541,10)+s.Rational(2864,5)*z3-736*z5).expand()==0
    assert (X30-s.Rational(3,10)-s.Rational(8592,5)*z3+2208*z5).expand()==0
    formula=corr['X31_FFF'].subs({'B30':L[0],'B31':L[1],z4:2*z2**2/5})
    assert (X31-formula).expand()==0
    return dict(cuts=cuts,B3=total,L3=L,ell3=ell,X30=X30.expand(),X31=X31,
                X31_decimal=mp.nstr(numeric(X31,65),50))


if __name__=='__main__':
    # A completed weight.py report can be compared before archiving.
    if len(sys.argv)>1:
        data=read(Path(sys.argv[1]))
    else:
        data=json.loads(lzma.decompress((ROOT/'vrr/weighted.json.xz').read_bytes()))
    cuts=dict(VRR=vrr(data),RRR=rrr(),VVR=vvr(),VVstarR=vvstar())
    print(json.dumps(combine(cuts),default=str,indent=2))
