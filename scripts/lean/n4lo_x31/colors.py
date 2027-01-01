"""Forward assembly for a single monomial including a separate vector singlet."""
from functools import cache
from hashlib import sha256
import json
import lzma
from pathlib import Path
import sys

import mpmath as mp
import sympy as s
from sympy.parsing.mathematica import parse_mathematica

from assemble import CF, CA, f, ROOT, corrections
from constants import normalize, numeric, vvr, vvstar
from finish import add
from weight import evaluate, read, unpack

# Finite comparisons only. The paper uses A = -X/2 and D_F = d^abc d^abc/(16 Nc).
# See one_point_ec_n3lo_complete.tex, eq:answer.
A30={
    'FFF':'-3/20-4296*z3/5+1104*z5',
    'FFA':'-14737/15-660*z2+7606*z3/5+1210*z4-1848*z5',
    'FAA':'2599751/900+319*z2-19648*z3/25-3344*z4/5+348*z5',
    'FFf':'6163/30+240*z2-1136*z3/5-440*z4+384*z5',
    'FAf':'-463616/225-72*z2+2072*z3/25+1216*z4/5+48*z5',
    'Fff':'14752/45-16*z2+96*z3/5',
    'S':'(552/5+2688*z3/5-768*z5)/16',
}


def square(color):
    if color in ('FFF','FFA','FAA'):
        return vvstar(color)
    if color=='S':
        row=parse_mathematica((ROOT/'singlet_square/series.wl').read_text())
        assert len(row)==6
        return {j:normalize(c) for j,c in enumerate(row,-4)}
    assert color in ('FFf','FAf','Fff')
    return {0:s.S.Zero,1:s.S.Zero}


@cache
def shifts(color):
    assert color in A30
    def project(x):
        if color=='S': return s.S.Zero
        for name,symbol in zip('FAf',(CF,CA,f)):
            x=x.coeff(symbol,color.count(name))
        return normalize(x)
    data=corrections()
    return tuple({j:project(v) for j,v in data[k].items()} for k in ('L3_minus_B3','ell3_minus_L3'))


def combine(color,cuts):
    expected={'VRR'} if color=='Fff' else {'RRR','VRR','VVR'}
    if color in ('FFF','FFA','FAA','S'): expected.add('VVstarR')
    if set(cuts)!=expected: raise ValueError((color,set(cuts),expected))
    cuts={k:{int(j):normalize(v) for j,v in row.items()} for k,row in cuts.items()}
    for k,row in cuts.items():
        if max(row)!=1 or set(range(min(row),2))!=set(row):
            raise ValueError(f'Incomplete {color} {k}')
    bare=add(*cuts.values())
    ct,rate=shifts(color)
    ren=add(bare,ct)
    poles={k:v for k,v in ren.items() if k<0 and v!=0}
    if poles: raise ValueError(f'{color} residual L3 poles {poles}')
    L={j:ren[j] for j in (0,1)}
    ell=add(L,rate)
    x30=-3*ell[0]
    x31=(2*ell[0]-3*ell[1]).expand()
    if (x30+2*normalize(A30[color])).expand()!=0:
        raise ValueError(f'{color} finite mismatch {x30}')
    return dict(cuts=cuts,B3=bare,L3_minus_B3=ct,L3=ren,ell3_minus_L3=rate,ell3=ell,
                X30=x30.expand(),X31=x31,X31_decimal=mp.nstr(numeric(x31,65),50))


def verify(report,stored):
    if report['unresolved']:
        raise ValueError(report['unresolved'])
    for key in ('needed','evaluated_part','unresolved'):
        assert json.loads(json.dumps(report[key]))==stored[key]
    return report['evaluated_part']


def calculate(color,weighted):
    from share_vrr import sources
    from tangent_color.__main__ import check_sources, load
    from tangent.__main__ import integrate
    data=load(weighted)
    assert set(data['coverage'])=={stem for stem,_ in sources(color)}
    for stem,path in sources(color):
        raw=lzma.decompress(path.read_bytes())
        source=data['coverage'][stem]
        assert source['sha256']==sha256(raw).hexdigest() and source['groups']==len(json.loads(raw))
    cuts={'VRR':verify(evaluate(unpack(data['weights']),'VRR'),data)}
    if color!='Fff':
        trees=load(ROOT/'tangent_color/coefficients.json.xz')
        check_sources(trees)
        report=integrate(dict(weights=trees['weights'][color],ordinary=trees['ordinary']))
        cuts['RRR']=verify(report,read(ROOT/'tangent_color/cut.json')[color])
        cuts['VVR']=vvr(color)
        if color in ('FFA','FAA','S'):
            cuts['VVstarR']=square(color)
    return combine(color,cuts)


def all_colors():
    import finish
    with lzma.open(ROOT/'vrr/weighted.json.xz','rt') as stream:
        cuts=dict(VRR=finish.vrr(json.load(stream)),RRR=finish.rrr(),VVR=vvr(),VVstarR=square('FFF'))
    results={'FFF':combine('FFF',cuts)}
    for color in A30:
        if color!='FFF':
            results[color]=calculate(color,ROOT/'vrr_color'/(color+'.json.xz'))
    for color,path in [('FFF','CF3.json'),('Fff','fff_flavor/Fff.json')]:
        prev=read(ROOT/path)
        assert results[color]['X31']==normalize(prev['X31'])
        for k,row in prev['cuts'].items():
            assert all(results[color]['cuts'][k][int(j)]==normalize(v) for j,v in row.items())
    return results


if __name__=='__main__' and sys.argv[1:]==['all']:
    print(json.dumps(all_colors(),default=str,indent=2))
elif __name__=='__main__' and len(sys.argv)>1:
    color=sys.argv[1]
    weighted=Path(sys.argv[2]) if len(sys.argv)>2 else ROOT/'vrr_color'/(color+'.json.xz')
    print(json.dumps(calculate(color,weighted),default=str,indent=2))
elif __name__=='__main__':
    # The cut-level replay requires no external master files.
    data=read(ROOT/'X31.json')
    assert data.keys()==A30.keys()
    for color,stored in data.items():
        result=combine(color,stored['cuts'])
        assert json.loads(json.dumps(result,default=str))==stored
        print(color,result['X31_decimal'])
