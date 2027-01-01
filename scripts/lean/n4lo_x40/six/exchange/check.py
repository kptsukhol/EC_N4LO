"""Compare the projected two-pair pilot with a direct spin sum at generic event points."""
from hashlib import sha256
from itertools import combinations
from math import fsum,prod
import json
from pathlib import Path
import re
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from exchange.source import ROOT, groups
from gluon.source import PILOT
sys.path.insert(0,str(ROOT/'scripts/lean/nnlo_detector_moments'))
from numeric_source import dot, gammas, slash

DATA=ROOT/'results/lean/n4lo_x40/six/exchange'


def direct(p,records):
    d=p.shape[1]
    gs=gammas(d)
    axes=np.indices((d,)*4).reshape(4,-1)
    weight=np.where(axes==0,1,-1).prod(0)
    a,b,left,right=np.asarray(gs)[axes]
    q=p.sum(0)
    total=0j
    for il,ir,tag,sign,order,key,slot in records:
        assert slot==1 and key==PILOT and sign==1 and il[:-2] in ('abJl','baJl')
        assert ir==il.replace('l','r') and order[int(tag)-1]=='1'
        k=p[[int(i)-1 for i in order]]
        A,B = k[4:] if il[0]=='a' else k[4:][::-1]
        g1,g2,g3,g4=[slash(v,gs) for v in k[:4]]
        J=slash(k[int(tag)-1],gs)
        norm=1.
        def chain(i):
            nonlocal norm
            x=k[i]+A
            y=x+B
            z=y-q
            np.testing.assert_allclose(z,-(k[1]+k[2-i]+k[3]),atol=2e-15)
            norm*=prod(dot(v,v) for v in (x,y,z,k[2-i]+k[3]))
            return [slash(v,gs) for v in (x,y,z)]
        x,y,z=chain(0)
        X,Y,Z=chain(2)
        den=prod(dot(v,v) for mass in key.split(',')[1:]
                 for v in [p[[int(i)-1 for i in mass[1:]]].sum(0)])
        assert np.isclose(norm,den,rtol=1e-12,atol=0)
        mat=g1@a@x@b@y@J@z@left@g2@right@Z@J@Y@b@X@a@g3@left@g4@right
        total-=weight@np.trace(mat,axis1=1,axis2=2)
    return total*4/len(gs[0])


def check():
    raw=(DATA/'pilot.json').read_bytes()
    poly=json.loads(raw)[PILOT]
    assert re.fullmatch(r'(?:s[1-6][1-6]|[0-9d*/^+\-])+',poly)
    # Evaluate one signed monomial at a time to avoid Python's nesting limit.
    terms=re.findall('[+-]?[^+-]+',poly)
    assert ''.join(terms)==poly
    records=[r for r in groups(2,'123456',[1])[1] if r[-2]==PILOT]
    assert len(records)==4
    samples=[]
    for d in (4,6,8):
        rng=np.random.default_rng(613+d)
        v=rng.normal(size=(6,d-1))
        p=np.column_stack([np.linalg.norm(v,axis=1),v])
        p/=np.sqrt(dot(p.sum(0),p.sum(0)))
        args={f's{i+1}{j+1}':2*dot(p[i],p[j]) for i,j in combinations(range(6),2)}
        args['d']=d
        def monomial(t):
            value=-1 if t[0]=='-' else 1
            for factor in t.lstrip('+-').split('*'):
                x,_,e=factor.partition('^')
                value *= (int(x) if x.isdigit() else args[x])**int(e or '1')
            return value
        value=fsum(map(monomial,terms))
        expected=direct(p,records)
        err=float(abs(value-expected)/abs(expected))
        assert err<1e-9
        samples.append(dict(d=d,form=float(value),spin=float(expected.real),relative_error=err))
    return dict(sha256=sha256(raw).hexdigest(),terms=len(terms),maps=records,samples=samples)


if __name__=='__main__':
    assert __debug__
    print(json.dumps(check(),indent=2))
