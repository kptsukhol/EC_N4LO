"""Compare FORM sums to open fermion lines on independent massless points."""
from collections import defaultdict
from itertools import permutations
from pathlib import Path
from math import fsum, prod
import hashlib, json, re, sys
import numpy as np

from source import GLUONS, PAIRS, PILOT, MOMENTA, groups, compact
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'nnlo_detector_moments'))
from numeric_source import gammas, dot, slash, transverse
from rrr.check import spinors

def point(d):
    gen=np.random.default_rng(51897+d)
    v=gen.normal(size=(6,d-1))
    p=np.column_stack((np.ones(6),v/np.linalg.norm(v,axis=1,keepdims=True)))
    p*=gen.uniform(0.8,1.2,(6,1))
    q=p.sum(0)
    return p/np.sqrt(dot(q,q))

def polynomial(poly,p):
    vals={'s'+i+j:2*dot(p[int(i)-1],p[int(j)-1]) for i,j in PAIRS}
    vals['d']=p.shape[1]
    terms=re.findall(r'[+-]?[^+-]+',poly)
    assert ''.join(terms)==poly
    def value(t):
        c=-1 if t[0]=='-' else 1
        for token in t.lstrip('+-').split('*'):
            v,_,power=token.partition('^')
            c*=(int(v) if v.isdigit() else vals[v])**int(power or '1')
        return c
    return fsum(map(value,terms))

def pols(p,gs,physical):
    n=len(gs)-2 if physical else len(gs)
    signs=np.ones(n)
    if not physical:signs[0]=-1
    pol={}
    weights=1
    for i,k in enumerate(GLUONS):
        shape=[1]*4
        shape[i]=n
        pol[k]=np.array([slash(e,gs) for e in transverse(p[i+2])] if physical else gs).reshape(*shape,*gs[0].shape)
        weights=weights*signs.reshape(shape)
    return pol,weights

def open_line(p,gs,pol,tag):
    momenta=dict(zip(GLUONS,p[2:]),J=-p.sum(0))
    left=spinors(p[0],gs).conj().T@gs[0]
    right=spinors(p[1],gs)
    vertex=dict(pol,J=slash(tag,gs))
    def amplitude(order):
        mat=left
        k=p[0]
        den=1.
        for a in order[:-1]:
            k=k+momenta[a]
            mat=mat@vertex[a]@slash(k,gs)
            den*=dot(k,k)
        return mat@vertex[order[-1]]@right,den
    return amplitude

def direct(p,gs,maps):
    # Undo the original tag-dependent permutation for each graph product.
    answer=[]
    for l,r,t,_,order,key in maps:
        ps=p[[int(i)-1 for i in order]]
        pol,w=pols(ps,gs,False)
        amplitude=open_line(ps,gs,pol,ps[int(t)-1])
        a,dl=amplitude(l)
        b,dr=amplitude(r)
        den=prod(dot(k,k) for name in key.split(',')[1:]
                 for k in [p[[int(i)-1 for i in name[1:]]].sum(0)])
        assert np.allclose(p[0],ps[int(t)-1]) and np.isclose(dl*dr,den,rtol=1e-12,atol=0)
        answer.append(((a*b.conj()).real.sum(axis=(-1,-2))*w).sum())
    return fsum(answer)*4/len(gs[0])

def all_groups(p,gs,traces,maps):
    # Before any IBP, compare each compact trace sum to the original
    # interference on its own permuted external momenta.
    pol,w=pols(p,gs,False)
    basis=dict(zip('abch',pol.values()))
    basis.update({'p'+s:slash(p[[int(i)-1 for i in s]].sum(0),gs) for s in MOMENTA})
    def contract(word):
        m=basis[word[0]]
        for v in word[1:]:
            m=m@basis[v]
        return np.sum(np.trace(m,axis1=-1,axis2=-2).real*w)*4/len(gs[0])
    records=defaultdict(list)
    for row in maps:records[row[-1]].append(row)
    assert traces.keys()==records.keys()
    residual=0.
    words=nonempty=0
    for k,terms in traces.items():
        reduced=compact(terms)
        words+=len(reduced)
        nonempty+=bool(reduced)
        scalar=fsum(n*contract(t) for t,n in reduced.items())
        matrix=direct(p,gs,records[k])
        err=abs(matrix-scalar)/max(abs(matrix),abs(scalar),1.e-7)
        assert err<1.e-7,(k,matrix,scalar,err)
        residual=max(residual,err)
    return dict(words=words,nonempty=nonempty,max_scaled_error=residual)

def full(p,gs,physical):
    # Independent unpermuted event. Sum all 120 amplitudes before squaring.
    pol,w=pols(p,gs,physical)
    q=p.sum(0)
    result=[]
    for tag in [*p,q]:
        amp=open_line(p,gs,pol,tag)
        total=sum(a/den for order in permutations(GLUONS+'J') for a,den in [amp(order)])
        result.append(((abs(total)**2).sum(axis=(-1,-2))*w).sum()*4/(24*len(gs[0])))
    return fsum(v/(2*dot(q,i)) for v,i in zip(result,p)),result[-1]

def check(path):
    traces,maps=groups()
    table=(Path(__file__).resolve().parents[5]/'results/lean/n4lo_cf4/reuse/all_chords.json').read_bytes()
    weights=json.loads(table)
    assert weights['basis'][0]=='CF^4' and weights['algebra']['universal_rank']==105
    words={(l+r[::-1]).replace('J','') for l,r,*_ in maps}
    assert len(words)==24 and all(weights['algebra']['words'][word][0]=='1' for word in words)
    pilotfile=path/'pilot.json'
    rows=json.loads((path/'pilot.maps.json').read_bytes())
    assert rows==[row for row in maps if row[-1]==PILOT]
    poly=json.loads(pilotfile.read_bytes())[PILOT]
    checks=[]
    for d in (4,6,8):
        p=point(d)
        gs=gammas(d)
        scalar=polynomial(poly,p)
        matrix=direct(p,gs,rows)
        err=abs(scalar-matrix)/abs(matrix)
        assert err<1e-9,(d,scalar,matrix)
        record=dict(d=d,FORM=scalar,matrix=matrix,relative_error=err)
        if d==4:
            orbit_test=all_groups(p,gs,traces,maps)
            physical,ward=full(p,gs,True)
            covariant,_=full(p,gs,False)
            assert abs(covariant/physical-1)<1e-10 and abs(ward/physical)<1e-20
            record.update(physical=physical,covariant=covariant,ward=ward)
        checks.append(record)
    return dict(groups=len(traces),representatives=len(maps),tagged_products=24*len(maps),
                maps_sha256=hashlib.sha256(json.dumps(maps,separators=(',',':')).encode()).hexdigest(),
                all_groups_d4=orbit_test,checked_color_words=len(words),
                color_table_sha256=hashlib.sha256(table).hexdigest(),
                pilot_sha256=hashlib.sha256(pilotfile.read_bytes()).hexdigest(),pilot_checks=checks)

if __name__=='__main__':
    assert __debug__
    print(json.dumps(check(Path(sys.argv[1])),indent=2))
