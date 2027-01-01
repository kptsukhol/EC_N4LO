"""Clifford matrix and exchange polarization tests, no scalar master values."""
from odd_pairs import *
from itertools import product
import math,re
from fractions import Fraction
import numpy as np
import check_pairs as chk
from numeric_source import gammas,dot,momenta,slash,dagger

def value(poly,vals):
    total=[]
    for term in re.findall(r'[+-]?[^+-]+',poly):
        v=-1 if term.startswith('-') else 1
        for f in term.lstrip('+-').split('*'):
            name,_,power=f.partition('^')
            v*=(vals[name] if name in vals else float(Fraction(name)))**int(power or 1)
        total.append(v)
    return math.fsum(total)

def gamma3(q,p,gs):
    a,c=slash(q,gs),slash(p,gs)
    return np.array([(a@b@c+b@c@a+c@a@b-a@c@b-c@b@a-b@a@c)/6 for b in gs])

def tensor(terms,old,gs,tag):
    # Both placements use the forward three-form, dagger applied to the tree.
    d=len(gs)
    g=np.array(gs)
    axial=gamma3(old[:4].sum(0),old[tag],gs)
    bar=np.array([dagger(A,gs) for A in axial])
    values=np.zeros(2)
    for c,sq,words in terms:
        names=sorted(set(x for w in words for x in w if isinstance(x,str))-{'J','K'})
        mu=np.array(list(product(range(d),repeat=1+len(names))))
        pref=np.prod(np.where(mu==0,1,-1),axis=1)*complex(2*d-4 if c=='(2*d-4)' else int(c))
        if sq:pref*=dot(sq@old,sq@old)
        table={name:g[h] for name,h in zip(names,mu.T[1:])}
        for side,(a,b) in enumerate([(axial,g),(g,bar)]):
            table.update(J=a[mu[:,0]],K=b[mu[:,0]])
            part=pref.copy()
            for w in words:
                mat=np.eye(len(g[0]))
                for v in w:
                    mat=mat@(table[v] if isinstance(v,str) else slash(v@old,gs))
                part*=np.trace(mat,axis1=-1,axis2=-2)*4/len(g[0])
            values[side]+=part.sum().real
    return values

def compare(a,b):
    return float(np.max(np.abs(np.subtract(a,b))/np.maximum(1,np.abs(b))))

def exchange(gs,raw,maps,polys):
    # Double cut of the exchanged gluon + ghost bubble. Axis pairs reproduce all
    # angular quadratics exactly. Keep each detector leg and VA placement.
    d=len(gs)
    ps=momenta(d,421)
    P=ps[2]+ps[3]
    mass=math.sqrt(dot(P,P))
    b=P[1:]/P[0]
    ga=P[0]/mass
    pts=[]
    for n in np.eye(d-1):
        z=b@n
        u=np.r_[ga*z,n+z*b*ga**2/(ga+1)]
        pts.extend([(P+mass*u)/2,(P-mass*u)/2])
    actual=np.zeros((4,2))
    for (ident,_,den,co),meta in zip(raw,maps,strict=True):
        if not ident.startswith('E.glue.'):continue
        assert co=={'FFA':-4,'FAA':2}
        new=ps[np.array(meta['order'])-1]
        shift=np.array(meta['loop'][:4])@new
        sign=meta['loop'][-1]
        denum=math.prod(dot(v[:4]@ps,v[:4]@ps) for v in den if not v[4])
        tag=int(ident[-1])-1
        for h,k in enumerate(meta['polys']):
            mean=np.mean([value(polys[k],chk.invariants(np.vstack([new,sign*(u-shift)]),d)) for u in pts])
            actual[tag,h]+=(-1)**h*mean/denum
    ref=np.zeros((4,2))
    p1,p2,p3,p4=[slash(v,gs) for v in ps]
    def current(i,W):
        S=ps[2-i]+ps[3]
        a,b=ps[i]+S,ps[1]+S
        aa,bb=slash(a,gs)/dot(a,a),slash(b,gs)/dot(b,b)
        C=[(g@aa@W-W@bb@g)/dot(S,S) for g in gs]
        assert np.max(abs(slash(ps[i],gs)@sum((-1)**(j>0)*s*H for j,(s,H) in enumerate(zip(S,C)))@p2))<1e-10
        return C
    for tag,p in enumerate(ps):
        axial=gamma3(ps.sum(axis=0),p,gs)
        for side,(left,right) in enumerate([(axial,gs),(gs,axial)]):
            for mu in range(d):
                A=current(0,left[mu]); B=current(2,right[mu])
                for i,j in product(range(d),repeat=2):
                    tr=np.trace(p1@A[i]@p2@dagger(B[j],gs)@p3@gs[i]@p4@gs[j])*4/len(gs[0])
                    ref[tag,side]+=(-1)**((mu>0)+(i>0)+(j>0))*tr.real
    return compare(actual,((3*d-2)/(2*(d-1)))*ref)

def check(out,d,rows,maps,polys):
    gs=gammas(d)
    chk.polarization(d,gs)
    ps=momenta(d,3251)
    ext=np.vstack([ps,np.random.default_rng(701).normal(size=d)*.25])
    vals=chk.invariants(ext,d)
    err=gap=0; group=defaultdict(list)
    for (ident,terms,den,co),meta in zip(rows,maps,strict=True):
        assert ident==meta['id']
        tag=int(ident[-1])-1
        old=np.vstack([ps[np.argsort(meta['order'])],meta['loop']@ext])
        assert np.allclose(old[tag],ps[0])
        y=tensor(terms,old,gs,tag)
        gap=max(gap,compare(y[0],y[1]))
        L,R=meta['polys']
        err=max(err,compare([value(polys[L],vals),-value(polys[R],vals)],y))
        ds=tuple(map(tuple,meta['den']))
        assert np.allclose(sorted(dot(a@old,a@old) for a in den),sorted(dot(a@ext,a@ext) for a in ds))
        sign=(-1)**tag
        assert sign==meta['charge'] and (tag<2 or ident.startswith('E.'))
        for col,w in co.items():group[col,ds].append(sign*w*y.sum()/4)
    summed=0
    for col in colors:
        for g in json.loads(gzip.decompress((out/(col+'.json.gz')).read_bytes())):
            key=col,tuple(map(tuple,g['den']))
            summed=max(summed,compare(value(g['num'],vals),math.fsum(group.pop(key))))
        if d==4:
            sectors=Sectors(4)
            sectors.load(out/(col+'.json.gz'))
            assert json.loads(json.dumps(list(sectors.collect())))==json.loads((out/('O'+col+'.json')).read_bytes())
    assert all(abs(math.fsum(v))<1e-10 for v in group.values())
    result=dict(individual=err,grouped=summed,exchange_double_cut=exchange(gs,rows,maps,polys))
    assert max(result.values())<1e-10,result
    assert (gap<1e-10 if d==4 else gap>1e-10),(d,gap)
    return dict(errors=result,max_orientation_difference=gap)

def verify(out):
    raw=list(sources())
    maps=json.loads(gzip.decompress((out/'maps.json.gz').read_bytes()))
    polys=so.read(out/'spin.txt')
    assert len(raw)==len(maps)==184 and len(polys)==368
    # Every exchange carries CF(CF-CA/2). Test the color identity before
    # grouping, then again for each distinct denominator after assembly.
    for _,_,_,co in raw:
        assert sum(co.get(c,0)*k for c,k in zip(colors,(1,2,4)))==0
    residuals=defaultdict(int)
    ctx=Sectors(4).ctx
    for c,k in zip(colors,(1,2,4)):
        for g in json.loads(gzip.decompress((out/(c+'.json.gz')).read_bytes())):
            residuals[tuple(map(tuple,g['den']))]+=k*fmpq_mpoly(g['num'],ctx)
    assert residuals and not any(residuals.values())
    for n in (2,3,4):
        chk.color_check(n)
        F=(n*n-1)/(2*n)
        gs=list(chk.generators(n))
        exchange=sum(np.trace(a@b@a@b) for a,b in product(gs,repeat=2))/n
        assert abs(-4*exchange-(-4*F*F+2*F*n))<1e-10
    result={str(d):check(out,d,raw,maps,polys) for d in (4,6)}
    print(result)
    save(out/'checks.json',dict(colors=[2,3,4],color_identity_groups=len(residuals),checks=result))
if __name__=='__main__':
    assert __debug__
    verify(Path(sys.argv[1]).resolve())
