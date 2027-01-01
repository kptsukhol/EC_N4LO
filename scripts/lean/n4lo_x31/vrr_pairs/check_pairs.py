"""Independent SU(N), Clifford algebra, Furry and vacuum-polarization tests."""
from fractions import Fraction
from itertools import combinations,product
from pathlib import Path
import json,math,sys
import numpy as np
from source import colors,sources,read
from check import evaluate
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'nnlo_detector_moments'))
from numeric_source import gammas,dot,momenta,slash,dagger

def generators(n):
    for k in range(1,n):
        yield np.diag([1]*k+[-k]+[0]*(n-k-1))/np.sqrt(2*k*(k+1))
        for j in range(k):
            for f in (1,1j):
                g=np.zeros((n,n),complex)
                g[j,k],g[k,j]=f/2,f.conjugate()/2
                yield g

def color_check(n):
    g=np.array(list(generators(n)))
    F,A,f=(n*n-1)/(2*n),n,.5
    weights=dict(FFF=F**3,FFA=F**2*A,FAA=F*A*A,FFf=F**2*f,FAf=F*A*f,Fff=F*f*f)
    tr=np.trace
    words=np.einsum('aij,bjk,cki->abc',g,g,g)
    # Direct and exchanged sewings, with one secondary flavor.
    cf=lambda name,j:sum(weights[k]*w for k,w in colors[name][j].items())
    for name,rev in [('parallel',False),('cross',True)]:
        direct=exchange=0
        for a,b,c in product(g,repeat=3):
            first=c@a@b
            other=(a@c if rev else c@a)@b
            direct+=tr(first)*tr(other)
            exchange+=tr(first@other)
        assert abs(2*direct/n-cf(name,0))<1e-11
        assert abs(-4*exchange/n-cf(name,1))<1e-11
    # A surviving three-generator trace pair carries d_abc^2/(16 N).
    assert np.isclose(np.sum((4*words.real)**2),(n*n-1)*(n*n-4)/n)
    for a in g:
        sandwich=sum(b@a@b for b in g)
        assert np.allclose(sandwich,(F-A/2)*a)
    assert np.allclose(np.einsum('abc,aij,bjk->cik',4j*words.imag,g,g),-A*g/2)

def polarization(d,gs):
    # The two-particle discontinuity gives the bubble tensor modulo scaleless pinches.
    P=np.eye(d)[0]
    metric=np.diag([1]+[-1]*(d-1))
    gg=ff=0
    for n in np.eye(d)[1:]:
        for l in ((P+n)/2,(P-n)/2):
            v=(np.einsum('ij,k->ijk',metric,P+l)+np.einsum('jk,i->ijk',metric,P-2*l)
               +np.einsum('ki,j->ijk',metric,l-2*P))
            gg+=np.einsum('iab,jab,a,b->ij',v,v,metric.diagonal(),metric.diagonal())/2-np.outer(l,l-P)
            ff-=np.einsum('aij,bji->ab',np.array(gs)@slash(l,gs),np.array(gs)@slash(l-P,gs))*4/len(gs[0])
    for matrix,coef in [(gg,(3*d-2)/(2*(d-1))),(ff,-2*(d-2)/(d-1))]:
        assert np.allclose(matrix/(2*(d-1)),coef*(metric-np.outer(P,P)))

def tensor(terms,old,gs):
    d=len(gs)
    total=0
    for c,sq,words in terms:
        names=sorted(set(x for w in words for x in w if isinstance(x,str)))
        mu=np.array(list(product(range(d),repeat=len(names))))
        coef=np.prod(np.where(mu==0,1,-1),axis=1)*complex(2*d-4 if c=='(2*d-4)' else int(c))
        g={k:np.array(gs)[m] for k,m in zip(names,mu.T)}
        if sq:coef*=dot(sq@old,sq@old)
        for word in words:
            mat=np.eye(len(gs[0]))
            for v in word:mat=mat@(g[v] if isinstance(v,str) else slash(v@old,gs))
            coef*=np.trace(mat,axis1=-1,axis2=-2)*4/len(gs[0])
        total+=coef.sum()
    return total.real

def invariants(ext,d):
    variables={f's{i+1}{j+1}':2*dot(ext[i],ext[j]) for i,j in combinations(range(4),2)}
    variables.update({f't{i+1}':2*dot(ext[i],ext[-1]) for i in range(4)})
    variables.update(u=dot(ext[-1],ext[-1]),d=d)
    return variables

def phase_check(ps,gs,route,polys):
    # l and P-l lightlike. Axis pairs integrate every second moment exactly.
    d=len(gs)
    P=ps[2]+ps[3]
    mass=np.sqrt(dot(P,P))
    beta=P[1:]/P[0]
    gamma=P[0]/mass
    samples=[]
    for n in np.eye(d)[1:]:
        par=beta@n[1:]
        t=np.r_[gamma*par,n[1:]+beta*par*gamma**2/(gamma+1)]
        samples.extend([(P+mass*t)/2,(P-mass*t)/2])
    actual=np.zeros(4)
    for (ident,_,den,co),meta,poly in zip(sources(),route,polys,strict=True):
        if 'Fff' not in co:continue
        new=ps[np.array(meta['order'])-1]
        shift=np.array(meta['loop'][:4])@new
        sign=meta['loop'][-1]
        mean=np.mean([evaluate(poly,invariants(np.vstack([new,sign*(l-shift)]),d)) for l in samples])
        actual[int(ident[-1])-1]+=co['Fff']*mean/math.prod(dot(v[:4]@ps,v[:4]@ps) for v in den if not v[4])
    p1,p2,p3,p4=[slash(p,gs) for p in ps]
    A,B=ps[0]+P,ps[1]+P
    prop1,prop2=slash(A,gs)/dot(A,A),slash(B,gs)/dot(B,B)
    ref=[]
    for p in (p1,p2,p3,p4):
        current=[g@prop1@p-p@prop2@g for g in gs]
        assert np.allclose(p1@sum((1 if i==0 else -1)*v*J for i,(v,J) in enumerate(zip(P,current)))@p2,0)
        total=0
        for i,j in product(range(d),repeat=2):
            total+=(-1)**((i>0)+(j>0))*np.trace(p1@current[i]@p2@dagger(current[j],gs))*np.trace(p3@gs[i]@p4@gs[j])
        ref.append(total.real*(4/len(gs[0]))**2/mass**4)
    expected=-4*(d-2)/(d-1)*np.array(ref)
    residual=max(abs(actual-expected)/np.maximum(1,abs(expected)))
    assert residual<1e-10,residual
    print('d',d,'Fff four-tag tree times bubble vs loop',residual)

def verify(folder,d):
    ps=momenta(d,421)
    ext=np.vstack([ps,np.random.default_rng(69).normal(size=d)*.25])
    gs=gammas(d)
    polarization(d,gs)
    variables=invariants(ext,d)
    route=json.loads((folder/'mapping.json').read_text())
    tables={col:json.loads((folder/f'{col}.json').read_text()) for col in ('FFF','FFA','FAA','FFf','FAf','Fff','S')}
    sums={col:[[] for _ in groups] for col,groups in tables.items()}
    err=0
    polys=read(folder/'spin.txt')
    phase_check(ps,gs,route,polys)
    for (ident,terms,den,co),meta,poly in zip(sources(),route,polys,strict=True):
        assert meta['id']==ident and meta['coefficients']=={k:str(v) for k,v in co.items()}
        old=np.vstack([ps[np.argsort(meta['order'])],meta['loop']@ext])
        assert np.allclose(old[int(ident[-1])-1],ps[0])
        y=tensor(terms,old,gs)
        err=max(err,abs(evaluate(poly,variables)-y)/max(1,abs(y)))
        for col,index in meta.get('groups',{}).items():
            row=tables[col][index]
            assert row['tag']==1 and np.allclose(sorted(dot(a@old,a@old) for a in den),
                                                 sorted(dot(a@ext,a@ext) for a in row['den']))
            sums[col][index].append(float(Fraction(co[col]))*y)
    for col,groups in tables.items():
        for row,terms in zip(groups,sums[col],strict=True):
            assert terms
            y=math.fsum(terms)
            err=max(err,abs(evaluate(row['num'],variables)-y)/max(1,abs(y)))
    assert err<1e-10,err
    print('d',d,'maximum scaled trace and group deviation',err)

if __name__=='__main__':
    for n in (2,3,4):color_check(n)
    for d in (4,6):verify(Path(sys.argv[1]),d)
