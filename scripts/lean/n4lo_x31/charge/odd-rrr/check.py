"""Compare with physical gluons, six-term antisymmetrization and direct SU(N) color matrices."""
from source import *
from rrr.check import point, spinors, scalar, dot, gammas, slash, transverse
from rrr_pairs.check import gram
from hashlib import sha256
from itertools import permutations
import gzip
import numpy as np

def numeric(ps):
    dim=ps.shape[1]
    gs=gammas(dim)
    spin=[spinors(p,gs) for p in ps]
    metric=np.array([1]+[-1]*(dim-1))
    q=ps.sum(0)
    # Explicitly antisymmetrize all six products, independently of FORM.
    Q=slash(q,gs)
    def axial(p):
        P=slash(p,gs)
        return [(Q@M@P+M@P@Q+P@Q@M-P@M@Q-M@Q@P-Q@P@M)/6 for M in gs]
    ax=[axial(p) for p in ps]
    x=np.array([2*dot(q,p) for p in ps])
    def chain(i,j,vertices):
        mat=np.eye(len(gs[0]))
        k=ps[i]
        for p,g in vertices[:-1]:
            k=k+p
            mat=mat@g@slash(k,gs)/dot(k,k)
        return spin[i].conj().T@gs[0]@mat@vertices[-1][1]@spin[j]

    def amplitudes(i,j,k,l,a):
        # Last polarization is a gluon Ward replacement.
        gluon=ps[a]
        eps=np.array(transverse(gluon)+[gluon])
        P=ps[k]+ps[l]
        R=P+gluon
        s=dot(P,P)
        t=dot(R,R)
        current=(-q,np.array([*gs,*ax[i],*ax[j]])[:,None])
        real=(gluon,np.array([slash(e,gs) for e in eps]))
        out=[0]*4
        J=[]
        K=[]
        for g,m in zip(gs,metric):
            u=chain(k,l,[(P,g)])
            K.append(u)
            for order in permutations(range(3)):
                vertices=[(current,real,(P,g))[v] for v in order]
                part=chain(i,j,vertices)
                idx=int(order.index(1)>order.index(2))
                out[idx]+=m*part[...,None,None]*u/s
            v=chain(i,j,[current,(R,g)])+chain(i,j,[(R,g),current])
            J.append(v[:,0])
            for idx,seq in enumerate(([real,(-R,g)],[(-R,g),real])):
                part=chain(k,l,seq)
                out[2+idx]+=m*v[...,None,None]*part[:,None,None]/t
        # Lorentz indices of the cubic vertex are lowered explicitly.
        A=np.einsum('mn,e->mne',np.diag(metric),eps@(metric*(-R-P)))
        B=np.einsum('m,en->mne',(P-gluon)*metric,eps*metric)
        C=np.einsum('em,n->mne',eps*metric,(gluon+R)*metric)
        vertex=np.einsum('mwij,nkl,mne->weijkl',J,K,A+B+C,optimize=True)/(t*s)
        return np.array(out+[vertex])

    sums=np.zeros((2,5,5),complex)
    ward=0.
    for i,j,k,l,a in permutations(range(5)):
        full=amplitudes(i,j,k,l,a)
        A,B,C,D,X=full
        for partial in (A+D+X,B-D-X,C+D):
            ward=max(ward,np.linalg.norm(partial[:,-1]))
        vector,qtag,btag=np.split(full[:,:,:-1],3,axis=1)
        lhs=(vector*metric[None,:,None,None,None,None,None]).reshape(5,-1)
        for index,tag,weight in [(0,qtag,1/(2*x[i])),(1,btag,-1/(2*x[j]))]:
            sums[index]+=weight*(lhs @ tag.reshape(5,-1).conj().T)
    return sums*(4/len(gs[0]))**2/120,float(ward)

def verify(out):
    raw={c:gzip.decompress((out/(c+'.json.gz')).read_bytes()) for c in ('FFf','FAf')}
    report={'sha256':{c:sha256(f).hexdigest() for c,f in raw.items()},'checks':[]}
    for d in (4,6):
        ps=point(d)
        spin,ward=numeric(ps)
        vals={c:scalar(json.loads(f),ps) for c,f in raw.items()}
        assert ward<1e-8,ward
        for n in (2,3,4):
            cf=(n*n-1)/(2*n)
            scalar_value=(vals['FFf']*cf**2+vals['FAf']*cf*n)/2
            tags=np.sum(spin*gram(n)[0],axis=(1,2)).real
            err=max(abs(tags[0]-tags[1]),abs(sum(tags)-scalar_value))/max(1,abs(scalar_value))
            print(d,n,scalar_value,tags,err,ward,flush=True)
            assert err<1e-9
            report['checks'].append(dict(d=d,Nc=n,scalar=scalar_value,quark=tags[0],antiquark=tags[1],
                                         relative_error=err,ward_norm=ward))
    (out/'checks.json').write_text(json.dumps(report,indent=1)+'\n')

if __name__=='__main__':
    verify(Path(sys.argv[1]))
