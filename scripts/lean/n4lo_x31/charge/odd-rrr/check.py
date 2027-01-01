"""Compare with physical gluons, six-term antisymmetrization and direct SU(N) color matrices."""
from source import *
from rrr.check import point, spinors, scalar, dot, gammas, slash, transverse
from hashlib import sha256
from itertools import permutations
import gzip
import numpy as np

def gram(n):
    # Hermitian generators with tr(Ta Tb) = delta_ab/2.
    g=[]
    for i in range(n):
        for j in range(i):
            t=np.zeros((n,n),complex)
            t[i,j]=.5
            g.extend([t+t.T,1j*(t-t.T)])
        if i:
            g.append(np.diag([1]*i+[-i]+[0]*(n-1-i))/np.sqrt(2*i*(i+1)))
    g=np.array(g)
    ab=g[:,None]@g[None,:]
    a=np.einsum('abij,bkl->aijkl',ab,g)
    b=np.einsum('baij,bkl->aijkl',ab,g)
    c=np.einsum('bij,abkl->aijkl',g,ab)
    d=np.einsum('bij,bakl->aijkl',g,ab)
    t=np.array([a,b,c,d,a-b])
    assert np.max(abs(t[-1]-d+c))<1e-12
    return [t.reshape(5,-1)@v.reshape(5,-1).conj().T/n for v in
            [t,t.swapaxes(2,4),t.swapaxes(3,5)]]


def numeric(ps,exchange):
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
        primary=[*gs,*ax[i],*ax[j]]
        if exchange:primary.extend([*ax[k],*ax[l]])
        current=(-q,np.array(primary)[:,None])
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
    for gluon in (range(5) if exchange else [None]):
        amps={}
        for i,j,k,l,a in permutations(range(5)):
            if exchange and a!=gluon:continue
            full=amplitudes(i,j,k,l,a)
            A,B,C,D,X=full
            for partial in (A+D+X,B-D-X,C+D):
                ward=max(ward,np.linalg.norm(partial[:,-1]))
            vector,*tags=np.split(full[:,:,:-1],5 if exchange else 3,axis=1)
            lhs=(vector*metric[None,:,None,None,None,None,None]).reshape(5,-1)
            if not exchange:
                for index,tag,weight in [(0,tags[0],1/(2*x[i])),(1,tags[1],-1/(2*x[j]))]:
                    sums[index]+=weight*(lhs @ tag.reshape(5,-1).conj().T)
            else:
                terms=[sign*tag/(2*x[leg]) for leg,sign,tag in zip((i,j,k,l),(1,-1,1,-1),tags,strict=True)]
                amps[i,j,k,l]=(lhs,sum(terms))
        for (i,j,k,l),(lhs,_) in amps.items():
            # Interchange identical quarks and antiquarks separately.
            for index,right in enumerate((amps[k,j,i,l][1].swapaxes(3,5),amps[i,l,k,j][1].swapaxes(4,6))):
                sums[index]-=lhs @ right.reshape(5,-1).conj().T
    f=4/len(gs[0])
    return sums*(f if exchange else f**2)/120,float(ward)

def verify(out,mode):
    exchange=mode=='exchange'
    raw={c:gzip.decompress((out/(c+'.json.gz')).read_bytes()) for c in CHANNELS[mode]}
    report={'sha256':{c:sha256(f).hexdigest() for c,f in raw.items()},'checks':[]}
    for d in (4,6):
        ps=point(d)
        spin,ward=numeric(ps,exchange)
        vals={c:scalar(json.loads(f),ps) for c,f in raw.items()}
        assert ward<1e-8,ward
        for n in (2,3,4):
            cf=(n*n-1)/(2*n)
            if exchange:
                scalar_value=vals['FFF']*cf**3+vals['FFA']*cf**2*n+vals['FAA']*cf*n**2
                tags=np.sum(spin*np.array(gram(n)[1:]),axis=(1,2)).real
            else:
                scalar_value=(vals['FFf']*cf**2+vals['FAf']*cf*n)/2
                tags=np.sum(spin*gram(n)[0],axis=(1,2)).real
            err=max(abs(tags[0]-tags[1]),abs(sum(tags)-scalar_value))/max(1,abs(scalar_value))
            print(d,n,scalar_value,tags,err,ward,flush=True)
            assert err<1e-9
            report['checks'].append(dict(d=d,Nc=n,scalar=scalar_value,quark=tags[0],antiquark=tags[1],
                                         relative_error=err,ward_norm=ward))
    (out/'checks.json').write_text(json.dumps(report,indent=1)+'\n')

if __name__=='__main__':
    verify(Path(sys.argv[1]),sys.argv[2] if len(sys.argv)>2 else 'direct')
