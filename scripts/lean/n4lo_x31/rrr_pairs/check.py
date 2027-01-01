"""Independent physical-polarization and explicit SU(N) checks of the mapped source."""
from itertools import permutations
from pathlib import Path
import gzip
import hashlib
import json
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from rrr.check import point, spinors, scalar, dot, gammas, slash, transverse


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
            [t,t.swapaxes(2,4),t.transpose(0,1,4,5,2,3)]]


def numeric(ps):
    dim=ps.shape[1]
    gs=gammas(dim)
    spin=[spinors(p,gs) for p in ps]
    metric=np.array([1]+[-1]*(dim-1))
    q=ps.sum(0)
    tags=np.array([slash(p,gs) for p in [*ps,q]])[:,None]
    x=np.array([2*dot(q,p) for p in ps])
    def chain(i,j,vertices):
        mat=np.eye(len(gs[0]))
        k=ps[i]
        for p,g in vertices[:-1]:
            k=k+p
            mat=mat@g@slash(k,gs)/dot(k,k)
        return spin[i].conj().T@gs[0]@mat@vertices[-1][1]@spin[j]

    def amplitudes(i,j,k,l,a):
        # Last tag and polarization are longitudinal Ward replacements.
        gluon=ps[a]
        eps=np.array(transverse(gluon)+[gluon])
        P=ps[k]+ps[l]
        R=P+gluon
        s=dot(P,P)
        t=dot(R,R)
        current=(-q,tags)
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

    sums=np.zeros((3,5,5),complex)
    ward=0.
    for a in range(5):
        pairs=list(permutations(i for i in range(5) if i!=a))
        amps={}
        for p in pairs:
            full=amplitudes(*p,a)
            A,B,C,D,X=full
            for partial in (A+D+X,B-D-X,C+D):
                ward=max(ward,np.linalg.norm(partial[-1]),np.linalg.norm(partial[:,-1]))
            amps[p]=full[:,:-1,:-1]/np.sqrt(x[None,:,None,None,None,None,None])
        for i,j,k,l in pairs:
            left=amps[i,j,k,l].reshape(5,-1)
            for u,right in enumerate((amps[i,j,k,l],amps[k,j,i,l].swapaxes(3,5),
                                       amps[k,l,i,j].transpose(0,1,2,5,6,3,4))):
                sums[u]+=left@right.reshape(5,-1).conj().T
    f=4/len(gs[0])
    return sums*np.array([f**2,-2*f,f**2])[:,None,None]/120,float(ward)


def verify(work):
    names=['FFF','FFA','FAA','FFf','FAf','S']
    paths={n:work/(n+'.json.gz') for n in names}
    if not paths['FFF'].exists():
        paths['FFF']=work.parent/'rrr/exchange.json.gz'
    files={n:gzip.decompress(path.read_bytes()) for n,path in paths.items()}
    data={n:json.loads(v) for n,v in files.items()}
    report={'sources':{n:dict(groups=len(data[n]),nonzero=sum(v!='0' for v in data[n].values()),
            sha256=hashlib.sha256(files[n]).hexdigest()) for n in names},'checks':[]}
    for d in (4,6):
        ps=point(d)
        spin,ward=numeric(ps)
        print('ward',d,ward,flush=True)
        assert ward<1e-8
        values={n:scalar(v,ps) for n,v in data.items()}
        print('scalar',values,flush=True)
        for n in (2,3,4):
            cf=(n*n-1)/(2*n)
            den=(n*n-1)*(n*n-4)/n**2
            src=np.array([(values['FFf']*cf**2+values['FAf']*cf*n)/2,
                          values['FFF']*cf**3+values['FFA']*cf**2*n+values['FAA']*cf*n**2,
                          values['S']*den])
            actual=np.sum(spin*gram(n),axis=(1,2)).real
            err=abs(actual-src)/np.maximum(1,abs(actual))
            print(d,n,actual,src,err,flush=True)
            assert max(err)<1e-8
            report['checks'].append(dict(d=d,Nc=n,spin=actual.tolist(),scalar=src.tolist(),
                                         relative_error=err.tolist(),ward_norm=ward))
    (work/'checks.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    verify(Path(sys.argv[1]))
