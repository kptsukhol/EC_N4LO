"""Open spinors, physical gluons and explicit six-term antisymmetrization."""
from itertools import permutations, product
from pathlib import Path
import hashlib
import gzip
import json
import sys
import numpy as np
from source import ROOT
from rrr_gluon.check import point, scalar, matrix, spinors, gammas, transverse, dot, W, norm


def ordered(ps,order,pol):
    d=ps.shape[1]
    gs=np.array(gammas(d))
    bra=spinors(ps[0],gs).conj().T@gs[0]
    ket=spinors(ps[1],gs)
    metric=np.array([1]+[-1]*(d-1))
    def slash(u):
        return np.einsum('...i,ijk->...jk',u*metric,gs)
    qtot=ps.sum(axis=0)
    Q=slash(qtot)
    def axial(P):
        return (Q@gs@P + gs@P@Q + P@Q@gs - P@gs@Q - gs@Q@P - Q@P@gs)/6
    vertices=np.concatenate([gs,axial(slash(ps[0])),axial(slash(ps[1])),Q[None]])[:,None]
    current=(-qtot,vertices)
    def line(*gluons):
        out=0
        chain0=tuple((k,slash(v)) for k,v in gluons)
        for i in range(len(chain0)+1):
            chain=chain0[:i]+(current,)+chain0[i:]
            amp=bra
            mom=ps[0]
            for k,g in chain[:-1]:
                mom=mom+k
                amp=amp@g@(slash(mom)/norm(mom))
            out=out+amp@chain[-1][1]@ket
        return out
    p,q,r=ps[list(order)]
    A,B,C=(pol[i] for i in order)
    P=p+q+r
    D=W(p,A,q,B)/norm(p+q)
    E=W(q,B,r,C)/norm(q+r)
    G=(W(p+q,D,r,C)+W(p,A,q+r,E)+2*dot(A,C)[...,None]*B
       -dot(A,B)[...,None]*C-dot(B,C)[...,None]*A)/norm(P)
    return (line((p,A),(q,B),(r,C))+line((p+q,D),(r,C))
            +line((p,A),(q+r,E))+line((P,G)))


def physical(ps,g):
    d=ps.shape[1]
    x=2*dot(ps,ps.sum(0))
    metric=np.array([1]+[-1]*(d-1))
    ward=0.
    values=[]
    for i,j,a,b,c in permutations(range(5)):
        if not a<b<c:continue
        legs=(a,b,c)
        vectors=list(product(*(transverse(ps[t]) for t in legs)))
        # Extra three external polarization choices for the Ward tests.
        for m in range(3):
            vectors.append(tuple(ps[t] if m==l else vectors[0][l] for l,t in enumerate(legs)))
        pol={t+2:np.array(axis) for t,axis in enumerate(zip(*vectors))}
        p=ps[[i,j,a,b,c]]
        amps=np.array([ordered(p,s,pol) for s in permutations((2,3,4))])
        ward=max(ward,float(np.linalg.norm(amps[:,-1])/np.linalg.norm(amps)),
                 float(np.linalg.norm(amps[:,:,-3:])/np.linalg.norm(amps)))
        vec,qtag,btag=np.split(amps[:,:-1,:-3],3,axis=1)
        lhs=(vec*metric[None,:,None,None,None]).reshape(6,-1)
        tags=[]
        for axial,f in ((qtag,1/(2*x[i])),(btag,-1/(2*x[j]))):
            tensor=lhs@axial.reshape(6,-1).conj().T
            tags.append(f*np.einsum('ij,ijk->k',tensor.real,g)/6)
        values.append(tags)
    return np.mean(values,axis=0)*4/(2**(d//2)),ward


if __name__=='__main__':
    path=Path(sys.argv[1])
    g,err=matrix()
    files={c:gzip.decompress((path/f'{c}.json.gz').read_bytes()) for c in ('FFF','FFA','FAA')}
    data={c:json.loads(v) for c,v in files.items()}
    output={'color_trace_error':err,'sources':{c:dict(groups=len(data[c]),
        sha256=hashlib.sha256(v).hexdigest()) for c,v in files.items()}}
    for d in (4,6):
        ps=point(d)
        tags,ward=physical(ps,g)
        form=np.array([scalar(a,ps) for a in data.values()])
        rel=float(np.max(np.maximum(abs(form-tags.sum(axis=0)),abs(tags[0]-tags[1]))/np.maximum(abs(form),1)))
        print(d,'ward',ward,'transverse',tags,'FORM',form,'err',rel,flush=True)
        assert max(rel,ward)<1e-9
        output[d]=dict(ward=ward,quark=tags[0].tolist(),antiquark=tags[1].tolist(),
                       form=form.tolist(),relative_error=rel)
    (path/'checks.json').write_text(json.dumps(output,indent=2)+'\n')
