"""Physical charge tags on the three-gluon final state, with no tag averaging."""
from itertools import permutations, product
from pathlib import Path
import hashlib
import gzip
import json
import sys
import numpy as np
from source import ROOT
from rrr_gluon.check import point, scalar, matrix, ordered, transverse, longitudinal, dot


def physical(ps,g):
    d=ps.shape[1]
    q=ps.sum(0)
    x=2*dot(ps,q)
    ward=0.
    values=[]
    qa,qb=2/3,-1/3
    for i,j,a,b,c in permutations(range(5)):
        if not a<b<c:continue
        vectors=list(product(*(transverse(ps[t]) for t in (a,b,c))))
        pol={t+2:np.array(axis) for t,axis in enumerate(zip(*vectors))}
        p=ps[[i,j,a,b,c]]
        amplitudes=np.array([ordered(p,s,pol)
                             for s in permutations((2,3,4))]).reshape(6,6,-1)
        ward=max(ward,float(np.linalg.norm(amplitudes[:,5])/np.linalg.norm(amplitudes[:,:5])))
        amp=amplitudes[:,:2]/x[[i,j]][None,:,None]
        weights=2*np.array([qa,-qb])/(qa-qb)
        tensor=(amp*weights[None,:,None]).reshape(6,-1)@amp.reshape(6,-1).conj().T
        values.append(np.einsum('ij,ijk->k',tensor.real,g)/6)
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
        rhs=longitudinal(ps)
        val,ward=physical(ps,g)
        form=np.array([scalar(a,ps) for a in data.values()])
        rel=float(np.max(abs(form-val)/abs(val)))
        print(d,'longitudinal Ward',rhs,'current',ward,'transverse',val,'FORM',form,'err',rel,flush=True)
        assert max(rel,rhs,ward)<1e-9
        output[d]=dict(longitudinal=float(rhs),current=ward,transverse=val.tolist(),
                       form=form.tolist(),relative_error=rel)
    (path/'checks.json').write_text(json.dumps(output,indent=2)+'\n')
