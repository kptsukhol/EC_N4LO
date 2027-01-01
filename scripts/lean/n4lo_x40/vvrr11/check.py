"""Check every denominator and every summed numerator by explicit gamma matrices."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import gzip, json, sys, time
import numpy as np
from flint import fmpq_mpoly_ctx, fmpq_mpoly
from source import sources,here
sys.path.insert(0,str(here.parents[1]/'nnlo_detector_moments'))
from numeric_source import gammas, slash, dot

pairs=list(combinations(range(6),2))+[(4,4),(5,5)]
names=['s12','s13','s14','t1','w1','s23','s24','t2','w2','s34','t3','w3','t4','w4','m','u','v','d']


def check(path,d,ch,rows,routes):
    # Small integer null vectors with arbitrary scale. In six dimensions the
    # off-shell loop pair spans two further directions outside the cut span.
    p=np.array([[1,1,0,0,0,0],[2,0,2,0,0,0],[1,0,0,-1,0,0],
                [1,0,-1,0,0,0],[1,1,-1,1,-1,0],[-1,-1,0,1,1,1]])[:,:d]
    assert not any(dot(v,v) for v in p[:4])
    gs=gammas(d)
    n=len(gs[0])
    slash_basis=np.array([slash(v,gs) for v in p])
    signs=np.array([1]+[-1]*(d-1))
    gamma=np.asarray(gs)
    def direct(word,mat):
        # Contract each metric index at its second occurrence.
        axes=[]
        chain=np.eye(n)
        vectors=np.einsum('ij,jab->iab',mat,slash_basis)
        for v in word:
            if not isinstance(v,str):
                chain=chain@np.einsum('i,iab->ab',v,vectors)
            elif v in axes:
                j=axes.index(v)
                chain=(np.moveaxis(chain,j,-3)@(gamma*signs[:,None,None])).sum(-3)
                axes.pop(j)
            else:
                axes.append(v)
                chain=chain[...,None,:,:]@gamma
        assert not axes
        a=np.trace(chain)*4/n
        assert a.imag==0 and a.real==int(a.real)
        return int(a.real)
    sums=[0]*len(rows)
    for (ident,word,den,twice),route in zip(sources(ch),routes,strict=True):
        assert route['id']==ident and route['twice']==twice
        j=route['group']
        mat=np.array(route['matrix'])
        assert abs(round(np.linalg.det(mat)))==1
        assert (mat[int(ident[-1])-1]==np.eye(6,dtype=int)[0]).all()
        assert (mat[4:,4:]*np.eye(2,dtype=int)==mat[4:,4:]).all()
        def squares(ds):
            return sorted(tuple(-v if (v[4] or v[5] or next(a for a in v if a))<0 else v) for v in ds)
        assert squares(np.array(den)@mat)==squares(np.array(rows[j]['den']))
        a=direct(word,mat)
        assert a%2==0 and (not route['nilpotent'] or a==0)
        sums[j]+=a*twice//2
    print(ch,d,'matrix checks',len(routes),flush=True)
    return sums,tuple(int((1 if i==j else 2)*dot(p[i],p[j])) for i,j in pairs)+(d,)


def main(path,ch):
    with gzip.open(path/'projected.json.gz','rt') as f: rows=json.load(f)
    with gzip.open(path/'routing.json.gz','rt') as f: routes=json.load(f)
    ts=[check(path,d,ch,rows,routes) for d in (4,6)]
    ctx=fmpq_mpoly_ctx.get(names)
    count=Counter()
    for j,row in enumerate(rows):
        poly=fmpq_mpoly(row['num'],ctx)
        for (ref,point),d in zip(ts,(4,6)):
            v=poly(*point)
            assert v==ref[j],(j,d,v,ref[j])
            count[d]+=int(v!=0)
    print(ch,'all groups matched exactly. Nonzero',count,flush=True)

if __name__=='__main__':
    assert __debug__
    main(Path(sys.argv[1])/sys.argv[2],sys.argv[2])
