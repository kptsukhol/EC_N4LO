"""Map three-loop massless form factors to Zenodo 15079434 rows 1 through 22."""
from functools import cache
from pathlib import Path
import hashlib, json, re, sys
from itertools import product, permutations
import numpy as np
import sympy as s

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'n4lo_x31'))
from catalog import TAGGED,frames,momentum,orient,square

DIGEST='b3e4775cd13fc7844db27c012b15ad549dc165a5c6ad74e4c92efb49ded8ae48'
B=np.array([1,41,41**2,41**3,41**4],dtype=np.int64)


@cache
def read():
    raw=TAGGED.with_name('values-4l.m')
    with raw.open('rb') as f:
        assert hashlib.file_digest(f,'sha256').hexdigest()==DIGEST
    data={}
    with raw.open() as src:
        for i in range(1,23):
            header=next(src).strip(' {},\n')
            lines=header.split('*')
            den=tuple(momentum(w[4:-1]) for w in lines if w.startswith('den['))
            cuts=orient([momentum(w[4:-1]) for w in lines if w.startswith('cut[')])
            assert len(cuts)==2 and len(den)+2==len(lines)
            _,inv=next(frames(cuts,den))
            inv=np.asarray(inv)
            mat=np.asarray(den)@inv
            coeff,lo,hi=re.fullmatch(r'\s*SeriesData\[ep, 0, \{(.*)\}, (-?\d+), (\d+), 1\]\},\s*',next(src)).groups()
            coeff=coeff.replace('Mzv[5, 3]','z5_3')
            coeff=re.sub(r'Mzv\[(\d)\]',r'z\1',coeff)
            assert re.fullmatch(r'[0-9*^+\-/()z, _]+',coeff)
            seq=list(map(s.sympify,coeff.split(',')))
            assert len(seq)==int(hi)-int(lo) or i==3
            data[i]=dict(den=den,cuts=cuts,inv=inv,mat=mat,lo=int(lo),hi=int(hi)-1,
                         coeff={j:v for j,v in enumerate(seq,int(lo))})
    return data


def maps(den,equal=True):
    """Return a signed change of basis from each fitting published integral."""
    rows=np.asarray(den)
    choices=np.array(list(permutations(range(len(rows)),3)))
    if len(choices)==0:
        return {}
    basis=rows[choices]
    piv=basis[np.abs(np.rint(np.linalg.det(basis[:,:,2:])))==1]
    if not len(piv):
        return {}
    sign=np.array(list(product((1,-1),repeat=3)))
    triples=(piv[:,None]*sign[None,:,:,None]).reshape(-1,3,5)
    n=len(triples)
    trans=np.empty((2*n,5,5),dtype=np.int64)
    trans[:n,:2]=np.eye(5,dtype=int)[:2]
    trans[n:,:2]=np.eye(5,dtype=int)[:2][::-1]
    trans[:n,2:]=trans[n:,2:]=triples
    keys=np.abs(rows@B)
    coded=trans@B
    out={}
    for i,ref in read().items():
        m=ref['mat']
        if len(m)>len(den) or equal and len(m)!=len(den):
            continue
        idx=np.flatnonzero(np.isin(np.abs(coded@m.T),keys).all(axis=1))
        for j in idx:
            mat=ref['inv']@trans[j]
            actual=sorted(square(tuple(x)) for x in np.asarray(ref['den'])@mat)
            target=sorted(square(tuple(x)) for x in rows)
            if (actual==target if equal else set(actual)<=set(target)):
                assert abs(s.Matrix(mat).det())==1
                pos=[int(square(tuple(v)) in actual) for v in rows]
                out[i]=dict(matrix=mat.tolist(),indices=pos)
                break
    return out


def lookup(master,graphs):
    family,idx=re.fullmatch(r'(v\w+)\[([\d ,\-]+)\]',master).groups()
    ns=list(map(int,idx.split(',')))
    if min(ns)<0 or max(ns)>1:
        return {}
    den=graphs[family][1]['den']
    return maps([v[:1]+v[2:] for n,v in zip(ns,den,strict=True) if n])


if __name__=='__main__':
    wd=Path(sys.argv[1])
    if (wd/'graphs.json').exists():
        graphs=json.loads((wd/'graphs.json').read_text())
    else:
        graphs={'vp':(None,json.loads((wd/'graph.json').read_text()))}
    names=sorted({l.split()[0] for p in wd.glob('results/*/masters*') for l in p.read_text().splitlines() if l})
    for name in names:
        print(name, list(lookup(name,graphs)))
