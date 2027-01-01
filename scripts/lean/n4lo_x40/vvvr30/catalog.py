"""Signed scalar source and exact charge conjugation test."""
from run import *
import numpy as np

PAIRS = [(i,j) for j in range(6) for i in range(j+1) if i!=j or i>=3]


def read(wd,word):
    path=wd/f'{word}.bin.gz'
    data=gzip.decompress(path.read_bytes())
    return {(tree,tag):np.frombuffer(buf,dtype='<i4').reshape(-1,2)
            for tree,tag,buf in rows(word,data)},hashlib.sha256(data).hexdigest()


def source(wd,word):
    """Coefficient maps by (word,tree,tag). The polynomial has a common 1/64."""
    data,_=read(wd,word)
    for (tree,tag),table in data.items():
        key=table[:,0].copy()
        ids=[]
        for _ in range(6):
            ids.append(key%18)
            key//=18
        den=route(word)+route(tree)+list(LOOPS)
        yield dict(word=word,tree=tree,tag=tag,den=den,coeff=table[:,1],d_power=key,
                   products=np.array(ids).T)


def charge(w):
    labels=list(dict.fromkeys(ch for ch in reversed(w) if ch in 'ABC'))
    i=[1,0,2]+[3+'ABC'.index(ch) for ch in labels]
    return w[::-1].translate(str.maketrans(''.join(labels),'ABC')),i


def verify(wd,w):
    r,idx=charge(w)
    assert charge(r)[0]==w
    rows,h=read(wd,w)
    partner,_=read(wd,r)
    sign=np.array([1,1,1,-1,-1,-1])
    pairs=[tuple(sorted((idx[i],idx[j]))) for i,j in PAIRS]
    reverse=np.array([PAIRS.index(t) for t in pairs])
    signs=np.array([sign[i]*sign[j] for i,j in PAIRS])
    # Encoded monomials are sorted lexicographically by (i,j).
    ranks=np.array([sorted(PAIRS).index(t) for t in PAIRS])
    unranks=np.argsort(ranks)
    swap={1:2,2:1,3:3}
    assert {(t[::-1],swap[j]) for t,j in partner}==set(rows)
    for u in [w,'GJ','JG']:
        v=r if u==w else u[::-1]
        a=np.array(route(v))*sign
        assert np.array_equal(a[:,np.argsort(idx)],-np.array(route(u))[::-1])
    for (tree,tag),a in partner.items():
        key=a[:,0].copy()
        val=a[:,1].copy()
        digits=[]
        for _ in range(6):
            digits.append(ranks[reverse[key%18]])
            val*=signs[key%18]
            key//=18
        for digit in np.sort(digits,axis=0)[::-1]:
            key=key*18+unranks[digit]
        actual=np.stack([key,val],axis=1)
        assert np.array_equal(actual[np.argsort(key)],rows[tree[::-1],swap[tag]])
    return dict(word=w,reverse=r,sha256=h,
                lengths=[len(rows.get(k,())) for k in JOBS])


def main(wd):
    keep=[w for w in words() if not set(route(w)).intersection(EXTERNAL)]
    records=[verify(wd,w) for w in keep]
    assert {q['word']:q['sha256'] for q in records}==json.loads((wd/'hashes.json').read_text())
    print(json.dumps(records,separators=(',',':')))


if __name__=='__main__':
    main(Path(sys.argv[1]))
