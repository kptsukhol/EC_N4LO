"""N4LO CF^4 interference, exchange of identical final-state quarks."""
from collections import Counter
from functools import cache
from itertools import permutations,product
import json,lzma,sys
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[4]
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
P1,P2,P3,P4,K,L=BASIS=tuple(tuple(int(i==j)for j in range(6))for i in range(6))
Q=(1,1,1,1,0,0)
ZERO=(0,)*6
def add(*vectors):
    return tuple(map(sum,zip(*vectors)))

def neg(v):
    return tuple(-a for a in v)

def skeleton(order):
    """Unlabelled chord pairings on two open lines. Require an exchange."""
    letters='abc'[:order+1]
    for raw in sorted(set(permutations(letters*2))):
        if tuple(dict.fromkeys(raw))!=tuple(letters):
            continue
        for n in range(1,len(raw)):
            split=[''.join(raw[:n]),''.join(raw[n:])]
            links=[x for x in letters if split[0].count(x)==1]
            if not links:continue
            # Last joining gluon carries the residual momentum.
            residual=links[-1]
            momenta={'J':neg(Q)}
            for c,k in zip(letters.replace(residual,''),(K,L)[:order],strict=True):
                momenta[c]=k
            momenta[residual]=add(P3,P4,*[neg(momenta[x]) for x in links[:-1]])
            for c in letters:
                momenta[c.upper()]=neg(momenta[c])
            directed=''.join(c.upper() if c in raw[:i] else c for i,c in enumerate(raw))
            u,v=directed[:n],directed[n:]
            for j in range(n+1):
                yield u[:j]+'J'+u[j:],v,momenta,tuple(momenta[c] for c in letters),len(links)


def line(first,last,seq,mom):
    prop=[]
    k=first
    for c in seq:
        k=add(k,mom[c])
        prop.append(k)
    assert prop.pop()==neg(last)
    return tuple(prop)


def virtual(order=2):
    for u,v,mom,photons,bridges in skeleton(order):
        a=line(P1,P2,u,mom)
        b=line(P3,P4,v,mom)
        if any(r in (P1,neg(P2)) for r in a) or any(r in (P3,neg(P4)) for r in b):
            continue
        yield u,v,a,b,photons,bridges


def chain(seq,prop,tag):
    word=[]
    for i,c in enumerate(seq):
        word.append(tag if c=='J' else c.lower())
        if i<len(prop):word.append(prop[i])
    return tuple(word)


def products():
    for u,v,a,b,photons,bridges in virtual():
        for tree in ('Jh','hJ'):
            p14=add(P1,P4)
            h=line(P3,P2,tree,dict(J=neg(Q),h=p14))
            den=a+b+photons+h+(p14,)
            assert len(den)==10
            for i,tag in enumerate(BASIS[:4],1):
                word=((P1,)+chain(u,a,tag)+(P2,)+chain(tree,h,tag)[::-1]+(P3,)
                      +chain(v,b,tag)+(P4,'h'))
                assert len(word)==20 and all(word.count(k)==2 for k in 'abch')
                yield f'{u}-{v}.{tree}.{i}',word,den,i,bridges


@cache
def maps(den):
    """Send a pair of virtual chords to ±k, ±l, retaining compact invariant sums."""
    arr=np.array(den,dtype=np.int64)
    candidates=[]
    for p,r in permutations(set(den),2):
        det=p[4]*r[5]-p[5]*r[4]
        if abs(det)!=1:continue
        shifts=np.array([p,r],dtype=np.int64)
        for s,t in product((1,-1),repeat=2):
            m=np.eye(6,dtype=np.int64)
            m[4:]=det*np.array([[r[5],-p[5]],[-r[4],p[4]]])@(np.array([K,L])*np.array([[s],[t]])-shifts*np.array([1]*4+[0]*2))
            candidates.append(m)
    mm=np.stack(candidates)
    routed=arr@mm
    costs=np.sum(np.abs(routed),axis=(1,2))
    return [tuple(tuple(map(int,w))for w in m)for m in mm[costs==min(costs)]]


def orient(v):
    return neg(v) if next(w for w in v[::-1] if w)<0 else v


def apply(v,m):
    if isinstance(v,str):return v
    return add(*(r if a==1 else neg(r) for a,r in zip(v,m) if a))


def canonical(den,tag):
    def candidates():
        for m in maps(den):
            ds=tuple(map(orient,(apply(v,m)for v in den)))
            for rest in permutations(j for j in range(4) if j!=tag-1):
                order=(tag-1,)+rest+(4,5)
                def rename(v):return tuple(v[j]for j in order)
                yield tuple(sorted(orient(rename(v))for v in ds)),tuple(map(rename,m))
    ds,m=min(candidates())
    assert m[tag-1]==P1
    assert abs(m[4][4]*m[5][5]-m[5][4]*m[4][5])==1
    assert ds==tuple(sorted(orient(apply(v,m))for v in den))
    return ds,m


def groups():
    rows={}
    routes=[]
    for ident,word,den,tag,bridges in products():
        route=dict(id=ident,bridges=bridges,factor=-4)
        routes.append(route)
        if any(a==b==BASIS[tag-1] for a,b in zip(word,word[1:]+word[:1])):
            route['zero']='adjacent null slashes'
            continue
        ds,m=canonical(den,tag)
        key=rows.setdefault(ds,(len(rows),Counter()))
        key[1][tuple(apply(v,m)for v in word)]-=4
        route.update(group=key[0],map=m)
    return {str(i):row for i,row in rows.values()},list(rows),routes


def write(path,data):
    path.write_bytes(lzma.compress((json.dumps(data,separators=(',',':'))+'\n').encode()))


def project_all(out):
    from vvrr_gluon.scalar import project
    rows,den,routes=groups()
    assert len(routes)==len({r['id'] for r in routes})==1408
    assert len(den)==825 and sum('zero' in r for r in routes)==478
    write(out/'routing.json.xz',routes)
    target=out/'projected.json.xz'
    temp=target.with_suffix('.tmp')
    nonzero=0
    ids=[[]for _ in den]
    for row in routes:
        if 'group'in row:ids[row['group']].append(row['id'])
    with lzma.open(temp,'wt',preset=3) as stream:
        stream.write('[')
        for j,(key,poly) in enumerate(project(out/'spin',rows)):
            assert int(key)==j and ids[j]
            nonzero+=poly!='0'
            if j:stream.write(',')
            json.dump(dict(id=j,den=den[j],tag=1,num=poly),stream,separators=(',',':'))
        stream.write(']\n')
    assert j+1==len(den)
    temp.replace(target)
    print('groups',len(den),'nonzero',nonzero,'compressed',target.stat().st_size,flush=True)

if __name__=='__main__':
    for n in range(3):
        print(n,len(list(skeleton(n))),Counter(a[-1]for a in virtual(n)),flush=True)
    out=Path(sys.argv[1]).resolve()
    out.mkdir(exist_ok=True,parents=True)
    project_all(out)
