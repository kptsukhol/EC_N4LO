"""One-loop times conjugate one-loop, Abelian four-particle cuts."""
from collections import Counter, defaultdict
from functools import cache
from itertools import permutations, product
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1]/'n4lo_x31'))
from vrr.project import add, neg, chord, line, form

basis = tuple(tuple(int(i==j) for i in range(6)) for j in range(6))
p1,p2,p3,p4,L,R = basis
q = add(*basis[:4])
X = (0,)*6  # 2 q.p1


def graphs(ch, right, tag):
    k = R if right else L
    mom = dict(J=neg(q),c=k,C=neg(k))
    def rename(w):
        return tuple(('h' if x=='c' else 'b' if ch=='E' and x=='a' else x)
                     if right else x for x in w)
    if ch == 'G':
        for u in chord('aJb'):
            A,da = line(p1,p2,u,dict(mom,a=p3,b=p4),tag)
            yield u,rename(A),(),da+(k,)
        return
    assert ch == 'E'
    i,j = (p3,p1) if right else (p1,p3)
    pair = add(j,p4)
    loops = [(u,'a',pair) for u in chord('Ja')]
    loops += [(u,v,pair) for u in ('Ja','aJ') for v in chord('a')]
    loops += [(u,v,add(pair,neg(k))) for u in ('Jca','cJa','caJ') for v in ('ca','ac')]
    for u,v,a in loops:
        A,da = line(i,p2,u,dict(mom,a=a),tag)
        B,db = line(j,p4,v,dict(mom,a=neg(a),c=k if 'C' in v else neg(k)),tag)
        yield u+'-'+v,rename(A),rename(B),da+db+(k,a)


def sources(ch):
    for t,tag in enumerate(basis[:4],1):
        for left,right in product(graphs(ch,False,tag),graphs(ch,True,tag)):
            u,A,B,da = left
            v,C,D,db = right
            word = (p1,)+A+(p2,)+C[::-1]
            if ch == 'E':
                word += (p3,)+B+(p4,)+D[::-1]
            assert len(word)==20 and len(da)==len(db)==5
            assert Counter(i for i in word if isinstance(i,str))==dict.fromkeys('abch',2)
            yield f'{ch}.{u}.{v}.{t}',word,da+db,(1 if ch=='G' else -4) # twice physical factor


def orient(v):
    return neg(v) if (v[4] or v[5] or next((i for i in v if i),0))<0 else v


def transport(v,mat):
    return tuple(sum(a*b for a,b in zip(v,col)) for col in zip(*mat))


@cache
def affine(ds,i,perm):
    assert ds and all(v[i]==1 for v in ds)
    best = None
    for origin in set(ds):
        for s in (1,-1):
            mapped=tuple(sorted(tuple(s*(v[j]-origin[j]) for j in perm)+basis[i][4:] for v in ds))
            shift=tuple(-origin[j] for j in perm)+tuple(s*b for b in basis[i][4:])
            cand=(sum(abs(a) for v in mapped for a in v),mapped,shift)
            if best is None or cand<best: best=cand
    return best


@cache
def canonical(ds,tag):
    # The two virtual momenta never mix. Keep their prescriptions distinct.
    virt = [tuple(v for v in ds if v[j]) for j in (4,5)]
    if not all(virt):
        return None
    if any(len(set(rows))<2 or all(sum(a!=b for a,b in zip(u,v))<=1
            for u,v in product(rows,repeat=2)) for rows in virt):
        return None
    fixed = () if tag is None else (tag,)
    best=None
    for rest in permutations(i for i in range(4) if i not in fixed):
        perm = fixed+rest
        base = tuple(basis[perm.index(i)] for i in range(4))
        hard = tuple(orient(tuple(v[i] for i in perm)+(0,0)) for v in ds if not any(v[4:]))
        nl,dl,sl=affine(virt[0],4,perm)
        nr,dr,sr=affine(virt[1],5,perm)
        cand=(nl+nr,tuple(sorted(hard+dl+dr)),base+(sl,sr))
        if best is None or cand<best: best=cand
    _,den,mat=best
    assert den==tuple(sorted(orient(transport(v,mat)) for v in ds))
    assert tag is None or mat[tag]==p1
    return den,mat


def compact(word):
    def norm(w):
        names=iter('abch')
        ids={}
        out=[]
        for v in w:
            if isinstance(v,str):
                if v not in ids: ids[v]=next(names)
                out.append(ids[v])
            else: out.append(v)
        return tuple(out)
    # Unit external slash squares vanish. Cyclic permutation and reversal
    # preserve the trace of 20 gamma matrices.
    if any(x==y and x in basis[:4] for x,y in zip(word,word[1:]+word[:1])):
        return None
    return min((norm(w[j:]+w[:j]) for w in (word,word[::-1])
                for j,v in enumerate(w) if v==p1),key=repr)


def groups(ch):
    grouped=defaultdict(Counter)
    maps=[]
    for id_,word,den,twice in sources(ch):
        tag=int(id_[-1])-1
        ds,mat=canonical(tuple(sorted(map(orient,den))),tag)
        mapped=tuple(v if isinstance(v,str) else transport(v,mat) for v in word)
        sign=1
        normal=[]
        for v in mapped:
            if isinstance(v,str):
                normal.append(v)
            else:
                a=orient(v)
                sign*=1 if a==v else -1
                normal.append(a)
        key=compact(tuple(normal))
        counter=grouped[ds]
        if key is not None: counter[key]+=sign*twice
        maps.append((id_,mat,ds,twice,key is None))
    rows={ds:{word:c for word,c in g.items() if c} for ds,g in sorted(grouped.items())}
    return rows,maps


if __name__=='__main__':
    for ch in 'GE':
        g,m=groups(ch)
        print(ch,len(m),len(g),sum(map(bool,g.values())),sum(map(len,g.values())),flush=True)
