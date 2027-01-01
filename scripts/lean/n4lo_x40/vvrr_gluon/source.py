"""CF^4 VVRR open-line source for q qbar g g. One orientation of the virtual side."""
from collections import Counter, defaultdict
from itertools import permutations
from pathlib import Path
import json
import lzma
import sys
from scalar import project

p1,p2,p3,p4,k,l=basis=tuple(tuple(int(i==j) for i in range(6)) for j in range(6))
exterior={p1,tuple(-i for i in p2)}
gluon={'a':p3,'b':p4,'c':k,'h':l,'J':(-1,-1,-1,-1,0,0)}


def route(order):
    v=p1
    den=[]
    for i,w in enumerate(order):
        sign=-1 if w in 'ch' and w in order[:i] else 1
        v=tuple(a+sign*b for a,b in zip(v,gluon[w]))
        if i+1<len(order):
            den.append(v)
    assert v==(0,-1,0,0,0,0)
    return tuple(den)


def tag_trace(left,right,tag):
    def chain(s):
        it=iter(route(s))
        for i,v in enumerate(s):
            yield v if v!='J' else basis[tag-1]
            if i+1<len(s):
                yield next(it)
    return (p1,*chain(left),p2,*reversed(tuple(chain(right))))


def graph_words():
    return sorted({''.join(w) for w in permutations('abJcchh') if w.index('c')<w.index('h')})


def canonical(left,right,tag):
    # Fix the first gluon on the virtual line to a and order the first virtual
    # endpoints. Reversing both fermion lines leaves the vector product even.
    reverse=tag==2 or (tag in (3,4) and left.index('J')>3)
    relabel=list(range(6))
    if reverse:
        left,right=left[::-1],right[::-1]
        relabel[:2]=[1,0]
        # A virtual endpoint that was second is now first, with the opposite
        # loop vector after reversing all internal fermion momenta.
    if left.index('a')>left.index('b'):
        left,right=(s.translate(str.maketrans('ab','ba')) for s in (left,right))
        relabel[2:4]=[3,2]
    if left.index('h')<left.index('c'):
        left=left.translate(str.maketrans('hc','ch'))
        relabel[4:]=[5,4]
    p=tuple(relabel)
    return (left,right,relabel[tag-1]+1),p,reverse


def oriented(v):
    return v if next(i for i in v if i)>0 else tuple(-i for i in v)


def prepare():
    words=graph_words()
    tree=tuple(map(''.join,permutations('abJ')))
    assert len(words)==630
    excluded=[s for s in words if exterior.intersection(route(s))]
    records=[]
    reps=Counter()
    for left in words:
        if left in excluded:
            continue
        for right in tree:
            for tag in range(1,5):
                key,perm,reverse=canonical(left,right,tag)
                match=lambda v:tuple(-v[i] if reverse and i>=4 else v[i] for i in perm)
                for src,dst in zip((left,right),key[:2]):
                    old=route(src)
                    expected=tuple(tuple(-x for x in match(v)) for v in reversed(old)) if reverse else tuple(map(match,old))
                    assert expected==route(dst)
                reps[key]+=1
                records.append((left,right,tag,key,perm,reverse))
    groups=defaultdict(Counter)
    metadata={}
    indices={}
    for (left,right,tag),weight in reps.items():
        word=tag_trace(left,right,tag)
        den=route(left)+(k,l)+route(right)
        reorder=(tag-1,)+tuple(i for i in range(6) if i!=tag-1)
        def mapv(v):
            return tuple(v[i] for i in reorder)
        key=(tuple(sorted(map(oriented,map(mapv,den[:8])))),tuple(sorted(map(oriented,map(mapv,den[8:])))))
        idx=str(indices.setdefault(key,len(indices)))
        metadata[idx]=dict(den=key[0]+key[1],tag=1)
        zero=any(a==b==basis[tag-1] for a,b in zip(word,word[1:]+word[:1]))
        if not zero:
            mapped=tuple(v if isinstance(v,str) else mapv(v) for v in word)
            groups[idx][mapped]+=weight
        reps[left,right,tag]=(idx,weight,reorder,zero)
    maps=[dict(left=a,right=b,tag=t,group=reps[key][0],zero=reps[key][3],reverse=rev,
               order=[p[i]+1 for i in reps[key][2]]) for a,b,t,key,p,rev in records]
    print('words',len(words),'LSZ',len(excluded),'total',len(records),'zero',sum(m['zero'] for m in maps),
          'groups',len(metadata),'nonempty',len(groups),'traces',sum(map(len,groups.values())),flush=True)
    assert len(excluded)==138 and len(records)==11808 and sum(m['zero'] for m in maps)==2560
    assert len(groups)==2516 and len(metadata)==3156
    return groups,metadata,dict(excluded=excluded,records=maps)


def run(work,limit=None):
    groups,metadata,maps=prepare()
    work.mkdir(parents=True,exist_ok=True)
    with lzma.open(work/'routing.json.xz','wt',preset=2) as f:
        json.dump(maps,f,separators=(',',':'))
    if limit:
        groups=dict(list(groups.items())[:limit])
    path=work/'projected.json.xz'
    raw=count=0
    temp=path.with_suffix('.tmp')
    with lzma.open(temp,'wt',preset=1) as f:
        f.write('[')
        for i,(idx,poly) in enumerate(project(work,groups)):
            if i:
                f.write(',')
            rec=dict(id=idx,**metadata[idx],num=poly)
            json.dump(rec,f,separators=(',',':'))
            raw+=len(poly)
            count+=poly!='0'
            if i%100==0:
                print(i,raw,count,flush=True)
        f.write(']\n')
    temp.replace(path)
    print('numerators',raw,'nonzero',count,'compressed',path.stat().st_size,flush=True)


if __name__=='__main__':
    run(Path(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else None)
