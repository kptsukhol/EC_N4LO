"""Validate serialized four-loop dispatcher outputs and projection slots."""
from collections import Counter,defaultdict
from io import StringIO
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sys

import numpy as np
from atlas import connected,preferred
from bubble import write_bubble
from cuts import cuts
from grouped import _lift
from plan_test import rank
from triangle import choose_triangle,layout,operator,write_triangle
import carpet


def ints(stream):
    return list(map(int,next(stream).split()))


def bubble(stream,basis,shifts,history,mask,ops,children,kind):
    rows=tuple(map(tuple,basis['physical']))
    if kind=='B':
        args=basis,shifts,mask,ops[0]
    else:
        args=carpet.exchange(basis,shifts,mask,carpet.find(rows,mask))
    n,m,i,j,q,a,b,h=ints(stream)
    assert (n,m)==(14+(kind=='C'),9) and (i,j)==args[3][:2]
    if kind=='C':assert i==len(rows) and a==-5-sum(shifts) and q==-2
    direct=ints(stream)
    assert len(direct)==n and all(-2<=j<m for j in direct)
    def form():
        r=ints(stream)
        assert len(r)==1+3*r[0]
        assert all(0<=k<=m for k in r[1::3]) and all(y>0 for y in r[3::3])
    labels=[]
    for _ in range(h):
        t,x,y=ints(stream)
        assert -1==direct[t] and y>0
        labels.append(t)
        form();form()
    assert len(set(labels))==h
    for _ in range(h*(h+1)//2):form()
    gid,=ints(stream)
    assert 0<=gid<len(children)
    child=children[gid]
    base,s,ka,kb=write_bubble(StringIO(),*args)
    assert (ka,kb)==(a,b)
    assert _lift(tuple(map(tuple,base['physical'])),tuple(s),
                 tuple(map(tuple,child['basis']['physical'])),tuple(child['shifts']))
    assert child['history']==sorted(history+[sorted([a,b])])
    return gid


def quotient(stream,basis,delta,mask,labels):
    d,m,k=ints(stream)
    assert (d,m,k)==(delta,mask,len(labels))
    assert sorted(ints(stream) for _ in range(k))==sorted(labels)
    # Recover the directions from the changes of the four bare loop
    # squares. Independent quadratic probes span all 15 coordinates.
    H=np.array([*basis['matrix'],[0]*14+[1]],dtype=np.int64)
    J=np.rint(np.linalg.inv(H)).astype(np.int64)
    assert (H@J==np.eye(15)).all()
    coords=[*basis['coordinates'],[4,4]]
    grid=np.array([[int(i in pair) for i in range(5)] for pair in combinations_with_replacement(range(5),2)])
    def forms(x):
        v=np.array([(1+(i!=j))*x[:,i]*x[:,j] for i,j in coords])
        return H@v
    directions=[]
    for _ in range(20):
        div,count,*terms=ints(stream)
        assert len(terms)==count*3
        G=np.zeros_like(H)
        for i,j,c in zip(terms[::3],terms[1::3],terms[2::3]):
            assert 0<=i<14 and 0<=j<15 and c
            G[i,j]-=c
        R=J@G@H
        A=np.zeros((5,5),dtype=np.int64)
        for i in range(4):
            for j in range(5):
                v=R[i,coords.index([min(i,j),max(i,j)])]
                if i==j:assert not v%2
                A[i,j]=v//(1+(i==j))
        assert np.trace(A)==div and rank(A.tolist(),1000003)==1
        z=grid@A.T
        assert (forms(grid+z)-forms(grid-z)==2*G@forms(grid)).all()
        directions.append(A[:4].reshape(-1).tolist())
    assert rank(directions,1000003)==20


def run(registry,dest,gids):
    records=json.loads(registry.read_text())
    lower=json.loads((dest/'registry.json').read_text())
    seen=set()
    counts=Counter()
    for gid in gids or range(len(records)):
        item=records[gid]
        basis=item['basis']
        rows=tuple(map(tuple,basis['physical']))
        shifts=item['shifts']
        idx=json.loads((dest/f'{gid}.cuts').read_text())
        stream=iter((dest/f'{gid}.route').read_text().splitlines())
        delta,count,*masks=ints(stream)
        assert delta==(shifts.index(1) if sum(shifts) else -1)
        fixed=1<<delta if delta>=0 else 0
        valid=[m for m in range(1<<len(rows)) if m&fixed==fixed and
               connected(tuple(v for j,v in enumerate(rows) if m>>j&1))]
        assert masks==valid[::-1] and len(valid)==count==len(idx['classes'])==len(idx['routes'])
        bymask=defaultdict(list)
        for nu,images in idx['preferred']:
            bymask[fixed|sum(1<<j for j,n in enumerate(nu) if n>0)].append([nu,images])
        for m in masks:
            typ=next(stream)
            c,ops=cuts(rows,m,shifts)
            assert idx['classes'][str(m)]==c and idx['routes'][str(m)]==typ
            if c=='triangle':
                info=layout(basis)
                cyclic=all(operator(info,m,op)[2] for op in ops)
                assert typ==('Q' if cyclic else 'T')
            else:
                assert typ==('B' if c=='bubble' else 'C' if carpet.find(rows,m) else 'Q')
            counts[typ]+=1
            if typ in ('B','C'):
                seen.add(bubble(stream,basis,shifts,item['history'],m,ops,lower,typ))
            elif typ=='T':
                tmp=StringIO()
                write_triangle(tmp,basis,shifts,m,choose_triangle(basis,shifts,m,ops))
                for row in tmp.getvalue().splitlines():assert row==next(stream)
            else:
                labels=preferred(dict(item,mask=m))
                assert sorted(bymask[m])==sorted(labels)
                quotient(stream,basis,delta,m,[nu for nu,images in labels])
        assert next(stream)=='END' and next(stream,None) is None
    assert len(seen)==len(lower)
    print('checked',sum(counts.values()),'sectors',dict(counts),len(seen),'children')


if __name__=='__main__':
    assert __debug__
    src,dest,*gids=sys.argv[1:]
    run(Path(src),Path(dest),list(map(int,gids)))
