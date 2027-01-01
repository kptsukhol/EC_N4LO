"""Dispatch one generation of grouped 4-loop descendants from m4.

The native .route stream is the one used for m3. A delta of -1 means no
shifted line. For carpets the first bubble slot x is the number of physical
propagators, immediately before the old ISP slots.
"""
from collections import Counter,defaultdict
from io import StringIO
import json
from pathlib import Path
import sys
import time

from cuts import cuts
from grouped import Groups
from choose_bubble import write_chosen
import carpet
from plan import generators
from triangle import analyze,choose_triangle,layout,write_triangle
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'dressed2'))
from placements import placements


def quotient(out,basis,delta,mask,preferred):
    print(delta,mask,len(preferred),file=out)
    for row in preferred:print(*row,file=out)
    for div,moves in generators(basis,mask):
        print(div,len(moves),*(x for step in moves for x in step),file=out)


def prepare(item,groups):
    basis=item['basis']
    rows=tuple(map(tuple,basis['physical']))
    shifts=item['shifts']
    history=tuple(map(tuple,item['history']))
    assert history in (((0,0),),((-6,0),))
    assert len(rows)==len(shifts) and 5<=len(rows)<=11 and len(basis['matrix'])==14
    assert all(t in (0,1) for t in shifts) and sum(shifts)<=int(history==((0,0),))
    delta=shifts.index(1) if sum(shifts) else -1
    pref,masks=placements(rows,shifts,14-len(rows))
    masks=sorted(masks,reverse=True)
    assert masks and masks[0]==(1<<len(rows))-1
    fixed=1<<delta if delta>=0 else 0
    bymask=defaultdict(list)
    for nu in pref:
        m=fixed|sum(1<<i for i,n in enumerate(nu) if n>0)
        assert m in masks
        bymask[m].append(nu)
    classes={}
    routes={}
    stream=StringIO()
    print(delta,len(masks),*masks,file=stream)
    for m in masks:
        kind,ops=cuts(rows,m,shifts)
        classes[m]=kind
        if kind=='bubble':
            routes[m]='B'
            print('B',file=stream)
            child,*_=write_chosen(stream,groups,basis,shifts,m,ops[0],history)
            print(child,file=stream)
        elif kind=='triangle':
            try:
                op=choose_triangle(basis,shifts,m,ops)
            except ValueError:
                # A cyclic inactive block invalidates the Euler grade.
                # Keep the original coordinates in the full IBP quotient.
                info=layout(basis)
                assert all(analyze(info,shifts,m,op) is None for op in ops)
                routes[m]='Q'
                print('Q',file=stream)
                quotient(stream,basis,delta,m,bymask[m])
            else:
                routes[m]='T'
                print('T',file=stream)
                write_triangle(stream,basis,shifts,m,op)
        else:
            assert kind=='irreducible by these rules'
            op=carpet.find(rows,m)
            if op:
                routes[m]='C'
                print('C',file=stream)
                child,*_=write_chosen(stream,groups,*carpet.exchange(basis,shifts,m,op),history)
                print(child,file=stream)
            else:
                routes[m]='Q'
                print('Q',file=stream)
                quotient(stream,basis,delta,m,bymask[m])
    print('END',file=stream)
    return stream.getvalue(),dict(classes=classes,preferred=[[a,b] for a,b in pref.items()],routes=routes)


def run(registry,dest,gids=()):
    assert __debug__
    if registry.is_dir():registry=registry/'registry.json'
    assert registry.resolve()!=(dest/'registry.json').resolve()
    records=json.loads(registry.read_text())
    if isinstance(records,dict):records=records['records']
    if not gids:gids=range(len(records))
    assert len(set(gids))==len(gids) and all(0<=i<len(records) for i in gids)
    dest.mkdir(parents=True,exist_ok=True)
    groups=Groups()
    start=time.process_time()
    for gid in gids:
        text,data=prepare(records[gid],groups)
        (dest/f'{gid}.route').write_text(text)
        (dest/f'{gid}.cuts').write_text(json.dumps(data,separators=(',',':'))+'\n')
        print(gid,dict(Counter(data['routes'].values())),len(groups.records),round(time.process_time()-start,2),flush=True)
    (dest/'registry.json').write_text(json.dumps(groups.records,separators=(',',':'))+'\n')


if __name__=='__main__':
    registry,dest,*gids=sys.argv[1:]
    run(Path(registry),Path(dest),list(map(int,gids)))
