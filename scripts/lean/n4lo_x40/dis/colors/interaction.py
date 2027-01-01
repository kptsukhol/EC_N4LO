"""Open the ordered pure JJ graphs for the forward spin-two DIS amplitudes."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import gzip
import json
import sys

DIS = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(DIS))
from colors.gauge import _connected
from forcer.backend import eliminate, route

DATA = DIS.parents[3]/'results/lean'
PIN = '86e2e71888b52eb90fb117996db7a980436802ff3a390d6781fdc4786d0e2ffd'
COLORS = ('FFFF','FFFA','FFAA','FAAA','QFA')
DIV = dict(zip(COLORS,(1,2,24,96,2),strict=True))
INPUTS = DATA/'n4lo_x40/dis/colors/interaction.json.gz'
CHECKSUM = {3:'7c1cf04a0a43eca8deb46b9ce509cbc02af1d00e0936543b82a04f9a7b736692',
            4:'5d169bb0f5312ddc6bb471923180f6b8940d1607f1f27117612dff5a74b69ccb'}


def geometry(p,n):
    """Order the quark lines by the cycle, keep the original signed gluon ports."""
    cycles = p['loops']
    multi = len(cycles)>1
    loop = sum(cycles,[])
    assert loop[0]==p['currents'][0]
    links = {i:e for i,e in enumerate(p['edges'],1) if e[2]!='q'}
    ferm = {u:i for i,(u,v,t) in enumerate(p['edges'],1) if t=='q'}
    if n==3 and not multi:
        # Insertion of an adjacent pair immediately after mu multiplies the
        # trace by CF. Strip just this distinguished pair and its two vertices.
        pair = [i for i,(a,b,t) in links.items() if {a,b}==set(loop[1:3]) and t=='A']
        if not pair:
            return
        del links[pair[0]]
        loop = loop[:1]+loop[3:]
    m=len(loop)
    edges = [(u,v,'q') for cycle in (cycles if multi else [loop])
             for u,v in zip(cycle,cycle[1:]+cycle[:1])]
    if multi:
        assert all(ferm[a]==i for i,(a,b,t) in enumerate(p['edges'],1) if t=='q')
        assert all(tuple(p['edges'][ferm[a]-1])==(a,b,t) for a,b,t in edges)
    edges.extend(links.values())
    ids = [ferm[v] for v in loop]+list(links)
    index = {e:m+i for i,e in enumerate(links,1)}
    attach = [0]*m
    for edge,(a,b,t) in links.items():
        for v in (a,b):
            if v in loop:
                i=loop.index(v)
                assert t=='A' and not attach[i]
                attach[i]=index[edge]
    j=loop.index(p['currents'][1])
    assert [i for i,v in enumerate(attach) if not v]==[0,j]
    vertices=[]
    for v,ports in sorted(p['ports'].items(),key=lambda x:int(x[0])):
        fields=''.join(links[e][2] for e in ports)
        kind={'AAA':'G','ccA':'C','AAAA':'F'}[fields]
        names=[index[e]*(1 if links[e][1]==int(v) else -1) for e in ports]
        if kind=='C':
            assert names[0]>0 and names[1]<0
        vertices.extend([kind,*names])
    return loop,j,edges,ids,attach,vertices


def open_lines(n,p,geom,omitted):
    loop,j,edges,ids,attach,vertices=geom
    m=len(loop)
    # Each last quark edge carries a free cycle momentum. Q enters at mu.
    multi=len(p['loops'])>1
    lengths=list(map(len,p['loops'])) if multi else [m]
    ends=[sum(lengths[:i+1]) for i in range(len(lengths))]
    incidence = [[int(a==v)-int(b==v) for a,b,t in edges]+[int(v==loop[0])-int(v==loop[j])]
                 for v in loop+[int(x) for x in sorted(p['ports'],key=int)]]
    A,piv=eliminate(incidence,range(len(edges)))
    free=[i for i in range(len(edges)) if i not in piv]
    assert len(free)==n+1 and free[:len(ends)]==[i-1 for i in ends]
    vec={k:(0,)+tuple(int(k==i) for i in free) for k in free}
    for k,row in zip(piv,A):
        vec[k]=(row[-1],)+tuple(-row[i] for i in free)
    lines=[vec[i] for i in range(len(edges))]
    for row in incidence:
        assert all(sum(a*b for a,b in zip(row,col))==v for col,v in zip(zip(*lines),[row[-1]]+[0]*(n+1),strict=True))
    # Multitrace diagrams use both current orders with half quark weight.
    for cut in range(0 if multi else j,len(edges)):
        target=str(n)+('q' if cut<m else 'g')
        y=lines[cut]
        pivot=next(i for i,end in enumerate(ends,1) if cut<end) if cut<m else max(i for i,v in enumerate(y) if v)
        assert pivot and abs(y[pivot])==1
        shifts=[x[pivot]*y[pivot] for x in lines]
        hard=[tuple(v-h*b for i,(v,b) in enumerate(zip(x,y)) if i!=pivot) for x,h in zip(lines,shifts)]
        for end,length in zip(ends,lengths):
            if end-length<=cut<end:continue
            ix=slice(end-length,end)
            h=min((0,1,-1),key=lambda t:sum(b!=t for b in shifts[ix]))
            shifts[ix]=[b-h for b in shifts[ix]]
        assert shifts[cut]==1 and not any(hard[cut])
        active=hard[:cut]+hard[cut+1:]
        if not all(map(any,active)) or not _connected(active):
            omitted[target]+=1
            continue
        r=route(active)
        def number(name):
            v=name.lstrip('-')
            return (-1 if name.startswith('-') else 1)*(1 if v=='Q' else 1+int(v[1:]))
        nums=list(map(number,r.p))
        nums.insert(cut,0)
        assert max(map(abs,nums))<=12
        prefix=[n,m,j,len(edges),cut,len(p['ports'])]
        if multi:
            prefix[0]=-n
            prefix.extend([len(lengths),*lengths])
        prefix.extend(t for pair in zip(nums,shifts) for t in pair)
        prefix.extend(attach)
        prefix.extend(vertices)
        yield target,r.topology,r.vx,ids[cut], ' '.join(map(str,prefix))


def build(n):
    raw=(DATA/'n4lo_cf4/reuse/pure68_scope.json.gz').read_bytes()
    assert sha256(raw).hexdigest()==PIN and n in (3,4)
    table=json.loads(gzip.decompress(raw))
    assert table['basis']==list(COLORS) and len(table['parents'])==6150
    counts,omitted=Counter(),Counter()
    parents=set()
    result=defaultdict(dict)
    for jj,p in table['parents'].items():
        if n==4 and p['group']=='four exchanges': continue
        geom=geometry(p,n)
        if geom is None: continue
        weights={}
        for i,c in enumerate(COLORS):
            vals=[-Fraction(p['signed_factor'])*Fraction(row[i])*DIV[c] for row in p['vectors']]
            assert all(v.denominator==1 for v in vals)
            if any(vals):
                counts[c]+=1
                weights[c]=' '.join(str(int(v)) for v in vals)
        if not weights:continue
        parents.add(int(jj))
        for key,top,vx,cut,body in open_lines(n,p,geom,omitted):
            entry=result[key].setdefault(top,dict(vx=vx,rows=[]))
            assert entry['vx']==vx
            entry['rows'].append([int(jj),cut,body,weights])
    cuts=[(jj,cut) for groups in result.values() for g in groups.values() for jj,cut,_,_ in g['rows']]
    assert len(cuts)==len(set(cuts)) and {jj for jj,_ in cuts}==parents
    print(n,counts,'excluded cuts',omitted,flush=True)
    if n==4:
        assert (len(parents),len(cuts))==(4950,39678)
        assert counts==dict(FFFA=1470,FFAA=2857,FAAA=3057,QFA=276)
    else:
        assert counts==dict(FFFF=105,FFFA=190,FFAA=189)
    return dict(result)


def selected(group,c):
    for jj,cut,body,weights in group['rows']:
        if c in weights:
            yield [jj,cut],body+' '+weights[c]+'\n'


def encode(group,c):
    ids,rows=zip(*selected(group,c))
    assert len({tuple(i) for i in ids})==len(ids)
    return list(ids),''.join(rows).encode()


@lru_cache(maxsize=1)
def inputs(path=INPUTS,n=4):
    raw=gzip.decompress(path.read_bytes())
    if sha256(raw).hexdigest()!=CHECKSUM[n]:
        raise ValueError(f'wrong {n}-loop interaction table: {path}')
    return json.loads(raw)


def projection(key,top,color):
    c=color.removeprefix('int')
    group=inputs()[key][top]
    ids,raw=encode(group,c)
    meta=dict(color=color,ids=ids,subset='interaction',divisor=DIV[c],jj=PIN,
              gluon_input=sha256(raw).hexdigest(),topology=top,key=key)
    return group['vx'], dict(**meta,source=sha256(json.dumps(meta,sort_keys=True).encode()).hexdigest()), raw


if __name__=='__main__':
    assert __debug__
    n=int(sys.argv[1])
    data=build(n)
    for key,table in data.items():
        for c in COLORS:
            count=[sum(c in w for *_,w in group['rows']) for group in table.values()]
            if sum(count):print(key,c,sum(count),sum(bool(k) for k in count),flush=True)
    out=Path(sys.argv[2])
    out.write_bytes(gzip.compress(json.dumps(data,sort_keys=True,separators=(',',':')).encode(),mtime=0))
