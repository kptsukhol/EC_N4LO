"""Directed JJ parents with more than one fermion cycle, before DIS openings.

The graph factor is the signed QGRAF multiplicity. Multiply the color vectors
by its negative for the normalized DIS source. Vertices and edge references
are one-based. Order 3 and 2 project by stripping a distinguished adjacent
exchange after mu. Their color keys retain one or two prefixed F labels.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import product
import json
from math import lcm
from pathlib import Path
import sys

BASIS=('FFFf','FFAf','FAAf','FFff','FAff','Ffff','FS','AS','fS','QFF')
DIV=dict(zip(BASIS,(1,4,24,1,4,1,16,32,16,1),strict=True))
RAW='b998fc1a0093b8ac548b8432f6d46aa847a9c34e9cdc6b2b1cec2d52a9cb98d6'
SCOPE='6f39e7548a42cf6f73f7237327bdb246a20cf49dbc431c6b6d8ef316f0815ca6'
PIN='2d45330f690a36bf1867d861ab068128212d66894457a2143286fc4e82d79e8e'
DATA=Path(__file__).resolve().parents[5]/"results/lean/n4lo_x40/dis/colors/flavor_graphs.json.gz"


def ports(edges,loops):
    legs=defaultdict(list)
    for i,(u,v,h) in enumerate(edges,1):
        if h!='q':
            legs[u].append(i)
            legs[v].append(i)
    words=[[i for v in loop for i in legs[v]] for loop in loops]
    vertices={}
    for v in sorted(legs.keys()-set().union(*loops)):
        def priority(i):
            u,_,kind=edges[i-1]
            return 2 if kind=='A' else int(u==v)
        vertices[str(v)]=sorted(legs[v],key=priority)
    return words,vertices


def projected(words,split):
    # T_F=1/2. Charge conjugation reverses a cycle with parity (-1)^L
    # including currents. The spin-two insertion is C even. All directed
    # parents and openings are retained with their original multiplicities.
    labels={}
    w=tuple(tuple(labels.setdefault(x,len(labels)) for x in word) for word in words)
    return contractions(w,split)


@lru_cache(None)
def contractions(words,split):
    assert sum(map(len,words))==8
    sea=len(words)-1-int(split)
    # The only independent symmetrized box is the four-line bridge.
    # Once a commutator is expanded, spurious box parts cancel in pairs.
    box=int(not split and len(words)==2 and all(len(w)==len(set(w))==4 for w in words))
    terms=Counter()
    choices=[]
    for i,word in enumerate(words):
        sign=(-1)**(len(word)+int(split and i<2))
        choices.append([(1,word),(sign,word[::-1])])
    for choice in product(*choices):
        edges=defaultdict(list)
        coeff=1
        nxt=[]
        for factor,word in choice:
            coeff*=factor
            start=len(nxt)
            for e in word:
                edges[e].append(len(nxt))
                nxt.append(len(nxt)+1)
            nxt[-1]=start
        assert len(edges)==4 and all(len(a)==2 for a in edges.values())
        # tr(T...T) contractions, divide once by N for the current trace.
        for mask in range(16):
            link=nxt.copy()
            for k,(a,b) in enumerate(edges.values()):
                if mask>>k&1: link[a],link[b]=link[b],link[a]
            count=0
            for a in range(8):
                if link[a]<0: continue
                count+=1
                while link[a]>=0:
                    b=link[a]
                    link[a]=-1
                    a=b
            m=4-mask.bit_count()
            terms[count-m-1]+=coeff*(-1)**m
    def trace(n):
        return sum(c*Q(n)**k for k,c in terms.items())/(16*2**len(words))
    def basis(n):
        f=Q(n*n-1,2*n)
        d=Q((n*n-1)*(n*n-4),n*n)
        return [f**3/2,f**2*n/2,f*n**2/2,f*f/4,f*n/4,f/8,
                f*d,n*d,d/2,Q((n*n-1)*(n**4-6*n*n+18),96*n**3)]
    result=[Q(0)]*len(BASIS)
    result[9]=Q(box)
    slots=({0:[6,7],1:[8]} if split else {1:[0,1,2],2:[3,4],3:[5]})[sea]
    mat=[]
    for n in range(3,3+len(slots)):
        b=basis(n)
        mat.append([b[j] for j in slots]+[trace(n)-box*b[9]])
    for i,k in enumerate(slots):
        row=mat[i]=[v/mat[i][i] for v in mat[i]]
        for j in range(len(slots)):
            if i!=j:
                mat[j]=[x-mat[j][i]*y for x,y in zip(mat[j],row)]
    for k,row in zip(slots,mat):
        result[k]=row[-1]
    for n in (2,6,7):
        assert trace(n)==sum(c*b for c,b in zip(result,basis(n)))
    return tuple(result)


def expand(words,tri,split):
    if not tri:
        return projected(words,split)
    for i,t in enumerate(tri):
        for j,a in enumerate(t):
            for k,w in enumerate(words):
                if a not in w: continue
                _,b,c=t[j:]+t[:j]
                h=w.index(a)
                # f^{abc}/i against T^a equals T^c T^b - T^b T^c.
                def sub(x,y):
                    new=w[:h]+[x,y]+w[h+1:]
                    return expand(words[:k]+[new]+words[k+1:],tri[:i]+tri[i+1:],split)
                return tuple(x-y for x,y in zip(sub(c,b),sub(b,c)))
    raise ValueError('detached adjoint component')


def color(p):
    loops=p['loops']
    split=p['currents'][1] not in loops[0]
    words,vertices=ports(p['edges'],loops)
    assert p['ports']==vertices
    tri=[]
    quart=[]
    for legs in vertices.values():
        if len(legs)==3:
            tri.append(legs)
        else:
            a,b,c,d=legs
            k=-1-len(quart)
            quart.append([[[a,x,k],[k,y,z]] for x,y,z in ((b,c,d),(c,d,b),(d,b,c))])
    if split and any(sum(v==1 for v in Counter(w).values())<3 for w in words[:2]):
        # A single free adjoint index has zero trace. A two-index singlet
        # tensor is even under reversal but the current is C odd.
        return [['0']*len(BASIS) for _ in product(*quart)]
    result=[expand(words,tri+sum(t,[]),split) for t in product(*quart)]
    for stride in (3**i for i in range(len(quart))):
        for j in range(len(result)):
            if j//stride%3==0:
                assert all(sum(t)==0 for t in zip(*result[j:j+3*stride:stride]))
    return [list(map(str,row)) for row in result]


def build(source):
    # The initial graph import uses the upstream QGRAF parser and the
    # inventory of hard momentum supports. No integral sums are read.
    sys.path.insert(0,str(source/'scripts/lean/n4lo_cf4/reuse'))
    from color_scope import ARCHIVE,OUT,cycles,extract,stream
    import io
    raw=stream(ARCHIVE)
    scope=(OUT/'color_scope.json').read_bytes()
    assert sha256(raw).hexdigest()==RAW and sha256(scope).hexdigest()==SCOPE
    ids={i for group in json.loads(scope)['groups'] if group['sea'] or group['kernel']=='separate currents'
         for i in group['jj']}
    assert len(ids)==7295
    parents={}
    for j,sign,edges,a,b in extract(io.TextIOWrapper(io.BytesIO(raw))):
        if j not in ids: continue
        ids.remove(j)
        loops=cycles(edges,a)
        if b not in loops[0]:
            second,=[t for t in loops if b in t]
            loops.remove(second)
            k=second.index(b)
            loops.insert(1,second[k:]+second[:k])
        p=dict(edges=edges,loops=loops,currents=[a,b],ports=ports(edges,loops)[1],signed_factor=sign)
        p['vectors']=color(p)
        parents[str(j)]=p
    assert not ids
    return dict(archive=RAW,scope=SCOPE,basis=BASIS,parents=parents)


def strip(p):
    first,*rest=p['loops']
    if len(first)<4: return
    a,b,c,d=first[:4]
    if not any(h=='A' and {i,j}=={b,c} for i,j,h in p['edges']): return
    edges=[[i,d if h=='q' and i==a else j,h] for i,j,h in p['edges'] if i not in (b,c)]
    loops=[[a]+first[3:],*rest]
    assert len(edges)==len(p['edges'])-3
    return dict(p,edges=edges,loops=loops,ports=ports(edges,loops)[1])


def inputs(n=4):
    assert __debug__ and n in (2,3,4)
    raw=gzip.decompress(DATA.read_bytes())
    if sha256(raw).hexdigest()!=PIN: raise ValueError('wrong directed flavor input')
    obj=json.loads(raw)
    assert tuple(obj['basis'])==BASIS and obj['archive']==RAW and obj['scope']==SCOPE
    parents=obj['parents']
    for _ in range(n,4):
        parents={j:g for j,p in parents.items() if (g:=strip(p)) is not None}
    assert len(parents)=={2:16,3:311,4:7295}[n]
    return parents


def report(parents):
    counts=Counter()
    div=[1]*len(BASIS)
    for j,p in parents.items():
        for i,c in enumerate(BASIS):
            if any(v[i]!='0' for v in p['vectors']):
                counts[c]+=1
                for v in p['vectors']:
                    div[i]=lcm(div[i],(Q(v[i])*Q(p['signed_factor'])).denominator)
    assert all(DIV[c]%d==0 for c,d in zip(BASIS,div))
    print(len(parents),counts,div)


if __name__=='__main__':
    assert __debug__
    if len(sys.argv)==3:
        data=build(Path(sys.argv[1]).resolve())
        raw=json.dumps(data,sort_keys=True,separators=(',',':')).encode()
        print(sha256(raw).hexdigest())
        Path(sys.argv[2]).write_bytes(gzip.compress(raw,mtime=0))
        report(data['parents'])
    else:
        for n in (2,3,4):
            table=inputs(n)
            if n==4:
                for j,p in table.items():
                    assert color(p)==p['vectors'],j
            report(table)
