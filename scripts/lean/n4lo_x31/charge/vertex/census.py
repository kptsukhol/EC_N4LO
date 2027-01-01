"""Independent count from pairing QCD vertices at fixed coupling power six."""
from itertools import product,combinations_with_replacement,permutations
from collections import Counter

def gluons(deg):
    rem=next((i for i,q in enumerate(deg) if q),None)
    if rem is None:
        yield ()
        return
    a=rem
    for dest in combinations_with_replacement([i for i in range(a+1,len(deg)) if deg[i]],deg[a]):
        new=deg.copy()
        new[a]=0
        for b in dest:new[b]-=1
        if min(new)<0:continue
        for rest in gluons(new):yield tuple((a,b) for b in dest)+rest
def cycles(nodes,one=False):
    for dest in permutations(nodes):
        if any(a==b for a,b in zip(nodes,dest)):continue
        edges=dict(zip(nodes,dest))
        if nodes and one:
            a=nodes[0]
            for t in range(len(nodes)):
                a=edges[a]
                if a==nodes[0]:break
            if t+1!=len(nodes):continue
        yield tuple(edges.items())
def components(n,edges):
    sets=list(range(n))
    for a,b in edges:
        p,q=sets[a],sets[b]
        if p!=q:sets=[p if s==q else s for s in sets]
    return sets
def classify(m,ns):
    # Cubic gluon, quartic gluon, ghost, quark vertices.
    groups=[]
    n=m
    for s in ns:
        groups.append(list(range(n,n+s)))
        n+=s
    deg=[1]*m+sum(([r]*s for r,s in zip((3,4,1,1),ns)),[])
    transforms=[list(range(m))+sum((list(t) for t in ts),[])
                for ts in product(*(permutations(x) for x in groups))]
    reps={}
    for ghost,fermion,gl in product(cycles(groups[2]),cycles(groups[3],True),gluons(deg)):
        edges=gl+ghost+fermion
        comp=components(n,edges)
        if any(comp[:m].count(c)<2 for c in set(comp)):continue
        # A vacuum subgraph meeting the rest at a single vertex is scaleless.
        def tadpole():
            for u in range(m,n):
                s=components(n,[(a,b) for a,b in edges if u not in (a,b)])
                if set(s)-set(s[:m])-{s[u]}:return True
            return False
        if tadpole():continue
        def key(t):
            return (tuple(sorted(tuple(sorted((t[i],t[j]))) for i,j in gl)),
                    tuple(sorted((t[i],t[j]) for i,j in ghost+fermion)))
        code=min(map(key,transforms))
        reps[code]=comp
    for graph,comp in reps.items():
        if any(not set(comp[:j])&set(comp[j:m]) for j in range(1,m)):continue
        kind='multi' if len(set(comp))>1 else 'single'
        if m==2:
            kind='serial' if any(components(n,graph[0][:i]+graph[0][i+1:]+graph[1])[0]!=
                                     components(n,graph[0][:i]+graph[0][i+1:]+graph[1])[1]
                                     for i,(a,b) in enumerate(graph[0]) if min(a,b)>=m) else 'proper'
        if m==4 and ns==(2,0,0,0) and kind=='single':
            # Color of the crossing f_acx f_bdx tr(a b c d) vanishes.
            if dict(graph[0])[0]==dict(graph[0])[2]:kind='color zero'
        yield kind
def counts():
    out={}
    for m in range(2,7):
        for c,q,h,f in product(range(5),range(3),range(5),range(5)):
            if 6!=m+c+2*q+h+f or h==1 or f==1:continue
            for kind,n in Counter(classify(m,(c,q,h,f))).items():
                out[m,(c,q,h,f),kind]=n*(m-1)
    return out
if __name__=='__main__':
    for key,v in counts().items():print(*key,v)

def compare(base,proper,pure,corrections,chord,cubic,glue):
    """Translate row multiplicities and polarization species into topology counts."""
    observed=Counter()
    def put(m,kind,vertices,n):observed[m,vertices,kind]+=n
    assert len(base)==21 and len(proper)==2 and len(pure)==2
    assert set(proper)==set(pure)=={'v022','v023'}
    for key,(name,row) in base.items():
        if key=='v001':
            assert key in corrections
            # Two orders for each distinct pair of polarizations.
            for v,n in [((2,0,0,2),2),((0,0,2,2),2),((4,0,0,0),1),((2,0,2,0),2),((0,0,4,0),1)]:
                put(2,'serial',v,n)
        elif name.startswith('exchange_'):
            assert key in corrections
            for v in [(0,0,0,2),(2,0,0,0),(0,0,2,0)]:put(4,'multi',v,1)
        elif name.startswith('cubic_'):
            assert key in corrections
            for v in [(1,0,0,2),(3,0,0,0),(1,0,2,0)]:put(3,'single',v,1)
        else:
            assert name.startswith('triangle_') and key not in corrections
            put(3,'single',(0,0,0,3),2)
    from pure import kernels
    for label,verts,cycle,_,_ in kernels():
        q=sum(len(legs)==4 for legs,_ in verts)
        put(2,'proper',(len(verts)-q-len(cycle),q,len(cycle),0),1)
    # The fermion self-energy has two placements, the vacuum triangle
    # against a cubic has two external leg choices.
    put(2,'proper',(0,0,0,4),3)
    put(2,'proper',(1,0,0,3),2)
    put(2,'proper',(2,0,0,2),1)
    for name,row in chord.values():put(6,'multi',(0,0,0,0),int(row['colors']['FFF']))
    for name,row in cubic.values():put(5,'multi',(1,0,0,0),2*int(row['colors']['FFA']))
    for name,row in glue.values():
        if name.startswith('vtriangle'):
            put(3,'single',(3,0,0,0),1)
            put(3,'single',(0,0,3,0),2)
        elif name.startswith('quartic'):put(3,'single',(1,1,0,0),1)
        elif name.startswith('fourQ'):put(4,'single',(0,1,0,0),1)
        else:put(4,'single',(2,0,0,0),1)
    expected=counts()
    assert expected.pop((4,(2,0,0,0),'color zero'))==3
    assert observed==expected,(observed-Counter(expected),Counter(expected)-observed)
    print('Connected topology census',sum(observed.values()),'graphs, all',len(observed),'classes present',flush=True)
