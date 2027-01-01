"""Translate the forward Taylor terms and spin projectors into Clifford words."""
from collections import defaultdict
from math import prod
from forward import diagrams,terms_of_shift
from forcer.backend import route


def labels(n):
    # (+ constant, +d, lab, mu, nu, al, be), with Q slot 0.
    yield 1,0,0,21,22,21,22
    yield 1,0,0,21,22,22,21
    yield 1,0,0,21,21,22,22
    yield -2,-1,0,21,21,0,0
    if n<4:
        yield -1,0,1,21,21,22,22
        yield 0,1,1,21,21,0,0


def words(rows,key,weights=None):
    n,closed=int(key[0]),key[1]=='g'
    for j,seq,edges,photons in rows:
        vectors=list(dict.fromkeys(edges))+photons
        r=route(vectors)
        ids={v:i for i,v in enumerate(dict.fromkeys(edges),1)}
        m={i:(0 if t.strip('-')=='Q' else int(t.lstrip('-p'))) for i,t in enumerate(r.p,1)}
        sign={i:-1 if t.startswith('-') else 1 for i,t in enumerate(r.p,1)}
        ph=[m[len(ids)+i+1] for i in range(len(photons))]
        for placement,(spin,shift) in enumerate(diagrams(seq,edges,closed)):
            factor=1 if weights is None else weights[j][placement]
            if not factor:
                continue
            for word,powers,fac in terms_of_shift(spin,shift,ids,closed):
                num=4*factor*(-2)**len(fac)*prod(sign[ids[t]] for t in word if isinstance(t,tuple))*prod(sign[i] for i,_ in fac)
                dens=sorted(ph+[m[i] for i in powers.elements()])
                for c,e,a,mu,nu,al,be in labels(n):
                    lab={'mu':mu,'nu':nu,'al':al,'be':be,'ext':20,'b1':16,'b2':17,'b3':18,'b4':19}
                    trace=[m[ids[t]] if isinstance(t,tuple) else lab[t] for t in word]
                    dots=[]
                    for i,index in fac:
                        x=lab[index]
                        if x in trace and x>=16:
                            trace[trace.index(x)]=m[i]
                        elif x>=16:
                            if index=='al':
                                assert fac[1][1]=='be' and be==x
                                dots.extend([m[i],m[fac[1][0]]])
                        else:
                            dots.extend([m[i],x])
                    yield (a,num*c,num*e,len(dens),*dens,len(dots)//2,*dots,len(trace),*trace)


def source(rows,key,file,weights=None):
    counts=defaultdict(lambda:[0,0])
    for a,c,e,*w in words(rows,key,weights):
        counts[(a,*w)][0]+=c
        counts[(a,*w)][1]+=e
    for (a,*w),v in counts.items():
        if any(v):
            print(a,*v,*w,file=file)


def sectors(topology,mapping):
    """A disconnected component of the active denominator span is scaleless."""
    from forcer.backend import templates,eliminate
    out,={o for family in templates().values() for free,o,name,vx,_ in family if vx==topology}
    idx={}
    for row in mapping.read_text().splitlines():
        i,j,*coeff=map(int,row.split())
        if i==j:
            k=coeff.index(2)
            assert k==0 or idx.setdefault(k,out[i])==out[i]
    assert sorted(idx)==list(range(1,len(idx)+1))
    n=len(out[0])
    for mask in range(1<<len(idx)):
        vec=[out[0]]+[v for k,v in idx.items() if mask>>(k-1)&1]
        # Row-reduce transposed vectors. Each nonbasis vector connects the
        # fundamental circuit consisting of it and all its nonzero coordinates.
        coords,piv=eliminate(zip(*vec),range(len(vec)))
        if len(piv)<n:
            assert not any(any(v) for v in coords[len(piv):])
            continue
        reachable={0}
        support=[{i for i,a in enumerate(v) if a} for v in zip(*coords)]
        for _ in range(n):
            for edge in support:
                if reachable & edge:
                    reachable.update(edge)
        if len(reachable)==n:
            yield mask


def generate(rows,key,topo,path):
    from pathlib import Path
    import subprocess
    root=path.parents[2]
    table=root/'forcer/maps'/topo
    with (path/'words').open('w') as stream:
        source(rows,key,stream)
    with (path/'words').open() as stream,(path/'poly').open('w') as out,(path/'times').open('w') as log:
        subprocess.run([root/'trace',table.with_suffix('.txt'),table.with_suffix('.masks')],
                       stdin=stream,stdout=out,stderr=log,check=True)
    return path/'poly'
