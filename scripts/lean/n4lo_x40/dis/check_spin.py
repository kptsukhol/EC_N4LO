"""Check the unpinched longitudinal numerator against a direct FORM trace."""
from io import StringIO
import json
from math import prod
from pathlib import Path
import random
import re
import subprocess
import sys
from compact import source
from forcer.backend import route
from forward import base

P=2**61-1


def check(root,key):
    n,t=int(key[0]),key[1]
    j,seq,edges,photons=row=next(base(n,t))
    ref,=json.loads((root/('test'+key)/'source.json').read_text()).values()
    vec=list(dict.fromkeys(edges))+photons
    assert list(map(tuple,ref['vectors']))==vec
    r=route(vec)
    table=root/'forcer/maps'/r.topology
    rng=random.Random(1771+j)
    isp=[1]+[rng.randrange(1,P) for _ in range(14)]
    ep=rng.randrange(1,P)
    gram={}
    for line in table.with_suffix('.txt').read_text().splitlines():
        i,k,*coeff=map(int,line.split())
        gram[i,k]=gram[k,i]=sum(x*y for x,y in zip(coeff,isp,strict=True))*pow(2,-1,P)%P
    def dot(x,y):
        i,k=(0 if u.lstrip('-')=='Q' else int(u.lstrip('-p')) for u in (x,y))
        return (-1 if x.startswith('-')!=y.startswith('-') else 1)*gram[i,k]%P
    names={'Q':'Q',**{f'v{i}':p for i,p in enumerate(r.p,1)}}
    values={f'{a}.{b}':dot(x,y) for a,x in names.items() for b,y in names.items()}
    values.update({'z'+str(i):pow(dot(p,p),-1,P) for i,p in enumerate(r.p,1)})
    values['d']=(4-2*ep)%P
    powers={k+('^'+str(i) if i!=1 else ''):pow(v,i,P) for k,v in values.items() for i in range(1,10)}
    direct=0
    for term in ref['trace'].replace('-','+-').split('+'):
        if not term or 'lab' in term:
            continue
        coeff,*factors=term.split('*')
        direct+=int(coeff)*prod(powers[v] for v in factors)
    direct=direct*prod(pow(dot(p,p),-1,P) for p in r.p[len(set(edges)):])%P

    # Keep even the terms destined to integrate to scaleless tadpoles.
    inp=StringIO()
    source([row],key,inp)
    work=root/('test'+key)
    mask=work/'all'
    mask.write_text('1'*len(table.with_suffix('.masks').read_text().strip())+'\n')
    with (work/'raw').open('w') as f:
        subprocess.run([root/'trace',table.with_suffix('.txt'),mask],input=inp.getvalue(),
                       stdout=f,check=True,text=True)
    powers={f'i{i}^{p}':pow(v,p,P) for i,v in enumerate(isp) for p in range(-8,8)}
    total=0
    with (work/'raw').open() as f:
        for line in f:
            if '*lab' in line:
                continue
            a,b=line.strip().removeprefix('+rat(').split(',128)')
            v=sum(int(c)*pow(ep,int(k or 0),P) for c,k in re.findall(r'([+-]\d+)(?:\*ep\^(\d+))?',a))
            total+=v*prod(powers[x] for x in b.split('*')[1:])
    fast=total*pow(128,-1,P)%P
    assert fast==direct,(j,fast,direct)
    return dict(graph=j,topology=r.topology,prime=P,ep=ep,isp=isp[1:],value=fast)


if __name__=='__main__':
    assert __debug__
    print(json.dumps({k:check(Path(sys.argv[1]),k) for k in sys.argv[2:]},indent=1))
