"""Reduce redundant fixed-x dots after integration with dx/x."""
from itertools import combinations
from pathlib import Path
import sys

from flint import fmpq_poly

from batch import execute
from cut_kira import write
from sectors import Sectors, X
from weight import read
from .collect import add, identify, parse_head, rules

# Squared momenta of row 401 in the (p1,p2,p3,p4,k) basis.
DS=((-1,-1,-1,-1,1),(-1,-1,-1,0,1),(-1,-1,0,0,1),X,(0,0,0,0,1),(1,1,0,1,0))


def project(path,cpu):
    _,(extra,_)=Sectors(4).basis(DS)
    sources=[]
    prefer=[]
    for size in (6,5):
        for slots in combinations(range(6),size):
            if DS.index(X) not in slots: continue
            for dot in [-1,*slots]:
                if dot==DS.index(X): continue
                powers=[int(i in slots)+int(i==dot) for i in range(6)]
                nu=(1,)*4+tuple(powers)+(0,)*4
                key,_=identify(4,DS+extra,nu)
                if not key.startswith('tag'): continue
                if key in ('tag[401]','tag[402]','tag[101]','tag[102]'):
                    prefer.append('ps['+','.join(map(str,nu))+']')
                sources.append(dict(den=list(map(list,DS)),pow=powers,extra=list(map(list,extra)),
                                    terms=[([0]*4,{'0':'1'})]))
    assert len(sources)==16 and len(prefer)==4
    write(path,4,sources[0],[(1,2),(2,1)],8,sources[1:])
    (path/'prefer').write_text('\n'.join(prefer)+'\n')
    cfg=path/'jobs.yaml'
    cfg.write_text(cfg.read_text().replace('      select_integrals:',
                    '      preferred_masters: "prefer"\n      select_integrals:'))
    execute(path,[401],cpu)


def relations(path):
    if not read(path/'status.json')['exported']:
        raise ValueError('Incomplete dotted sector')
    _,(extra,_)=Sectors(4).basis(DS)
    source=read(path/'group.json')['source']
    assert tuple(map(tuple,source['den']+source['extra']))==DS+extra
    targets=list(map(parse_head,(path/'targets').read_text().splitlines()))
    rows={}
    for key,terms in rules(path,targets).items():
        name,sgn=identify(4,DS+extra,key)
        row=rows[name]={}
        for nu,(a,b) in terms.items():
            rhs,sign=identify(4,DS+extra,nu)
            add(row,rhs,sgn*sign*a,b)
    # Express the s13 numerator in the lower triangle via the tagged dot 104.
    pivot=rows['tag[104]']
    numerator,=[key for key in pivot if key.startswith('native')]
    p,q=pivot.pop(numerator)
    add(pivot,'tag[104]',fmpq_poly(-1),fmpq_poly(1))
    result={}
    for i in (403,405,420):
        label=f'tag[{i}]'
        row=rows[label]
        a,b=row.pop(numerator)
        for name,(r,t) in pivot.items():
            add(row,name,-a*q*r,b*p*t)
        assert not any(key.startswith('native') for key in row)
        result[label]=row
    return result


def substitute(weights,path):
    result=weights.copy()
    for label,row in relations(path).items():
        if label not in result: continue
        a,b=result.pop(label)
        for key,(p,q) in row.items():
            add(result,key,a*p,b*q)
    return result


if __name__=='__main__':
    path=Path(sys.argv[1])
    if not path.exists():
        project(path,int(sys.argv[2]))
    print({k:len(v) for k,v in relations(path).items()})
