"""Compare gluon contractions through the common Clifford and ISP map."""
from collections import defaultdict
from itertools import product
from math import prod
import io
import subprocess
import sys

import gauge
import gauge_words
from forcer.backend import route
from interaction import inputs, selected

CACHE = gauge.DIS.parents[3]/'local/cache/n4lo_x40/dis'


def convert(row):
    """Re-express the legacy kinematics with inward ports and a directed ghost cycle."""
    cut,lines = row['cut'],row['hard']
    m = 2+2*len(row['chords'])+len(row['arms'])
    n = len(lines[0])-1
    ids = []
    for name in route(lines[:cut]+lines[cut+1:]).p:
        tag = name.lstrip('-')
        ids.append((1 if tag=='Q' else 1+int(tag[1:]))*(-1 if name[0]=='-' else 1))
    ids.insert(cut,0)
    shifts = list(row['shifts'])
    attach = [0]*m
    for k,(a,b) in enumerate(row['chords'],m+1):
        attach[a]=attach[b]=k
    u = m+len(row['chords'])+1
    for k,i in enumerate(row['arms'],u):
        attach[i]=k
    if row['kind']=='cubic':
        vertices=['G',u,u+1,u+2]
    elif row['kind']=='ghost':
        # h is outgoing on the left in gauge_words, incoming for the ghost arrow.
        ids[-1]*=-1
        shifts[-1]*=-1
        if cut==len(ids)-1:
            shifts=[-s for s in shifts]
        vertices=['C',u+3,-(u+2),u,'C',u+2,-(u+3),u+1]
    else:
        vertices=['G',u,-(u+2),-(u+3),'G',u+1,u+2,u+3]
    result=[n,m,row['j'],len(lines),cut,len(vertices)//4]
    result.extend(i for pair in zip(ids,shifts,strict=True) for i in pair)
    return ' '.join(map(str,[*result,*attach,*vertices,row['factor2']]))+'\n'


def four_vertex(line):
    """Expand the three slots directly on an open quark line, through first order."""
    tokens = iter(line.split())
    n,m,j,L,cut,nv = (int(next(tokens)) for _ in range(6))
    edges = [(int(next(tokens)),int(next(tokens))) for _ in range(L)]
    arms = [int(next(tokens)) for _ in range(m)]
    assert cut<m and all(h==int(i<m) for i,(_,h) in enumerate(edges))
    alts=[]
    for _ in range(nv):
        assert next(tokens)=='F'
        a,b,c,d = (abs(int(next(tokens))) for _ in range(4))
        alts.append([(a,b,c,d),(a,c,d,b),(a,d,b,c)])
    den = sorted(abs(i)-1 for i,_ in edges if i)
    slash = [abs(i)-1 if i else gauge_words.P for i,_ in edges[:m]]
    sign = [-1 if i<0 else 1 for i,_ in edges[:m]]
    for weight,terms in zip(map(int,tokens),product(*alts),strict=True):
        if not weight:continue
        for flips in product([0,1],repeat=nv):
            # g_ac g_bd - g_ad g_bc for each ordered f_abx f_xcd.
            labels = {k:k for k in range(m+1,L+1)}
            for flip,(a,b,c,d) in zip(flips,terms,strict=True):
                if flip:c,d=d,c
                for u,v in ((a,c),(b,d)):
                    labels={k:labels[u] if x==labels[v] else x for k,x in labels.items()}
            groups={x:16+i for i,x in enumerate(sorted(set(labels.values())))}
            gam=[groups[labels[e]] if e else (gauge_words.NU if k==j else gauge_words.MU)
                 for k,e in enumerate(arms)]
            word=[x for pair in zip(gam,slash,strict=True) for x in pair]
            for dummy in sorted(set(groups.values())-set(gam)):
                word.extend([dummy,dummy])
            fac = 4*weight*prod(sign)*(-1)**sum(flips)
            for i,k in enumerate(slash):
                if i==cut:continue
                num=word.copy()
                num[2*i+1]=gauge_words.P
                yield from gauge_words._project(num,[],den,fac*sign[i],n)
                yield from gauge_words._project(word,[k,gauge_words.P],den+[k],-2*fac*sign[i],n)


def compare(top,source,expected):
    mapping=CACHE/'forcer/maps'/top
    def poly(buf):
        raw=subprocess.run([CACHE/'trace',mapping.with_suffix('.txt'),mapping.with_suffix('.masks')],
                           input=buf,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True)
        return sorted(raw.stdout.splitlines())
    old=poly(expected.getvalue().encode())
    new=poly(subprocess.check_output([sys.argv[1]],input=source.encode()))
    assert old and old==new,top
    print(top,len(old),'coefficients OK')


def canonical(terms):
    """Compare quartics before scalarization, up to dummy names and denominator order."""
    out=defaultdict(lambda:[0,0])
    for lab,c,e,nd,*word in terms:
        names={}
        start=nd+1+2*word[nd]
        assert len(word)==start+1+word[start]
        dots=tuple(sorted(tuple(sorted(word[t:t+2])) for t in range(nd+1,start,2)))
        trace=tuple(x if x<16 else names.setdefault(x,len(names)+16) for x in word[start+1:])
        coeff=out[lab,tuple(sorted(word[:nd])),dots,trace]
        coeff[0]+=c
        coeff[1]+=e
    return {k:v for k,v in out.items() if any(v)}


if __name__=='__main__':
    assert __debug__ and len(sys.argv)==2
    for n,target in product([3,4],'qg'):
        by=defaultdict(list)
        seen=set()
        for row in gauge.records(n,target):
            kind=row['kind'],row['external_ghost']
            if n==4 and kind in seen:continue
            seen.add(kind)
            by[row['top']].append(row)
        for top,rows in by.items():
            old=io.StringIO()
            gauge_words.source(rows,old)
            compare(top,''.join(map(convert,rows)),old)
    seen=set()
    for top,group in inputs()['4q'].items():
        for _,line in selected(group,'FAAA'):
            types=''.join(v for v in line.split() if v.isalpha())
            if types in ('F','FF','FFF') and types not in seen:
                seen.add(types)
                old=canonical(four_vertex(line))
                raw=subprocess.check_output([sys.argv[1]],input=line.encode())
                new=canonical(map(int,r.split()) for r in raw.splitlines())
                assert old and old==new,(top,types)
                print(top,types,len(old),'words OK')
    assert seen=={'F','FF','FFF'}
