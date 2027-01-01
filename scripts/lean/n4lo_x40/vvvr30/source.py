"""Open-line abelian three-loop/tree source for the three-particle detector."""
from collections import Counter
from itertools import permutations
from pathlib import Path
import re, shutil

P = ('p1','p2','p3','k','l','m')
G = dict(G='mu', A='nu', B='rho', C='sigma')
Q = (1,1,1,0,0,0)
EXTERNAL = ((1,0,0,0,0,0),(0,-1,0,0,0,0))
LOOPS = tuple(tuple(int(i==j) for j in range(6)) for i in range(3,6))
JOBS = [(t,i) for t in ('GJ','JG') for i in (1,2,3)]
NUM = re.compile(r'(?:[0-9*^+\-/dxyz]|h[123]|[abc][123])+')
FORM = shutil.which('form') or str(Path.home()/'programs/form/bin/form')


def route(word):
    v = list(EXTERNAL[0])
    props = []
    for j,w in enumerate(word):
        if w == 'J':
            v = [a-b for a,b in zip(v,Q)]
        else:
            i = 'GABC'.index(w)+2
            v[i] = v[i]+1 if w=='G' else 1-v[i]
        if j < len(word)-1:
            props.append(tuple(v))
    assert tuple(v)==EXTERNAL[1]
    return props


def words():
    for word in sorted(set(map(''.join,permutations('AABBCCGJ')))):
        if word.index('A') < word.index('B') < word.index('C'):
            yield word


def vector(v):
    return ''.join('+'+p if n==1 else '-'+p if n==-1 else '' for p,n in zip(P,v)).lstrip('+')


def chain(s,tag,i):
    result = []
    for w in s:
        result.extend([G.get(w,'p'+str(tag)), 't'+str(i)])
        i += 1
    return result[:-1]


def deck(word):
    lines = ['Off Statistics;', 'Symbols d,x,y,z,h1,h2,h3,h12,h13,h23,a1,a2,a3,b1,b2,b3,c1,c2,c3;',
             'Dimension d;', 'Indices mu,nu,rho,sigma;', 'Vectors '+','.join(P)+',t1,...,t8;']
    for i,(tree,tag) in enumerate(JOBS):
        seq = ['p1',*chain(word,tag,1),'p2',*reversed(chain(tree,tag,8))]
        lines.append(f'L F{i}=-g_(1,'+','.join(seq)+');')
    for i,(tree,tag) in enumerate(JOBS):
        lines.extend([f'if (expression(F{i}));',f' id t8={vector(route(tree)[0])};','endif;'])
    kin=[]
    kin.extend(['id p1.p1=0; id p2.p2=0; id p3.p3=0;',
                  'id p1.p2=x/2; id p1.p3=y/2; id p2.p3=z/2;'])
    for i,p in enumerate(P[3:],1):
        kin.append(f'id {p}.{p}=h{i};')
        for j,q in enumerate(P[:3],1):
            kin.append(f'id {q}.{p}={"abc"[j-1]}{i}/2;')
        for j,q in enumerate(P[3:i+2],1):
            kin.append(f'id {q}.{p}=h{j}{i}/2;')
    lines.extend(['.sort','tracen,1;',*kin,'.sort'])
    for i,v in reversed(list(enumerate(route(word),1))):
        lines.extend([f'id t{i}={vector(v)};',*kin,'.sort'])
    lines.extend(['.sort','Format 255;'])
    for i in range(len(JOBS)):
        lines.append(f'#write <out{i}> "%E",F{i}')
    return '\n'.join(lines+['.end',''])
