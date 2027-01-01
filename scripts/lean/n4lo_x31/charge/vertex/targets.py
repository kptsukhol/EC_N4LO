"""Feynman-gauge positive-square massless three-loop VA vertex source."""
from itertools import product,permutations
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
import os,sys,re,json,subprocess,shutil,tempfile
import sympy as sy
d=sy.Symbol('d')
e=(4-d)/2
P=('p1','p2','k','l','m')
p,b,k,l,m=tuple(tuple(int(i==j) for i in range(5)) for j in range(5))
def add(*v):return tuple(map(sum,zip(*v)))
def neg(v):return tuple(-i for i in v)
def sub(x,y):return add(x,neg(y))
def vec(v):return ''.join(f'{i:+}*{a}' for i,a in zip(v,P) if i).lstrip('+')
def fmt(x):return str(sy.factor(x)).replace('**','^').replace(' ','')
q=add(p,b)
J=neg(q)
axes=[(i,j) for j in range(2,5) for i in range(j+1)]
def inv(v):return [v[i]*v[j] for i,j in axes]
def basis(props):
    ds=list(dict.fromkeys(props))
    base=[props.count(v) for v in ds]
    a=[inv(v) for v in ds]
    assert sy.Matrix(a).rank()==len(ds)
    for i,j in axes:
        u=tuple(int(t==i or t==j) for t in range(5))
        if sy.Matrix(a+[inv(u)]).rank()>len(ds):
            ds.append(u);a.append(inv(u));base.append(0)
    assert len(ds)==12 and abs(sy.Matrix(a).det())==1
    return ds,base
def serial():
    # The projected bubble carries transverse k k / k^2. Both adjacent
    # quark denominators then cancel, leaving a scaleless integral.
    props=[k,add(k,p),sub(k,b),l,sub(l,k),m,sub(m,k)]
    ds,base=basis(props)
    bg=(3*d-2)/(2*(d-1))
    bf=-2*(d-2)/(d-1)
    row=dict(den=ds,base=base,colors={'FAf':fmt(2*bg*bf)})
    for key,num in [('V',[-2,(d*d-10*d+16)/(d-2),-2]),
                    ('D',[-2,(d*d-14*d+32)/(d-2),(2*d*d-18*d+36)/(d-2)])]:
        row[key]={','.join(map(str,[base[0]-j]+base[1:])):fmt(t) for j,t in enumerate(num)}
    return ['serial_fg_gf',row]
if __name__=='__main__':
    Path('sample.json').write_text(json.dumps({'v001':serial()},indent=1)+'\n')
