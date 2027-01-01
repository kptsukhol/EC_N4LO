"""Map Euclidean massless propagator integrals with a fixed external Q to FORCER."""
from __future__ import annotations
from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from operator import index
import os
import re
import subprocess

FORCER=Path(os.environ.get('DIS_FORCER',Path.home()/'programs/forcer'))
FORM=Path(os.environ.get('DIS_FORM',Path.home()/'programs/form/bin/form'))


def neg(x):
    return tuple(-v for v in x)


def unit(i,n):
    return tuple(int(i==j) for j in range(n))


def canon(v):
    return max(v,neg(v))


def comb(c,rows):
    return tuple(sum(a*b for a,b in zip(c,col)) for col in zip(*rows))


def eliminate(matrix,columns):
    """Integer Gauss-Jordan. Incidence matrices have unit nonzero pivots."""
    A=[list(r) for r in matrix]
    pivots=[]
    for j in columns:
        i=len(pivots)
        k=next((k for k in range(i,len(A)) if abs(A[k][j])==1),None)
        if k is None:
            continue
        A[i],A[k]=A[k],A[i]
        if A[i][j]<0:
            A[i]=list(neg(A[i]))
        for k in range(len(A)):
            if k!=i and A[k][j]:
                A[k]=[x-A[k][j]*y for x,y in zip(A[k],A[i])]
        pivots.append(j)
    return A,pivots


def inverse(A):
    n=len(A)
    B,piv=eliminate([list(row)+list(unit(i,n)) for i,row in enumerate(A)],range(n))
    if len(piv)!=n:
        return None
    return tuple(tuple(row[n:]) for row in B)


def solve(vs):
    """Return the conserved [Q,k1,...] vectors of the notation.h incidence graph."""
    n=1+max(abs(i) for row in vs for i in row if isinstance(i,int))
    rows=[[row.count(i)-row.count(-i) if i else 0 for i in range(n)] for row in vs]
    for j,row in enumerate(vs):
        rows[j][0]=row.count('Q')-row.count('-Q')
    A,piv=eliminate(rows,range(1,n))
    free=[j for j in range(n) if j not in piv]
    assert len(piv)==len(vs)-1
    vals={j:unit(k,len(free)) for k,j in enumerate(free)}
    for i,j in enumerate(piv):
        vals[j]=tuple(-A[i][k] for k in free)
    out=tuple(vals[i] for i in range(n))
    assert all(not any(comb(row,out)) for row in rows)
    return free,out


def code(v):
    return sum((x&1)<<i for i,x in enumerate(v))


@lru_cache(None)
def colors(n,rows):
    # Color line v by the sizes of all mod-2 cuts meeting v, distinguished by Q.
    # An inexpensive filter only. Every signed integer relation is checked afterwards.
    labels={v:[] for v in rows}
    for a in range(1,1<<n):
        hit=[v for v in rows if (v&a).bit_count()&1]
        for v in hit:
            labels[v].append(2*len(hit)+(a&1))
    labels={v:tuple(sorted(row)) for v,row in labels.items()}
    return tuple(sorted(labels.values())),labels


def classify(n,rows):
    return colors(n,frozenset(map(code,rows)))


@lru_cache(None)
def templates():
    families=defaultdict(list)
    for part in (FORCER/'forcer/notation.h').read_text().split('+'):
        if re.search(r'\*ex\(.*p',part):
            continue
        vx=re.findall(r'vx\((.*?)\)',part)
        vs=[tuple(int(x.replace('p','')) if 'p' in x else x for x in v.split(',')) for v in vx]
        free,out=solve(vs)
        topo,=re.findall(r'TOPO\((.*?)\)',part)
        graph='*'.join(f'vx({v})' for v in vx)
        rows={canon(v) for v in out}
        sig,labels=classify(len(free),rows)
        families[sig].append((free,out,topo,graph,labels))
    for family in families.values():
        family.sort(key=lambda t:len(t[1]))
    return families


def match(free,out,inputs,labels,target):
    """Try images of the reference loop basis, testing each edge as soon as determined."""
    n=len(free)
    bystep=[[] for _ in free]
    for v in set(map(canon,out)):
        bystep[max(i for i,x in enumerate(v) if x)].append(v)
    signed={v for x in inputs for v in (x,neg(x))}
    def step(basis,rest):
        i=len(basis)
        if i==n:
            B=inverse(basis)
            if B is not None:
                return basis,B
            return None
        for x in sorted(rest):
            if target[code(x)]!=labels[1<<i]:
                continue
            for v in (x,neg(x)):
                new=basis+(v,)
                if all(comb(row,new) in signed for row in bystep[i]):
                    found=step(new,rest-{x})
                    if found is not None:
                        return found
        return None
    Q=unit(0,n)
    return step((Q,),inputs-{Q})


def lin(items):
    return ''.join(f'{a:+}*{v}' if abs(a)!=1 else ('+' if a>0 else '-')+v
                   for a,v in items if a).lstrip('+') or '0'


def pn(i):
    return f'p{i}' if i else 'Q'


DOT=re.compile(r'\b(Q|k[1-4])\s*\.\s*(Q|k[1-4])\b')


@dataclass(frozen=True)
class Route:
    topology: str
    vx: str
    p: tuple
    basis: tuple
    coeffs: tuple

    @property
    def loops(self):
        return tuple(lin(zip(row,self.basis)) for row in self.coeffs[1:])

    def denominators(self,powers=None):
        if powers is None:
            powers=[1]*len(self.p)
        if len(powers)!=len(self.p):
            raise ValueError('need one power for each input propagator')
        count=Counter()
        for p,a in zip(self.p,powers):
            count[p.lstrip('-')]+=index(a)
        return '*'.join(f'({p}.{p})^({-a})' for p,a in sorted(count.items()) if a and p!='Q') or '1'

    @property
    def den(self):
        return self.denominators()

    @lru_cache(None)
    def dot(self,x,y):
        def coeff(k):
            return self.coeffs[0 if k=='Q' else int(k[1:])]
        terms=Counter()
        for i,a in zip(self.basis,coeff(x)):
            for j,b in zip(self.basis,coeff(y)):
                terms['1' if i==j=='Q' else '.'.join(sorted((i,j)))]+=a*b
        return '('+lin((a,v) for v,a in sorted(terms.items()))+')'

    def trace(self,expr,nphotons):
        """Map forward.numerator's v_i and z_i = 1/v_i²; append the trailing photon denominators."""
        if not 0<=nphotons<=len(self.p):
            raise ValueError(nphotons)
        n=len(self.p)-nphotons
        vectors={'Q':'Q',**{f'v{i}':p for i,p in enumerate(self.p[:n],1)}}
        table={}
        for x,u in vectors.items():
            p=u.lstrip('-')
            if x!='Q':
                table['z'+x[1:]]='1' if p=='Q' else f'(({p}.{p})^(-1))'
            for y,v in vectors.items():
                q=v.lstrip('-')
                sign='-' if u.startswith('-')!=v.startswith('-') else ''
                dot='1' if p==q=='Q' else f'{p}.{q}'
                table[f'{x}.{y}']=f'({sign}{dot})'
        num=re.sub(r'\b(?:(?:Q|v\d+)\.(?:Q|v\d+)|z\d+)\b',lambda m:table[m[0]],expr)
        return f'({num})*{self.denominators([0]*n+[1]*nphotons)}*{self.vx}'

    def term(self,numerator='1',powers=None):
        expr=DOT.sub(lambda m:self.dot(*m.groups()),str(numerator))
        return f'({expr})*{self.denominators(powers)}*{self.vx}'


@lru_cache(None)
def _route(vectors):
    n=len(vectors[0])
    if not 2<=n<=5 or any(len(v)!=n or not any(v) for v in vectors):
        raise ValueError('need nonzero momenta in a common basis [Q,k1,...,kL], 1<=L<=4')
    Q=unit(0,n)
    inputs=frozenset([Q,*map(canon,vectors)])
    sig,target=classify(n,inputs)
    for free,out,topo,graph,labels in templates()[sig]:
        found=match(free,out,inputs,labels,target)
        if found is None:
            continue
        basis,B=found
        names={}
        for i,row in enumerate(out):
            v=comb(row,basis)
            names.setdefault(v,pn(i))
            names.setdefault(neg(v),'-'+pn(i))
        assert set(names)==(set(inputs)|set(map(neg,inputs)))
        assert all(comb(row,basis)==unit(i,n) for i,row in enumerate(B))
        # Prefer direct p_i aliases for k_i where possible to avoid Taylor expansion blow-up.
        forms=tuple(unit(i,n) for i in range(n))
        if all(e in names for e in forms):
            ps=tuple(names[e].lstrip('-') for e in forms)
            B=tuple(neg(e) if names[e].startswith('-') else e for e in forms)
        else:
            ps=tuple(map(pn,free))
        return Route(topo,graph,tuple(names[v] for v in vectors),ps,B)
    raise ValueError(f'no FORCER graph for {vectors}')


def route(vectors):
    return _route(tuple(tuple(map(index,v)) for v in vectors))


def run(work,expressions,*,scheme='msbar',depth=4):
    """Reduce FORM expressions, returning Laurent series through ep^(depth-L)."""
    work=Path(work)
    work.mkdir(parents=True,exist_ok=True)
    if scheme not in ('msbar','gscheme') or depth not in range(10):
        raise ValueError('unsupported FORCER option')
    opts=f'{scheme}expand={depth},polyratfunexpand=off'+(',keepzeta2' if scheme=='msbar' else '')
    lines=['#-','Off Statistics;','#include forcer.h','S d,lab;']
    output=[]
    for i,(name,expr) in enumerate(expressions.items()):
        lines.append(f'L DIS{i} = {expr};')
        output.append(f'#write <answer.txt> "%E;",DIS{i}')
    lines.extend(['id d=4-2*ep;','id Q.Q=1;','.sort',f'#call Forcer({opts})','.sort',*output,'.end'])
    (work/'reduce.frm').write_text('\n'.join(lines)+'\n')
    (work/'answer.txt').unlink(missing_ok=True)
    with (work/'reduce.log').open('w') as log:
        ret=subprocess.run([FORM,'-p',FORCER,'-t','.', 'reduce.frm'],cwd=work,stdout=log,stderr=subprocess.STDOUT)
    if ret.returncode or 'WARNING:' in (work/'reduce.log').read_text():
        raise RuntimeError(f'FORCER failed, see {work}/reduce.log')
    vals=re.sub(r'[\s\\]+','',(work/'answer.txt').read_text()).split(';')
    if vals[-1] or len(vals)!=len(expressions)+1 or any(not re.fullmatch(r'(?:[0-9+*/^()-]|ep|lab|z)+',v) for v in vals[:-1]):
        raise RuntimeError(f'incomplete reduction, see {work}/answer.txt')
    return dict(zip(expressions,vals[:-1]))
