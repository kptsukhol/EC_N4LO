"""Use the NNLO Euler sum solver on both cuts, with weight five included."""
from rv import tmp, s, h
import json
from collections import defaultdict
from functools import lru_cache
from itertools import product
import eulersums as eu

def solve(n):
    # Rational RREF with one RHS per known constant monomial.
    words=eu.words(n)
    rows=[]
    rhs=[]
    def row(terms,known=s.S.Zero):
        d=eu.normsum(terms)
        rows.append([d.get(w,0) for w in words])
        rhs.append(s.expand(known).subs(h.Z2**2,5*h.Z4/2).expand())
    for i in range(1,1+n//2):
        for a in eu.words(i)+([(1,)] if i==1 else []):
            for b in eu.words(n-i):
                terms=dict(h.shuffle(a,b))
                for key,m in eu.gstuffle(a,b).items(): h.addto(terms,key,-m)
                row(terms)
                if a!=(1,):
                    row(h.shuffle(a,b),reducers[i]({a:1})*reducers[n-i]({b:1}))
    for ns in eu.comps(n):
        if ns[0]<2: continue
        terms={eu.word(tuple(zip(ns,cols))):(-1)**len(ns)
               for cols in product((-1,1),repeat=len(ns))}
        row(terms,s.Rational(2)**(len(ns)-n)*h.mzv(ns))
    for w in words:
        if -1 not in w: row({w:1},h.zerone_const(w))
    monomials=sorted(set().union(*(q.as_coefficients_dict() for q in rhs)),key=str)
    matrix=[row+[v.as_coefficients_dict().get(m,0) for m in monomials] for row,v in zip(rows,rhs)]
    rr,piv=s.Matrix(matrix).rref()
    assert max(piv)<len(words)
    vals={w:s.Symbol('E'+'_'.join(map(str,w))) for w in words}
    for i,j in enumerate(piv):
        vals[words[j]]=sum(rr[i,k]*m for k,m in enumerate(monomials,len(words)))-sum(
            rr[i,k]*vals[words[k]] for k in range(j+1,len(words)) if rr[i,k])
    return lambda terms:sum(vals[w]*v for w,v in eu.normsum(terms).items())

@lru_cache(None)
def integral(i,w):
    if i==0:
        assert any(w)
        return reducers[len(w)+1]({(0,)+w:1})
    if not w: return s.S.One
    g = 0 if len(w)==1 and w[0]!=-1 else reducers[len(w)]({w:1})
    return (1-w[0])*g - integral(1,w[1:])

def tagged(rows,to):
    out={}
    for k in range(-3,to+1):
        integrand=defaultdict(int)
        for a,b,j,i,v,c in rows:
            if j>k: continue
            val=s.sympify(c)
            for w in product((0,1),repeat=k-j):
                cf=val*(-a)**w.count(0)*(-b)**w.count(1)
                for u,m in h.shuffle(w,tuple(v)).items():
                    integrand[i,u]+=cf*m
        out[k]=s.expand(sum(s.expand(c)*integral(i,w) for (i,w),c in integrand.items() if s.expand(c)))
    return out


def reduce_constants(ex):
    sub = {}
    for sym in ex.free_symbols:
        name = str(sym)
        if name[0]=='G':
            w=tuple(map(int,name[1:].split('_')))
            # Transform the 0,1,2 alphabet of the RV result to 0,1,-1.
            flip = 2 in w
            if flip: w=tuple(1-a for a in w[::-1])
            sub[sym] = (-1)**(len(w)*flip)*reducers[len(w)]({w:1})
    return s.expand(ex.xreplace(sub)).subs(h.Z2**2,5*h.Z4/2).expand()

if __name__=='__main__':
    reducers = {1:lambda d:d[(-1,)]*s.log(2)}
    for n in range(2,6): reducers[n] = solve(n)
    rv = {c:[str(reduce_constants(s.sympify((tmp/f'{c}{k}.txt').read_text())))
             for k in range(-2,3)] for c in ('FF','FA')}
    print(rv, flush=True)

    rr=json.loads((tmp/'rr.json').read_text())
    vals={key:{k:str(v) for k,v in tagged(rr[key],to).items()} for key,to in [('C',1),('E',2)]}
    print(vals,flush=True)
    data={'tagged_moments':vals,'Z_numerator':rr['Z'],'rv_raw':rv,
          'secondary':json.loads((tmp/'nf.json').read_text())}
    (tmp/'integrals.json').write_text(json.dumps(data,indent=2)+'\n')
