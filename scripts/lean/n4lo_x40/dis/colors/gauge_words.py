"""Spin-two Taylor coefficient of the single-adjoint gauge kernels.

The output is in compact.words format, multiplied by two to account for
half-integral color factors. The closed-loop gluon normalization is the
same as the exchange sector, including both external-ghost orientations.
"""
from collections import defaultdict
from itertools import combinations_with_replacement, product

if __package__:
    from . import gauge
else:
    import gauge
from compact import labels
from forcer.backend import route

P, MU, NU = 15, 23, 24


def _sum(x,y,sign=1):
    out = x.copy()
    for i,t in y.items():
        out[i] += sign*t
    return out


def _vertices(row, vectors, m):
    """Yield coefficient, gamma vertices, extra scalar products, extra d."""
    v = [None]*m
    v[0], v[row['j']] = MU, NU
    for i,(a,b) in enumerate(row['chords']):
        v[a] = v[b] = 16+i
    coefficient = row['factor2']
    start = m+len(row['chords'])
    if row['kind']=='cubic':
        a,b,c = row['arms']
        x,y,z = vectors[start:]
        for _ in range(3):
            v[a] = v[b] = 18
            v[c] = _sum(x,y,-1)
            yield coefficient,v,[],False
            a,b,c = b,c,a
            x,y,z = y,z,x
        return
    a,b = row['arms']
    k,_,l,h = vectors[start:]
    if row['kind']=='ghost':
        # The antighost enters with -h on the left and l on the right.
        v[a],v[b] = h,l
        yield -coefficient,v,[],False
        return
    # Contract the two three-gluon vertices. The right vertex has
    # reversed momenta. The left differences (u,t,-w) sum to zero.
    assert row['kind']=='gluon'
    u,t,w = _sum(k,l),_sum(h,l,-1),_sum(k,h)
    v[a] = v[b] = 18
    for x in (u,w):
        yield -coefficient,v,[x,x],False
    for x in (u,t,w):
        v[a] = v[b] = x
        yield coefficient,v,[],False
    v[a] = v[b] = t
    yield -coefficient,v,[],True


def _poly(slots):
    """Expand signed vectors, truncating at two powers of the target momentum."""
    items = []
    for i,x in enumerate(slots):
        if isinstance(x,dict):
            choices = [(k,c) for k,c in x.items() if c]
            if not choices:
                return
            items.append((i,choices))
    for picked in product(*(choices for _,choices in items)):
        if sum(k==P for k,c in picked)>2:
            continue
        word = slots.copy()
        pref = 1
        for (i,_),(k,c) in zip(items,picked,strict=True):
            word[i] = k
            pref *= c
        yield pref,word


def _project(word,dots,den,fac,n):
    for c,e,lab,mu,nu,al,be in labels(n):
        slots = iter((al,be))
        q = {MU:mu,NU:nu}
        trace = [next(slots) if i==P else q.get(i,i) for i in word]
        scalar = [next(slots) if i==P else i for i in dots]
        # Contract free projector indices that entered a scalar product.
        while any(i>=16 for i in scalar):
            k = next(k for k,i in enumerate(scalar) if i>=16)
            i,x = scalar[k],scalar[k^1]
            del scalar[k&~1:(k&~1)+2]
            assert x<16
            if i in trace:
                trace[trace.index(i)] = x
            else:
                scalar[scalar.index(i)] = x
        yield (lab,fac*c,fac*e,len(den),*den,len(scalar)//2,*scalar,len(trace),*trace)


def words(row):
    """One cut. Keep the cut numerator including slash(p), omit its denominator."""
    cut = row['cut']
    n = len(row['hard'][0])-1
    m = 2+2*len(row['chords'])+len(row['arms'])
    hard = row['hard']
    r = route(hard[:cut]+hard[cut+1:])
    assert r.topology == row['top']
    names = iter(r.p)
    vectors = []
    den = []
    linear = []
    for i,h in enumerate(row['shifts']):
        x = defaultdict(int)
        if h:
            x[P] = h
        if i!=cut:
            name = next(names)
            k = 0 if name.lstrip('-')=='Q' else int(name.lstrip('-p'))
            sign = -1 if name.startswith('-') else 1
            x[k] = sign
            den.append(k)
            if h:
                linear.append((k,-2*h*sign))
        vectors.append(x)
    # Powers of the same denominator have their individual binomial weight.
    inserts = [[] for _ in range(3)]
    for degree in range(3):
        for terms in combinations_with_replacement(linear,degree):
            ds = den.copy()
            dots = []
            fac = 4
            for k,c in terms:
                ds.append(k)
                dots.extend((k,P))
                fac *= c
            inserts[degree].append((fac,sorted(ds),dots))
    for weight,v,dots,d in _vertices(row,vectors,m):
        # An adjacent contracted gamma pair represents d when the vertex
        # factor multiplies the linear-in-d spin projector.
        slots = [i for pair in zip(v,vectors[:m]) for i in pair]+([18,18] if d else [])
        for scale,terms in _poly(slots+dots):
            spin,extra = terms[:len(slots)],terms[len(slots):]
            if extra==[P,P]:
                continue
            for f,powers,tail in inserts[2-terms.count(P)]:
                yield from _project(spin,extra+tail,powers,f*weight*scale,n)


def source(rows,file):
    counts = defaultdict(lambda:[0,0])
    for row in rows:
        for lab,c,e,*w in words(row):
            val = counts[(lab,*w)]
            val[0] += c
            val[1] += e
    for (lab,*w),v in counts.items():
        if any(v):
            print(lab,*v,*w,file=file)
