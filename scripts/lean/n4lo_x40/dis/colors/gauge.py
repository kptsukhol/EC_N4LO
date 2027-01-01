"""Open one line of directed JJ parents for the single-adjoint DIS projection.

records(n, 'q' or 'g') yields the extra gauge interactions. Include the
exchange graphs of chords.py separately. Each weight is factor2 / 2 in the
normalization of compact.words, including the JJ ghost sign. The covariant
gluon trace includes both ghost openings of each ghost bubble.

Edges run around the quark cycle (edge i follows vertex i), then along the
chords from first to second vertex, then outward on the ordered arms. A
bubble has two further edges l,b from left to right with k=l+b. The cubic
ports have the inward arm momenta in vertex order. The bubble vertices see
(k,-l,-b) and (-k,l,b), the incoming antighost momenta are -b and l.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import gzip
import json
import sys

DIS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(DIS))
from forcer.backend import eliminate, neg, route, unit

DATA = DIS.parents[3]/'results/lean/n4lo_cf4/reuse'
FACTOR2 = {'cubic':1, 'gluon':-1, 'ghost':-2}


def _pairs(ids):
    if not ids:
        yield ()
    else:
        for i in range(1,len(ids)):
            for rest in _pairs(ids[1:i]+ids[i+1:]):
                yield ((ids[0],ids[i]),)+rest


def _geometries(n, kind):
    r = 3 if kind=='cubic' else 0 if kind=='exchange' else 2
    size = 2+2*(n if not r else n-2)+r
    for j in range(1,size):
        ids = tuple(i for i in range(1,size) if i!=j)
        for arms in combinations(ids,r):
            for chords in _pairs(tuple(i for i in ids if i not in arms)):
                yield kind,j,chords,arms


@lru_cache(None)
def _parents(n):
    geometries = [g for kind in FACTOR2 for g in _geometries(n,kind)]
    if n < 4:
        # Negative IDs are local to each lower order. The n=4 IDs are QGRAF JJ.
        return tuple((-i,g) for i,g in enumerate(geometries,1))
    raw = (DATA/'adjoint.json.gz').read_bytes()
    assert sha256(raw).hexdigest()=='e0a929b49bdff70b63e3d2df724e330786e1e44a36474d6decdba797df385e73'
    table = json.loads((DATA/'adjoint_color.json').read_bytes())['parents']
    ids = {}
    for row in json.loads(gzip.decompress(raw)):
        kind,j,chords,arms = row['geometry']
        if kind=='tadpole':
            # Opening its loop gives a momentum-independent quartic vertex,
            # annihilated by the spin-two Taylor projection. Any other cut
            # retains a scaleless tadpole.
            continue
        key = kind,j,tuple(map(tuple,chords)),tuple(arms)
        assert key not in ids
        ids[key] = row['jj']
        assert 2*Fraction(table[str(row['jj'])]['factor'][1]) == FACTOR2[kind]
    assert ids.keys()==set(geometries) and len(ids)==len(geometries)==len(table)
    return tuple((ids[g],g) for g in geometries)


def _cycle(n, geom):
    """Columns Q, baseline fermion momentum, bare exchanges, kernel loops."""
    kind,j,chords,arms = geom
    q,base,*loops = [unit(i,n+2) for i in range(n+2)]
    emission = {0:neg(q),j:q}
    links = loops[:len(chords)]
    for (a,b),v in zip(chords,links,strict=True):
        emission[a],emission[b] = v,neg(v)
    if arms:
        k,l = loops[-2:]
        if kind=='cubic':
            extra = [k,l,tuple(-x-y for x,y in zip(k,l))]
        else:
            extra = [k,neg(k),l,tuple(x-y for x,y in zip(k,l))]
        emission.update(zip(arms,extra[:len(arms)],strict=True))
        links += extra
    ferm = []
    v = base
    for i in range(len(emission)):
        v = tuple(x-y for x,y in zip(v,emission[i]))
        ferm.append(v)
    assert v==base
    return ferm+links,len(ferm)


def _connected(hard):
    # A missing loop direction or a direct summand disjoint from Q is scaleless.
    dim = len(hard[0])
    a,piv = eliminate(zip(unit(0,dim),*hard),range(1+len(hard)))
    if len(piv)<dim:
        return False
    seen = {0}
    supports = [{i for i,t in enumerate(col) if t} for col in zip(*a)]
    for _ in range(dim):
        for support in supports:
            if seen & support:
                seen.update(support)
    return len(seen)==dim


def _open(n,target,parents,omitted):
    if target not in ('q','g'):
        raise ValueError(target)
    for jj,geom in parents:
        kind,j,chords,arms = geom
        lines,m = _cycle(n,geom)
        # On an open line take mu before nu. The two current orders give the
        # same even moment. For gluons both labelings are already in b_g.
        cuts = range(j,m) if target=='q' else range(m,len(lines))
        for cut in cuts:
            v = lines[cut]
            # Substitute the cut momentum p for one loop. The unit pivot
            # gives absolute Jacobian one. Keep the cycle shift on quark cuts.
            pivot = 1 if target=='q' else max(i for i,t in enumerate(v) if t)
            assert abs(v[pivot])==1
            shifts = tuple(x[pivot]*v[pivot] for x in lines)
            hard = tuple(tuple(c-h*t for i,(c,t) in enumerate(zip(x,v)) if i!=pivot)
                         for x,h in zip(lines,shifts))
            assert shifts[cut]==1 and not any(hard[cut])
            if target=='g':
                # A shift of the baseline closed-loop momentum by +/-p
                # puts the Taylor expansion on the shorter segment.
                h = min((0,1,-1),key=lambda t:sum(a!=t for a in shifts[:m]))
                shifts = tuple(a-h for a in shifts[:m])+shifts[m:]
            active = hard[:cut]+hard[cut+1:]
            if not all(map(any,active)):
                omitted[kind,'zero hard line'] += 1
                continue
            if not _connected(active):
                omitted[kind,'scaleless component'] += 1
                continue
            top = route(active).topology
            yield dict(kind=kind,jj=jj,cut=cut,j=j,chords=chords,arms=arms,
                       hard=hard,shifts=shifts,factor2=FACTOR2.get(kind,2),
                       external_ghost=kind=='ghost' and cut>=len(lines)-2,top=top)


def records(n,target,omitted=None):
    """Each edge carries hard[i] in (Q,k1,...,kn) plus shifts[i]*p.

    Omit the cut denominator only. A quark cut retains the spin sum slash(p).
    The first current is at vertex 0, the second at j. The cut edge index and
    the vertices are zero-based. A caller can pass Counter() for exclusions.
    """
    if n not in (2,3,4) or not __debug__:
        raise ValueError('Use n=2,3,4 with assertions enabled')
    yield from _open(n,target,_parents(n),Counter() if omitted is None else omitted)
