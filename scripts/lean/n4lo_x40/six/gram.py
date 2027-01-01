"""Test the six-body IBP fields against the Gram measure on Q²=1."""
from itertools import permutations
from math import prod

from flint import fmpz_mpoly_ctx


def check(pairs, labels, A, m, fields):
    from tangent.algebra import expo
    ctx = fmpz_mpoly_ctx.get(labels)
    y = list(ctx.gens())
    y[m] = ctx.constant(1)
    s = {ij:sum(int(c)*v for c,v in zip(row,y))
         for ij,row in zip(pairs,A.inv().tolist(),strict=True)}
    legs = labels[m][1:]
    gram = ctx.constant(0)
    for perm in permutations(legs):
        if any(i==j for i,j in zip(legs,perm)):
            continue
        inversions = sum(i>j for k,i in enumerate(perm) for j in perm[k+1:])
        gram += (-1)**inversions*prod(s[''.join(sorted((i,j)))] for i,j in zip(legs,perm))
    assert gram
    grad = [gram.derivative(i) for i in range(len(y))]

    def decode(p):
        return ctx.from_dict({tuple(expo(k,i) for i in range(len(y))):v for k,v in p.items()})

    for raw in fields:
        c,b,*v = map(decode,raw)
        scale = v[m]
        tang = [(t*y[i] if i<=m else t)-y[i]*scale for i,t in enumerate(v)]
        div = sum(t.derivative(i) for i,t in enumerate(tang))
        # div(V) + (d-7)/2 V(log det G), separating d and constant terms.
        drift = b-6*scale
        assert sum(t*g for t,g in zip(tang,grad)) == gram*drift
        assert 2*div-7*drift == c+8*scale
