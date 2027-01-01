"""Exact five-cut tests against direct nested phase-space integration."""
from sympy import Symbol, cancel, sympify
from rrr.nested import averages
from .reduce import Table, ordinary, coefficients, reduce_level, empty, basis, label
from .algebra import Solver, e, expo, one


def compare(row, values):
    den = row.get("x1", 0)
    if den < 0:
        k = tuple(['x1'] + ['s'+s for s in row if s != 'x1'])
        w = ordinary(k, 0, -den)
    else:
        k, z = values
        t = Table()
        t.put(k, {z: one})
        for m in range(len(k), 0, -1):
            reduce_level(t, m, 1)
        t.level(0, empty)
        w = coefficients(t)
    (volume, (p, q)), = w.items()
    assert volume == 'RRRR[1]'
    d = Symbol('d')
    return sum(c*d**i for i, c in enumerate(p.coeffs())) / sum(c*d**i for i, c in enumerate(q.coeffs()))


def controls():
    samples = []
    for k in [('x1', 's1234', 's123', 's12'), ('x1', 's45', 's123', 's12'),
              ('x1', 's1234', 's123', 's13', 's14'), ('s45', 's345', 's2345')]:
        m = len(k)
        a, b = e(m+1), e(m+2)
        for z in (a+2*b, -e(1)-e(2)+a, -e(1)-e(0)+b+a):
            vals = {label(v).lstrip('s'): (i<m)-expo(z, i+(i>=m)) for i,v in enumerate(basis(k)[0])}
            samples.append(({t:w for t,w in vals.items() if w}, (k,z)))
    # Dropping the tag permits S5. The surviving numerator must follow p1.
    for s in ('12', '123', '1234'):
        for n in (1,2):
            samples.append(({'x1': -n, s: 1}, None))
    expected = averages([row for row, _ in samples])
    for (row, values), exact in zip(samples, expected, strict=True):
        actual = compare(row, values)
        assert cancel(actual - sympify(exact.replace('^','**'))) == 0, row
    print(len(samples), 'nested controls passed')



def check_covered(path):
    """Cross-check the full source restricted to all 99 pre-integrated groups."""
    from .reduce import read, vector, canonical, move
    from catalog.collect import add, fraction
    from pathlib import Path
    import json
    base = Path(__file__).resolve().parents[4]/'results/lean/n4lo_x31/rrr'
    ref = {}
    for name in ('covered', 'star'):
        part = json.loads((base/f'{name}.json').read_text())
        assert not (ref.keys() & part.keys())
        ref.update(part)
    expect = {}
    t = Table()
    for i, (k, dots, u) in enumerate(read(path)):
        if str(i) not in ref:
            continue
        expr = ref.pop(str(i))
        p, q = fraction(expr.lstrip('-'))
        add(expect, 'RRRR[1]', -p if expr.startswith('-') else p, q)
        ds = tuple(map(vector, k))
        best, _ = canonical(5, tuple(sorted(ds)))
        if ds != best:
            k, u = move(k, tuple(range(len(k))), u)
        t.put(k, u)
    assert not ref
    for m in range(max(map(len, t.data)), 0, -1):
        reduce_level(t, m, 1)
    t.level(0, empty)
    a, b = expect['RRRR[1]']
    (name, (c, d)), = coefficients(t).items()
    assert name == 'RRRR[1]' and a*d == b*c
    print('The weighted 99-group sum agrees exactly in d.')


if __name__ == '__main__':
    import sys
    if len(sys.argv) == 1:
        controls()
    else:
        check_covered(sys.argv[1])
