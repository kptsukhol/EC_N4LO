"""Share each sector's tangent module, triangular pivots and momentum maps across colors."""
from collections import defaultdict
import concurrent.futures as futures
from itertools import product, combinations_with_replacement
from time import monotonic

from tangent.algebra import Solver, expo, gen, gcd, module, norm, one, scaled
from tangent.reduce import Table, move, Preferred, corner, unknown


def split(t, k, u, d):
    """Transfer pinches out of u. Return the top part alone."""
    m = len(k)
    lower = defaultdict(dict)
    top = {}
    for z, p in u.items():
        keep = tuple(i for i in range(m) if expo(z, i) <= 0)
        if len(keep) == m:
            top[z] = p
        else:
            lower[keep][z] = p
    for keep, row in lower.items():
        t.put(*move(k, keep, row), d)
    if not top:
        return {}, d
    g = gcd(top, d)
    return norm(top, g), d//g


def add_unrestricted(s, t, rank):
    """Insert a shell of unrestricted seeds with t extra powers on propagators."""
    for indices in combinations_with_replacement(range(s.m), t):
        dots = tuple(indices.count(i) for i in range(s.m))
        for row in s.generate(dots, rank):
            s.pivot(row, False)


def seeds(s, cols):
    """Try the degree-two logarithmic module with the union of all dot/rank requests."""
    caps = {}
    for u, d in cols.values():
        for z in u:
            dots = tuple(-expo(z, i) for i in range(s.m))
            r = s.weight(z)[1]
            for sub in product(*(range(j+1) for j in dots)):
                caps[sub] = max(caps.get(sub, 0), r - sum(dots) + sum(sub))
    fields = list(module(s, 2))
    for dots, h in sorted(caps.items()):
        for row in gen(s, fields, dots, max(2, h)):
            s.pivot(row, False)
    return max(caps.values()), fields


def step(k, sources):
    """Perform one exact top elimination and any additional seed passes."""
    m = len(k)
    tables = {c: Table() for c in sources}
    cols = {}
    for c, (u, D) in sources.items():
        top, d = split(tables[c], k, u, D)
        if top:
            cols[c] = top, d

    def apply(s, *, corner=False):
        for c, (u, D) in list(cols.items()):
            out, a = s.pivot(u, True)
            top, d = split(tables[c], k, out, D*a)
            if not top:
                del cols[c]
            elif (set(top) == {0} if corner else not unknown(k, top)):
                tables[c].remainders[k] = top, d
                del cols[c]
            else:
                cols[c] = top, d

    if not cols:
        return tables
    s = Solver(k)
    if not m:
        rank = max(s.weight(z)[1] for u, D in cols.values() for z in u)
        for r in (max(0, rank-1), rank):
            add_unrestricted(s, 0, r)
            apply(s)
            if not cols:
                return tables
        raise ValueError(('volume', cols.keys()))
    rank, fields = seeds(s, cols)
    apply(s, corner=True)
    for r in sorted({min(1, rank), rank}):
        if not cols:
            break
        add_unrestricted(s, 0, r)
        apply(s, corner=True)

    if cols and m >= 6:
        # The six-line rescue also admits extra dots and their descendants.
        s = Solver(k)
        r = max(s.weight(z)[1] for u, D in cols.values() for z in u)
        for j in range(-1, m):
            dots = tuple(int(i == j) for i in range(m))
            for row in gen(s, fields, dots, max(2, r+1)):
                s.pivot(row, False)
        add_unrestricted(s, 0, min(3, r+1))
        apply(s, corner=True)
        for h in range(3):
            if not cols:
                break
            add_unrestricted(s, 1, h)
            apply(s, corner=True)

    # Retain matched scalar(s) and reduce the remainder in a preferred basis.
    for c, t in tables.items():
        if k in t.remainders and unknown(k, t.remainders[k][0]):
            assert c not in cols
            cols[c] = tables[c].remainders.pop(k)
    for c, (row, D) in list(cols.items()):
        if not unknown(k, row):
            tables[c].remainders[k] = cols.pop(c)
    if cols and m >= 6 and k[0] == 'x1' and all(set(u) == {0} for u, d in cols.values()):
        # Keep the same dotted normalization as the published FFF control.
        out, mul = corner(Solver(k), {0: one}, 0)
        for c, (u, d) in list(cols.items()):
            top, D = split(tables[c], k, scaled(out, u[0]), d * mul)
            if not top:
                del cols[c]
            elif not unknown(k, top):
                tables[c].remainders[k] = top, D
                del cols[c]
            else:
                cols[c] = top, D
    if cols:
        s = Preferred(k)
        rank = max(s.weight(z)[2] for u, D in cols.values() for z in u)
        for dots, h in ((0, max(2, rank)), (1, 0), (1, 1), (2, 0), (1, 2), (2, 1)):
            add_unrestricted(s, dots, h)
            apply(s)
            if not cols:
                break
        for c in cols:
            tables[c].remainders[k] = cols[c]
    return tables


def worker(arg):
    k, sources = arg
    start = monotonic()
    result = step(k, sources)
    if monotonic() - start > 15:
        print('slow', k, len(sources), round(monotonic() - start, 2), flush=True)
    return result


def level(tables, m, workers):
    started = monotonic()
    keys = sorted({k for t in tables.values() for k in t.data if len(k) == m})
    # Process the most populated sectors early, keeping result order deterministic.
    args = [(k, {c: t.data.pop(k) for c, t in tables.items() if k in t.data}) for k in keys]
    args.sort(key=lambda a: -sum(len(u) for u, D in a[1].values()))
    with futures.ProcessPoolExecutor(workers) as pool:
        for result in pool.map(worker, args):
            for c, t in result.items():
                tables[c].remainders.update(t.remainders)
                for k, (u, d) in t.data.items():
                    tables[c].put(k, u, d)
    count = {c: sum(len(u) for k, (u, D) in t.remainders.items() if len(k) == m)
             for c, t in tables.items()}
    print(m, 'lines,', len(keys), 'shared of', sum(len(a) for k, a in args),
          'supports, survivors', count, round(monotonic()-started, 2), 's', flush=True)


def raised_seed(k, z, workers):
    """Resolve a surviving dotted numerator with the same dots as the seed.

    A triangular elimination can leave a few high-rank dotted ISPs when the
    unrestricted seeds were only added on lower dot patterns. Eliminate each
    survivor once and reduce its descendants independently of the color.
    """
    m = len(k)
    s = Solver(k)
    rank = s.weight(z)[1]
    dots = tuple(-expo(z, i) for i in range(m))
    for eq in s.generate(dots, rank):
        s.pivot(eq, False)
        if z in s.bas:
            break
    for r in range(1, rank+2):
        add_unrestricted(s, 0, r)
        out, a = s.pivot({z: one}, True)
        if all(s.weight(y) is None or not unknown(k, [y]) for y in out):
            break
    else:
        raise ValueError(('additional IBP seed required', k, z))
    t = Table()
    top, D = split(t, k, out, a)
    if top:
        t.remainders[k] = top, D
    for l in range(m-1, -1, -1):
        level({'unit': t}, l, workers)
    assert not t.data
    return t.remainders


def complete(tables, workers):
    """Back substitute any extra unit reductions, including all lower sectors."""
    keys = {(k, z) for t in tables.values() for k, (u, D) in t.remainders.items()
            for z in u if unknown(k, [z])}
    if not keys:
        return
    for k, z in sorted(keys, key=lambda pair: -len(pair[0])):
        print('extra IBP', k, z, flush=True)
        unit = raised_seed(k, z, workers)
        for t in tables.values():
            if k not in t.remainders or z not in t.remainders[k][0]:
                continue
            acc = Table()
            acc.data = t.remainders
            u, D = acc.data[k]
            p = u.pop(z)
            if not u:
                del acc.data[k]
            for sub, (v, d) in unit.items():
                acc.put(sub, scaled(v, p), D*d)
