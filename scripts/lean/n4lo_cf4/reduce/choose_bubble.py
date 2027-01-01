"""Choose a sparse numerator map for the requested bubble and output group."""
from functools import lru_cache
from io import StringIO
from itertools import product

from bubble import _project, write_bubble
from grouped import _basis, _bits, _identity, _signatures, _sgn
from triangle import canon_lib


@lru_cache(2048)
def lifts(src, slopes, dst, target):
    """All signed lifts, fixing p and the epsilon slopes on every active line."""
    sk, sc = _signatures(src, slopes)
    dk, dc = _signatures(dst, target)
    if sk != dk:
        return ()
    dim = len(src[0])
    p = _identity(dim)[-1]
    ids, inv, coords = _basis(src, sc)
    choices = [[j for j, c in enumerate(dc) if c == sc[i]] for i in ids]
    lookup = {_bits(r): i for i, r in enumerate(dst)}
    found = []
    for picked in product(*choices):
        if len(set(picked)) < len(ids):
            continue
        bits = [_bits(dst[j]) for j in picked] + [_bits(p)]
        perm = []
        for i, r in enumerate(coords):
            b = 0
            for c, v in zip(r, bits):
                if c & 1:
                    b ^= v
            if b not in lookup or dc[lookup[b]] != sc[i]:
                break
            perm.append(lookup[b])
        if len(set(perm)) != len(src):
            continue
        for signs in product((1, -1), repeat=len(ids)):
            db = tuple(_sgn(dst[j], s) for j, s in zip(picked, signs)) + (p,)
            pm = []
            for r, j in zip(coords, perm):
                image = _project(r, db)
                if image == dst[j]:
                    pm.append(j+1)
                elif image == _sgn(dst[j], -1):
                    pm.append(-1-j)
                else:
                    break
            if len(pm) != len(src):
                continue
            phi = tuple(_project(r, db) for r in inv)
            assert phi[-1] == p and abs(canon_lib.det_int(phi)) == 1
            assert all(_project(r, phi) == _sgn(dst[abs(j)-1], 1 if j > 0 else -1)
                       and slopes[i] == target[abs(j)-1] for i, (r, j) in enumerate(zip(src, pm)))
            found.append((phi, tuple(pm)))
    return tuple(found)


def score(config):
    # A high fan-out factor can occur several times in a numerator. Penalize
    # it quadratically, using the paired branches only to resolve ties.
    rows = config.splitlines()
    n = int(rows[0].split()[-1])
    end = 2+3*n
    assert len(rows) == end+n*(n+1)//2
    cost = 0
    for i in range(2, end, 3):
        count = int(rows[i].split()[1]) != 0
        count += int(rows[i+1].split()[0]) + int(rows[i+2].split()[0])
        cost += count**2
    return cost, sum(int(r.split()[0]) for r in rows[end:])


def candidates(groups, basis, shifts, mask, op, history=()):
    """Yield the original lift first, preserving its group, line pair and G factors."""
    if not __debug__:
        raise RuntimeError('keep assertions enabled')
    low, s, ka, kb = write_bubble(StringIO(), basis, shifts, mask, op)
    src = tuple(map(tuple, low['physical']))
    gid, phi0, pm0 = groups.match(src, s, (*history, (ka, kb)))
    dst, target = groups._data[gid]
    maps = lifts(src, tuple(s), dst, target)
    assert (phi0, pm0) in maps
    for phi, pm in sorted(maps, key=lambda x: x != (phi0, pm0)):
        def mapped(*_):
            return dst, list(target), phi, pm
        buf = StringIO()
        result = write_bubble(buf, basis, shifts, mask, op, _group=mapped)
        yield buf.getvalue(), (gid, *result), phi, pm


def write_chosen(out, groups, basis, shifts, mask, op, history=()):
    """As groups.write_bubble with a deterministic choice among all exact lifts."""
    plans = candidates(groups, basis, shifts, mask, op, history)
    config, result, _, _ = min(plans, key=lambda plan: score(plan[0]))
    out.write(config)
    return result
