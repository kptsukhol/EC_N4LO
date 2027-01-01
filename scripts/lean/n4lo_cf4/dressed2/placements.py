"""Restore scalar bubbles on shifted lines and match ordinary five-loop masters."""
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'families'))
from shared import Shared
from sector import UNIT, binary, connected, Support, match


@lru_cache(None)
def library():
    db = Shared()
    buckets = defaultdict(list)
    for cid in db.by_sector:
        sector = db.sectors[cid]
        rows = db.families[sector['family']]['physical_momentum_rows']
        sup = Support(tuple(tuple(map(int,rows[j-1])) for j in sector['slots']))
        buckets[sup.key].append((cid,sup))
    return db,buckets


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b,strict=True))


def placements(physical, powers, n_isp):
    """Return preferred n -> [(Int, nested, bubble indices)] and nonzero masks.

    Inputs are physical rows (L, K1,...,p), integer epsilon slopes on quarks,
    and the count of trailing ISP slots. Masks count every physical line and
    always include all shifted lines. Shifted indices n are the integer parts.
    For two loops on one line, also test a nested restoration with the inner
    bubble on the first leg of the outer bubble. Inner indices come last.
    Restore any missing slope using a bubble at p²=1.
    """
    order = 6-len(physical[0])
    assert order in (1,2) and sum(powers)<=order and all(i>=0 for i in powers)
    assert all(len(row)==6-order for row in physical)
    e = [tuple(row[:-1])+(0,)*order+(row[-1],) for row in physical]
    db,buckets = library()
    shifts = [i for i,m in enumerate(powers) for _ in range(m)]
    shifts += [None]*(order-len(shifts))
    fixed = sum(1<<i for i,k in enumerate(powers) if k)
    preferred = defaultdict(list)
    good = set()
    for nested in range(1+int(order==2 and shifts[0]==shifts[1])):
        added = []
        for j,s in enumerate(shifts):
            u = UNIT[5-order+j]
            q = UNIT[3] if nested and j else UNIT[5] if s is None else e[s]
            added.extend([u,sub(q,u)])
        # Each integral with n_shifted=0 can come from omitting that physical
        # line and keeping both legs of its restoring bubble.
        good2 = set()
        for mask in range(1<<len(e)):
            ids = [i for i in range(len(e)) if mask>>i&1]
            rows = tuple([e[i] for i in ids]+added)
            if not connected(tuple(map(binary,rows))):
                continue
            good2.add(mask)
            sup = Support(rows)
            for cid,dst in buckets.get(sup.key,()):
                result = next(match(sup,dst),None)
                if result is None:
                    continue
                _,pm = result
                slots = [db.sectors[cid]['slots'][abs(i)-1]-1 for i in pm]
                for nu,k in db.dotted(cid).items():
                    v = [nu[j] for j in slots]
                    indices = [0]*(len(e)+n_isp)
                    for i,h in zip(ids,v):
                        indices[i] = h
                    bubbles = tuple(v[len(ids):])
                    for j,s in enumerate(shifts):
                        if s is not None:
                            indices[s] += bubbles[2*j]+bubbles[2*j+1]-2
                    preferred[tuple(indices)].append((int(k),nested,bubbles))
                break
        assert all((m in good2)==((m|fixed) in good2) for m in range(1<<len(e)))
        if nested:
            assert good == good2
        good = good2
    return dict(preferred), sorted(m for m in good if m&fixed==fixed)
