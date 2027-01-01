"""Four-line charge RRR closure. Apply to remainders directly after level 4."""
from itertools import combinations_with_replacement
from tangent.algebra import one
from tangent.reduce import Preferred, unknown
from tangent_color.descent import split

SUPPORT = ('x1', 's145', 's135', 's1245')


def selected(s, targets):
    """Use a scalar field only for row selection. Exact elimination follows."""
    prime, d = 1000003, 73183
    basis, history = {}, {}

    def eliminate(row):
        used = set()
        while row:
            k = max(row, key=s.weight)
            if k not in basis:
                break
            used.add(k)
            b = row[k]
            for i,t in basis[k].items():
                u = (row.get(i,0) - b*t) % prime
                if u:
                    row[i] = u
                else:
                    row.pop(i,None)
        return used

    def subset():
        used = set()
        for z in targets:
            row = {z: 1}
            used.update(eliminate(row))
            if row and max(map(s.weight,row))[0]:
                return []
        for k in reversed(history):
            if k in used:
                used.update(history[k][1])
        return [eq for k,(eq,deps) in history.items() if k in used]

    seen = set()
    for dots,rank in ((0,2),(1,1),(2,0),(2,1),(3,0),(3,1)):
        for idx in combinations_with_replacement(range(s.m),dots):
            pattern = tuple(idx.count(i) for i in range(s.m))
            for j,eq in enumerate(s.generate(pattern,rank)):
                if (pattern,j) in seen:
                    continue
                seen.add((pattern,j))
                row = {k:a for k,v in eq.items()
                       if s.weight(k) is not None and (a:=int(v(d)) % prime)}
                deps = eliminate(row)
                if row:
                    k = max(row,key=s.weight)
                    a = pow(row[k],-1,prime)
                    basis[k] = {i:v*a % prime for i,v in row.items()}
                    history[k] = (eq,deps)
            if targets <= basis.keys() and (rows:=subset()):
                return rows
    raise ValueError(('no unit closure',s.keys,targets))


def repair(tables, k=SUPPORT):
    """Resolve this top sector in all colors, inserting normalized pinches for level 3."""
    targets = {z for t in tables.values() if k in t.remainders
               for z in t.remainders[k][0] if unknown(k,[z])}
    if not targets:
        return
    s = Preferred(k)
    rows = selected(s,targets)
    for eq in rows:
        s.pivot(eq,False)
    for z in targets:
        out,a = s.pivot({z:one},True)
        if not a or unknown(k,[y for y in out if s.weight(y) is not None]):
            raise ValueError(('exact unit closure failed',k,z))
    print('exact closure',k,len(targets),'targets',len(rows),'equations',flush=True)
    for c,t in tables.items():
        if k not in t.remainders:
            continue
        u,D = t.remainders.pop(k)
        out,a = s.pivot(u,True)
        top,d = split(t,k,out,D*a)
        if unknown(k,top):
            raise ValueError(('exact closure failed',k,c))
        if top:
            t.remainders[k] = top,d
