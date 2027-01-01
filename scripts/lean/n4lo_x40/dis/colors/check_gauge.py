"""Compare to forward.py and check signed momentum flow and spin.cpp bounds."""
from collections import Counter

import gauge
from gauge_words import words
from forcer.backend import comb, inverse, neg, route, unit
from forward import base, diagrams


def conservation(r):
    e = [v+(s,) for v,s in zip(r['hard'],r['shifts'],strict=True)]
    assert e[r['cut']] == unit(len(e[0])-1,len(e[0]))
    assert all(abs(s)<=1 for s in r['shifts'])
    q = unit(0,len(e[0]))
    m = 2+2*len(r['chords'])+len(r['arms'])
    flux = {0:neg(q),r['j']:q}
    for i,(a,b) in enumerate(r['chords'],m):
        flux[a],flux[b] = e[i],neg(e[i])
    arms = e[m+len(r['chords']):]
    if r['arms']:
        flux.update(zip(r['arms'],arms))
        assert not any(map(sum,zip(*arms[:len(r['arms'])])))
        if len(arms)==4:
            assert tuple(map(sum,zip(*arms[2:]))) == arms[0]
    for i in range(m):
        assert tuple(map(sum,zip(e[i],flux[i]))) == e[(i-1)%m]


def exchange(n,target):
    # Match every signed hard numerator and denominator on a unimodular
    # reparametrization. For gluons the overall sign of p drops out.
    closed = target=='g'
    wanted = {}
    for _,seq,edges,links in base(n,target):
        for spin,shifts in diagrams(seq,edges,closed):
            labels = tuple(x for x in spin if isinstance(x,str) and x!='al')
            assert labels not in wanted
            wanted[labels] = (tuple(x for x in spin if isinstance(x,tuple)),
                              tuple(int(i in shifts) for i,x in enumerate(spin) if isinstance(x,tuple)),
                              route(edges+links).topology)
    parents = enumerate(gauge._geometries(n,'exchange'))
    for r in gauge._open(n,target,parents,Counter()):
        conservation(r)
        cut,m = r['cut'],2+2*n
        hard = r['hard']
        ids = {v:k for k,pair in enumerate(r['chords'],m) for v in pair}
        order = list(range(m)) if closed else [i%m for i in range(cut+1,cut+1+m)]
        labels = {0:'mu',r['j']:'nu'}
        basis = [unit(0,n+1)]
        if closed:
            basis.append(hard[m-1])
        for i in order:
            if i in labels:
                continue
            k = ids[i]
            a,b = r['chords'][k-m]
            if k==cut:
                labels[a]=labels[b]='ext'
            else:
                labels[a]=labels[b]='b'+str(len(basis))
                basis.append(neg(hard[k]) if i==a else hard[k])
        assert inverse(basis) is not None
        vec,shifts,top = wanted.pop(tuple(labels[i] for i in order))
        slots = order if closed else order[:-1]
        assert top==r['top'] and tuple(comb(x,basis) for x in vec)==tuple(hard[i] for i in slots)
        assert tuple(abs(r['shifts'][i]) for i in slots)==shifts
    assert not wanted


def spin_bounds(row,n):
    labels = set()
    for label,c,e,h,*body in words(row):
        den = body[:h]
        ndot = body[h]
        dots = body[h+1:h+1+2*ndot]
        length,*trace = body[h+1+2*ndot:]
        assert 0<=min(den+dots) and max(den+dots)<=11
        assert max(Counter(den).values())<=8
        assert length==len(trace)
        assert all(0<=i<=11 or 16<=i<=22 for i in trace)
        pairs = Counter(i for i in trace if i>=16)
        assert len(pairs)<=6 and set(pairs.values())<={2}
        vectors = length-2*len(pairs)
        assert vectors%2==0 and vectors<=12 and vectors//2+ndot<=7
        labels.add(label)
    assert labels==({0} if n==4 else {0,1})


if __name__ == '__main__':
    assert __debug__
    for n in range(1,5):
        for target in 'qg':
            exchange(n,target)
            if n<2:
                continue
            omitted,active = Counter(),Counter()
            longest = {}
            for row in gauge.records(n,target,omitted):
                conservation(row)
                active[row['kind'],row['external_ghost']] += 1
                if n<4:
                    spin_bounds(row,n)
                else:
                    # Check the most shifted example for each cut type.
                    port = row['cut']-2-3*len(row['chords'])-len(row['arms'])
                    key = row['kind'],max(-1,port)
                    shifts = sum(map(abs,row['shifts']))
                    if key not in longest or longest[key][0]<shifts:
                        longest[key] = shifts,row
            for _,row in longest.values():
                spin_bounds(row,n)
            i=n-2
            assert sum(active.values()) == {'q':[16,284,4788], 'g':[24,420,6720]}[target][i]
            assert sum(omitted.values()) == {'q':[6,106,1512], 'g':[12,120,1260]}[target][i]
            print(n,target,active,omitted)
