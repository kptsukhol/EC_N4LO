"""Cyclic single-trace sewing of the C_F^4 nonsinglet tree exchange cuts."""
import gzip
import json
import sys
from collections import Counter, defaultdict
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations, product
from math import factorial
from pathlib import Path

ROOT = Path(__file__).resolve().parents[5]
sys.path.insert(0, str(ROOT/'scripts/lean/n4lo_x31'))
from rrr.source import line


def sew(n):
    """Exhaust slots of J and all pairings before using relabeling symmetry."""
    perms = list(permutations(range(n)))
    counts = Counter()
    for left,right in product(perms, repeat=2):
        nxt = [right.index(j) for j in left]
        for a,b in product(range(n), repeat=2):
            cycle = [a]
            while nxt[cycle[-1]] != a:
                cycle.append(nxt[cycle[-1]])
            if b not in cycle or len(cycle) < n:
                continue  # separate currents or at least one free flavor
            counts[cycle.index(b)] += 1
    assert counts == {j:factorial(n)**2 for j in range(n)}
    return counts


def diagrams(n, legs, root, right):
    """The right quark i ends at antiquark i-1, so sewing visits i+1."""
    labels = [(legs[2*i], legs[2*((i-int(right))%n)+1]) for i in range(n)]
    children = [i for i in range(n) if i!=root]
    link = dict(zip(children,'rs' if right else 'lm'))
    gluons = dict(zip('ab',legs[2*n:]))
    for destinations in product(range(n), repeat=len(gluons)):
        real = [dict() for i in range(n)]
        for (v,k),i in zip(gluons.items(), destinations):
            real[i][v]=k
        # For 3 pairs the root is either the central vertex or one of the leaves.
        for center in ([root] if n==2 else range(n)):
            parent = {i:(root if i==center else center) for i in children}
            out = [d.copy() for d in real]
            for i in sorted(children,key=lambda k:k==center):
                out[parent[i]][link[i]] = ''.join(sorted(''.join(labels[i])+''.join(out[i].values())))
            vertices = [(link.get(i,'J')+''.join(out[i])) for i in range(n)]
            for orders in product(*(permutations(v) for v in vertices)):
                chains,props,signs = zip(*(line(*labels[i],orders[i],out[i]) for i in range(n)))
                den = sum(props,[])+[out[parent[i]][link[i]] for i in children]
                assert len(den)==len(legs)-2 and all(1<len(k)<len(legs) for k in den)
                name = '/'.join(''.join(orders[i]) for i in [root,*children])
                yield name,chains,den,(-1)**signs.count(-1)


@cache
def images(legs,tag):
    den = [''.join(c) for i in range(1,len(legs)) for c in combinations(legs,i)]
    return {''.join(order):{s:''.join(sorted(order[int(i)-1] for i in s)) for s in den}
            for order in permutations(legs) if order[int(tag)-1]=='1'}


@cache
def canonical(legs,tag,ds):
    return min((tuple(sorted(p[k] for k in ds)),order) for order,p in images(legs,tag).items())


def groups(n,legs,roots):
    traces = defaultdict(Counter)
    maps = []
    left = list(diagrams(n,legs,0,False))
    assert len(set(a[0] for a in left)) == len(left)
    for j in roots:
        right = list(diagrams(n,legs,j,True))
        assert len(right)==len(set(a[0] for a in right))==len(left)
        for (il,l,dl,cl),(ir,r,dr,cr) in product(left,right):
            word = sum(((legs[2*i],)+l[i]+(legs[2*i+1],)+r[(i+1)%n][::-1]
                        for i in range(n)),())
            assert len(word)==4*(len(legs)-1)
            assert all(k==2 for v,k in Counter(word).items() if v.isalpha())
            ds = tuple(sorted(dl+dr))
            for t in legs:
                den,order=canonical(legs,t,ds)
                perm=images(legs,t)[order]
                renamed=tuple('p1' if k=='J' else 'p'+perm[k] if k.isdigit() else k for k in word)
                key='x1,'+','.join('s'+k for k in den)
                traces[key][renamed]+=cl*cr
                maps.append([il,ir,t,cl*cr,order,key,j])
    return traces,maps


def controls():
    ref = ROOT/'results/lean/n4lo_x31/rrr/exchange.maps.json.gz'
    traces,maps = groups(2,'12345',[1])
    assert sorted(m[:-1] for m in maps)==sorted(json.loads(gzip.decompress(ref.read_bytes())))
    from rrr.source import groups as old
    assert traces == old('exchange')[0]
    return sha256(ref.read_bytes()).hexdigest()


def inventory():
    raw = (ROOT/'results/lean/n4lo_cf4/reuse/all_chords.json').read_bytes()
    color = json.loads(raw)
    assert color['basis'][0]=='CF^4' and color['algebra']['universal_rank']==105
    report={'x31_control_sha256':controls(),'color_table_sha256':sha256(raw).hexdigest()}
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
    from gluon.source import groups as four_gluons, compact
    combined = four_gluons()[0]
    keys = [set(combined)]
    for n in (2,3):
        counts=sew(n)
        # For two pairs keep the quark exchange twice by charge conjugation.
        roots=[1] if n==2 else [0,1,2]
        traces,maps=groups(n,'123456',roots)
        size=60 if n==2 else 14
        assert len(maps)==len(roots)*size**2*6
        hist=Counter(k for _,_,_,_,_,k,_ in maps)
        assert set(hist)==set(traces)
        keys.append(set(hist))
        if n==2:
            assert hist==Counter(row[-2] for row in groups(2,'123456',[0])[1])
        words=set()
        for key,group in traces.items():
            # Each trace normalizes its four dummy indices in compact().
            if n==2:
                combined[key].subtract(group)
            else:
                combined[key].update(group)
            for term in group:
                indices=[v for v in term if v.isalpha()]
                labels=dict(zip(dict.fromkeys(indices),'abcd'))
                words.add(''.join(labels[k] for k in indices))
        assert all(color['algebra']['words'][w][0]=='1' for w in words)
        report[str(n)] = dict(raw_sewings=counts,right_current_slots=roots,
                            diagrams_per_side=size,tagged_products=len(maps),
                            prefactor=(-1 if n==2 else 1),denominator_groups=len(hist),
                            checked_color_words=len(words),
                            groups_with_distinct_denominators=sum(len(set(k.split(',')))==9 for k in hist),
                            maps_sha256=sha256(json.dumps(maps,separators=(',',':')).encode()).hexdigest())
    distinct=set.union(*keys)
    report['union'] = dict(groups=len(distinct), groups_with_distinct_denominators=sum(
        len(set(k.split(',')))==9 for k in distinct), by_pair_counts=dict(sorted(Counter(
        ''.join(str(i) for i,s in enumerate(keys,1) if key in s) for key in distinct).items())))
    assert set(combined)==distinct
    counts = {k:len(compact(combined[k])) for k in sorted(distinct)}
    diagonal = {k for k in distinct if len(set(k.split(',')))==5}
    assert len(diagonal)==11 and not diagonal.intersection(keys[1]|keys[2])
    zeros = [k for k,v in counts.items() if not v]
    report['trace_reduction'] = dict(
        words=sum(counts.values()), empty=len(zeros),
        empty_by_denominator_count=dict(sorted(Counter(len(set(k.split(','))) for k in zeros).items())),
        empty_keys_sha256=sha256(json.dumps(zeros).encode()).hexdigest(),
        diagonal_groups=len(diagonal), diagonal_empty=len(diagonal.intersection(zeros)))
    return report


if __name__=='__main__':
    assert __debug__
    print(json.dumps(inventory(),indent=2))
