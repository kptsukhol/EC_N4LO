"""Batch exact five-body phase averages. Each input is {subset: index, 'x1': index}."""
from itertools import combinations, permutations
from pathlib import Path
import json
import os
import subprocess
import sys
import tempfile

KERNEL = '/home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel'
SUBSETS = {''.join(c) for i in range(2,6) for c in combinations('12345',i)}
MAPS = [str.maketrans("2345",''.join(p)) for p in permutations("2345")]


def canonical(row):
    if any((s not in SUBSETS and s!='x1') or type(k)!=int for s,k in row.items()):
        raise ValueError(row)
    return min(tuple(sorted((''.join(sorted(s.translate(trans))) if s!='x1' else s,k)
                            for s,k in row.items() if k and s!='12345')) for trans in MAPS)


def orientation(items):
    """Choose an axis such that all crossings are tag-to-singleton pairs."""
    den={s for s,k in items if k>0 and s!='x1'}
    axes='1' if dict(items).get('x1') else '12345'
    for count in range(5):
        for tag in axes:
            pairs=sorted(s for s in den if len(s)==2 and tag in s)
            for stars in combinations(pairs,count):
                regular=[set(s) for s in den.difference(stars)]
                if any(a&b and not(a<=b or b<=a) for a,b in combinations(regular,2)):
                    continue
                if not any(a&set(s) and tag not in a for a in regular for s in stars):
                    return tag,stars
    return None


def prepare(items):
    # A set of leaves is encoded as a bit mask. Orient every tagged subtree left.
    shape=orientation(items)
    if shape is None:
        raise ValueError(f'Unsupported crossing denominators: {items}')
    tag,stars=shape
    labels=tag+'12345'.replace(tag,'')
    def mask(s):
        return sum(1<<labels.index(i) for i in s)
    edges={mask(s)-1:k for s,k in items if s in stars}
    denominators=[(mask(s),k) for s,k in items if k>0 and s!='x1' and s not in stars]
    support = {a for a,k in denominators}
    # Use compatible numerator powers as invariant masses to lower tensor rank.
    numerators=[]
    for s,k in sorted(items,key=lambda item:item[1]):
        if s=='x1' or k>=0:
            continue
        a=mask(s)
        if (a&1 or not a&sum(edges)) and all(a&b in (0,a,b) for b in support):
            support.add(a)
            denominators.append((a,k))
        else:
            numerators.append(([mask(i) for i in s],-k))
    tree=[]
    def build(a):
        if a.bit_count()==1:
            return
        proper={b for b in support if b!=a and b&a==b}
        children={b for b in proper if not any(b!=c and b&c==b for c in proper)}
        rest=a-sum(children)
        while rest:
            children.add(rest&-rest)
            rest-=rest&-rest
        right=min((i for i in children if not i&1), key=lambda i:(i.bit_count(),i))
        left=a-right
        build(left)
        build(right)
        tree.append((a,left,right,a.bit_count(),left.bit_count(),right.bit_count(),edges.pop(right,0)))
    build(31)
    assert not edges
    return [tree,denominators,numerators,dict(items).get('x1',0)]


def averages(rows):
    """Return exact scalar averages as Wolfram expressions in d, in input order."""
    keys=list(map(canonical,rows))
    unique=dict.fromkeys(keys)
    if not unique:
        return []
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)
        (path/'input.json').write_text(json.dumps(list(map(prepare,unique))))
        env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
        subprocess.run([KERNEL,'-noprompt','-script',str(Path(__file__).with_suffix('.wls').resolve())],
                       env=env,cwd=path,check=True,stdout=sys.stderr)
        values=json.loads((path/'output.json').read_text())
    lookup=dict(zip(unique,values,strict=True))
    return [lookup[key] for key in keys]


if __name__=='__main__':
    print(json.dumps(averages(json.load(sys.stdin))))
