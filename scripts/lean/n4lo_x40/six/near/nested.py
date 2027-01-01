"""Test the two simple propagators for a pinch decomposition or a tag edge."""
from pathlib import Path
from collections import Counter
import json
import subprocess
import sys

from flint import fmpq_mpoly_ctx, fmpq_mpoly

here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from diagonal.compute import driver, KERNEL, PAIRS

ctx = fmpq_mpoly_ctx.get(['s'+p for p in PAIRS]+['d'])
v = ctx.gens()


def masses(k):
    return [i for i,p in enumerate(PAIRS) if set(p)<=set(k)]


def pinch(f,a,b):
    left,right = masses(a),masses(b)
    pivot = min(set(left)-set(right))
    s = sum(v[i] for i in left)
    y = list(v)
    y[pivot] -= s
    rem = f.compose(*y)
    p,q = divmod(f-rem,s)
    assert not q
    return p,rem


def prepare(den,num,star=''):
    masks = {sum(1<<(int(j)-1) for j in k):n for k,n in den.items()}
    tree = []
    ids = {1,2,4,8,16,32}
    for q in sorted([*masks,63]):
        a,b = sorted((i for i in ids if i&q==i),key=lambda i:(1-i%2,i))
        assert (a|b)==q and not (a&b)
        ids.difference_update({a,b})
        ids.add(q)
        edge = int(bool(star) and a&1 and b==1<<(int(star[1])-1))
        tree.append([q,a,b,q.bit_count(),a.bit_count(),b.bit_count(),edge])
    assert sum(t[-1] for t in tree)==bool(star)
    return [tree,list(masks.items()),str(num),1]


def decompose(key,value):
    den = Counter(x[1:] for x in key.split(',')[1:])
    a,b = [k for k,m in den.items() if m==1]
    assert sorted(den.values())==[1,1,2,2,2] and set(a)&set(b)
    f = fmpq_mpoly(value,ctx)
    if not f:
        return 'zero',[]
    for star in (a,b):
        if len(star)==2 and '1' in star and all('1' in k or star[1] not in k for k in den):
            return 'star',[prepare(den-Counter([star]),f,star)]
    p,rem = pinch(f,a,b)
    q,rem = pinch(rem,b,a)
    if not rem:
        assert f==p*sum(v[i] for i in masses(a))+q*sum(v[i] for i in masses(b))
        return 'pinch',[prepare(den-Counter([k]),u) for k,u in [(a,p),(b,q)] if u]
    return 'crossed',[]


def main(work):
    source = json.loads((work/'source.json').read_text())
    status = {}
    rows = []
    for i,(k,v) in enumerate(source.items()):
        method,parts = decompose(k,v)
        status[k] = [method,len(parts)]
        rows.extend(parts)
        print(i,method,len(parts),flush=True)
    (work/'status.json').write_text(json.dumps(status,indent=2)+'\n')
    (work/'input.json').write_text(json.dumps(rows))
    (work/'nested.wls').write_text(driver())
    subprocess.run([KERNEL,'-noprompt','-script','nested.wls'],cwd=work,check=True)


if __name__=='__main__':
    assert __debug__
    main(Path(sys.argv[1]))
