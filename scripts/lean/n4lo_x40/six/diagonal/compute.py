"""Diagonal q qbar + 4g contribution using the exact nested phase-space integrator."""
from pathlib import Path
import json
import sys
from collections import Counter
import subprocess

here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from gluon.source import groups, compact, run, PAIRS
from rrr.nested import KERNEL

def prepare(key, numerator):
    # Each internal edge appears once in each copy of the amplitude.
    masks = Counter(sum(1<<(int(i)-1) for i in a[1:]) for a in key.split(',')[1:])
    assert list(masks.values()) == [2]*4
    tree = []
    ids = {1,2,4,8,16,32}
    for q in sorted([*masks,63]):
        a,b = sorted(i for i in ids if i&q==i)
        assert (a|b)==q and not (a&b)
        ids.difference_update({a,b})
        ids.add(q)
        tree.append([q,a,b,q.bit_count(),a.bit_count(),b.bit_count(),0])
    return [tree,list(masks.items()),numerator,1]


def driver():
    text = (here.parents[2]/'n4lo_x31/rrr/nested.wls').read_text()
    # Reuse the same merge, split, angular and moment code on a sixth leaf.
    rules = ','.join(f's{i}{j}->s[{1<<(int(i)-1)},{1<<(int(j)-1)}]' for i,j in PAIRS)
    replacements = [
        ('31','63',4),
        ('ids={1,2,4,8,16}', 'ids={1,2,4,8,16,32}',1),
        ('(Times@@((Total[s@@@Subsets[#[[1]],{2}]])^#[[2]]& /@ num))',
         '(Factor[ToExpression[num]]/.{'+rules+'})',1),
        ('p=x[63]', 'If[num=="0",Return["0"]]; p=x[63]',1),
        ('p=split[p/x[node[[1]]]^Last[node],node,ids]',
         'p=Factor[split[p/x[node[[1]]]^Last[node],node,ids]]',1)]
    for old,new,count in replacements:
        assert text.count(old)==count, old
        text = text.replace(old,new)
    return text

def main(work):
    g,maps = groups()
    diag = {k:compact(g[k]) for k in sorted(g) if len(set(k.split(',')))==5}
    assert len(diag)==11 and all((m[0]==m[1])==(m[-1] in diag) for m in maps)
    records = [m for m in maps if m[0]==m[1]]
    assert len(records)==30
    work.mkdir()
    (work/'maps.json').write_text(json.dumps(records,indent=1)+'\n')
    values = run(work/'form',diag)
    (work/'keys.json').write_text(json.dumps(list(values)))
    (work/'input.json').write_text(json.dumps([prepare(k,v) for k,v in values.items()]))
    (work/'compute.wls').write_text(driver())
    for script in ('compute.wls',here/'sum.wls'):
        subprocess.run([KERNEL,'-noprompt','-script',script],cwd=work,check=True)

if __name__=='__main__':
    assert __debug__
    main(Path(sys.argv[1]))
