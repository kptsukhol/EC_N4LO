"""Reduce six-mass groups whose root is a binary split."""
import hashlib
import json
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path[:0] = [str(here.parent),str(here.parents[1]/'near')]
from source import partition
from inclusive import one_leaf, two_leaves, collect


def select(src):
    raw=src.read_bytes()
    rows=json.loads(raw)
    assert len(rows)==237 and list(rows)==sorted(rows)
    labels={('12345','6'):'five', ('1234','56'):'four', ('12','3456'):'pair', ('123','456'):'three'}
    groups={v:{} for v in labels.values()}
    indices={v:[] for v in groups}
    for i,(k,f) in enumerate(rows.items()):
        root=tuple(partition(k)[-1][1])
        if f=='0' or len(root)!=2:
            continue
        name=labels[root]
        indices[name].append(i)
        groups[name][k]=f
    assert [len(g) for g in groups.values()]==[79,14,5,2] and indices['three']==[64,65]
    return dict(source_sha256=hashlib.sha256(raw).hexdigest(),indices=indices),groups


def main(src,work):
    plan,groups=select(src)
    (work/'plan.json').write_text(json.dumps(plan,indent=2)+'\n')
    for name,rows in groups.items():
        if name=='three':
            continue
        print(name,len(rows),flush=True)
        nums={k:one_leaf(k,v) if name=='five' else two_leaves(k,v,name=='four') for k,v in rows.items()}
        collect(work,name,nums)


if __name__=='__main__':
    assert __debug__
    main(*map(Path,sys.argv[1:]))
