"""Select the six distinct mass sector from the signed four-shard trace."""
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import sys

here=Path(__file__).resolve().parent
data=here.parents[4]/'results/lean/n4lo_x40/six'
legs=frozenset('123456')


def partition(key):
    weights=Counter(key.split(',')[1:])
    common=[frozenset(k[1:]) for k,n in weights.items() if n==2]
    single=[frozenset(k[1:]) for k,n in weights.items() if n==1]
    assert len(common)==2 and len(single)==4
    result=[]
    for node in common+[legs]:
        daughters=[c for c in common if c<node and not any(c<b<node for b in common)]
        rest=node.difference(*daughters)
        children=daughters+list(map(frozenset,rest))
        cross=[s for s in single if s<node and not any(s<=b for b in daughters)]
        assert len(cross)==2*(len(children)-2)
        for s in cross:
            assert all(s.isdisjoint(c) or c<=s for c in daughters)
        result.append((''.join(sorted(node)),list(map(lambda c:''.join(sorted(c)),sorted(children,key=sorted))),
                       sorted(''.join(sorted(s)) for s in cross)))
    return sorted(result,key=lambda t:len(t[0]))


def collect(root):
    report=json.loads((data/'trace/summary.json').read_text())
    rows={}
    for part in report['parts']:
        path=root/part['file']
        assert hashlib.sha256(path.read_bytes()).hexdigest()==part['sha256']
        for key,v in json.load(gzip.open(path)).items():
            if len(set(key.split(',')))==7:
                assert key not in rows
                rows[key]=v
    assert len(rows)==237 and list(rows.values()).count('0')==44
    return dict(sorted(rows.items()))


if __name__=='__main__':
    assert __debug__
    rows=collect(Path(sys.argv[1]))
    with Path(sys.argv[2]).open('x') as out:
        json.dump(rows,out)
    for i,(k,v) in enumerate(rows.items()):
        if v!='0':
            print(i,' '.join(f"{p}={','.join(q)}:{','.join(r)}" for p,q,r in partition(k)))
