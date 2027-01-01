"""Select all seven-mass sources with a common five-particle cluster."""
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

here=Path(__file__).resolve().parent
result=here.parents[4]/'results/lean/n4lo_x40/six'


def select(root):
    ref=json.loads((result/'trace/summary.json').read_text())
    selected={}
    census={}
    for part in ref['parts']:
        path=root/part['file']
        assert sha256(path.read_bytes()).hexdigest()==part['sha256']
        with gzip.open(path,'rt') as f:
            data=json.load(f)
        for k,v in data.items():
            den=Counter(k.split(',')[1:])
            if len(den)!=7:
                continue
            (common,)= [p for p,c in den.items() if c==2]
            assert k not in census
            census[k]=v!='0'
            if len(common)==6:
                assert all(set(s)<=set(common) for s in den)
                selected[k]=v
        del data
    keys=sorted(census)
    rows=dict(sorted(selected.items()))
    return dict(total=len(keys),nonzero=sum(census.values()),
                indices=[i for i,k in enumerate(keys) if k in rows and census[k]],
                zeros=[i for i,k in enumerate(keys) if k in rows and not census[k]]),rows


if __name__=='__main__':
    assert __debug__
    plan,rows=select(Path(sys.argv[1]))
    work=Path(sys.argv[2])
    raw=(json.dumps(rows,separators=(',',':'))+'\n').encode()
    (work/'source.json').write_bytes(raw)
    plan['source_sha256']=sha256(raw).hexdigest()
    (work/'plan.json').write_text(json.dumps(plan,indent=2)+'\n')
    print(plan['total'],plan['nonzero'],len(plan['indices']),len(plan['zeros']))
    print(Counter((next(t for t,c in Counter(k.split(',')[1:]).items() if c==2),v=='0') for k,v in rows.items()))
