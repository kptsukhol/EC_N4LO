"""Extract the seven-mass roots with one four-particle cluster."""
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

here=Path(__file__).resolve().parent
result=here.parents[5]/'results/lean/n4lo_x40/six'


def collect(work):
    root=work.parents[1]/'trace/exact'
    ref=json.loads((result/'trace/summary.json').read_text())
    keys={}
    raw={}
    for part in ref['parts']:
        path=root/part['file']
        assert sha256(path.read_bytes()).hexdigest()==part['sha256']
        with gzip.open(path,'rt') as f:
            rows=json.load(f)
        for key,num in rows.items():
            factors=Counter(key.split(',')[1:])
            if len(factors)!=7:
                continue
            assert key not in keys
            keys[key]=num!='0'
            cluster,=[q for q,c in factors.items() if c==2]
            if len(cluster)==5:
                raw[key]=num
        del rows
    assert len(keys)==928 and sum(keys.values())==736
    selected={k:i for i,k in enumerate(sorted(keys)) if k in raw}
    print(Counter((next(q for q,c in Counter(k.split(',')[1:]).items() if c==2),keys[k]) for k in selected))
    (work/'source.json').write_text(json.dumps(dict(sorted(raw.items()))))
    (work/'indices.json').write_text(json.dumps(selected,indent=2)+'\n')


if __name__=='__main__':
    assert __debug__
    collect(Path(sys.argv[1]))
