"""Project the repeated pair at fixed parent in the five-child roots."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from hashlib import sha256
from pathlib import Path
import gzip
import json
import sys

six=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(six))
from m6.source import data
from near.nested import PAIRS,ctx,v,fmpq_mpoly


def extract(root):
    rows={}
    for part in json.loads((data/'trace/summary.json').read_text())['parts']:
        path=root/part['file']
        assert sha256(path.read_bytes()).hexdigest()==part['sha256']
        for key,val in json.load(gzip.open(path)).items():
            if len(set(key.split(',')))==8:
                assert key not in rows
                rows[key]=val
    assert len(rows)==928
    inputs={}
    for i,key in enumerate(sorted(rows)):
        pair,=[s[1:] for s,n in Counter(key.split(',')[1:]).items() if n==2]
        if len(pair)==2 and rows[key]!='0':
            assert all(set(pair)<=set(s) or set(pair).isdisjoint(s) for s in key.split(',')[1:])
            inputs[key]=[i,pair,rows[key]]
    assert len(inputs)==509
    return inputs


def idx(i,j):
    return PAIRS.index(''.join(sorted((i,j))))


@cache
def average(pair):
    a,b=pair
    swap=list(v)
    parent=list(v)
    merge=list(v)
    for c in sorted(set('123456')-set(pair)):
        i,j=idx(a,c),idx(b,c)
        swap[i],swap[j]=v[j],v[i]
        parent[i]=v[i]+v[j]
        merge[i]=merge[j]=v[i]/2
    return swap,merge,parent


def project(row):
    i,pair,num=row
    f=fmpq_mpoly(num,ctx)
    if pair!='12':
        # For an outside tag the even part depends only on the sum of the daughters.
        swap,merge,parent=average(pair)
        even=f.compose(*merge)
        assert 2*even.compose(*parent)==f+f.compose(*swap),i
        f=even
    m=v[PAIRS.index(pair)]
    top,rem=divmod(f,m)
    assert not rem and top and top%m,i
    return dict(index=i,pair=pair,terms=len(top),numerator=str(top))


def run(rows,work):
    with ProcessPoolExecutor(3) as pool:
        table=dict(zip(rows,pool.map(project,rows.values(),chunksize=3),strict=True))
    print(Counter(v['pair'] for v in table.values()))
    raw=json.dumps(table,separators=(',',':')).encode()
    (work/'projected.json.gz').write_bytes(gzip.compress(raw,compresslevel=3,mtime=0))
    info={k:{n:v for n,v in row.items() if n!='numerator'} for k,row in table.items()}
    print(len(raw),sum(row['terms'] for row in table.values()))
    (work/'plan.json').write_text(json.dumps(dict(sha256=sha256(raw).hexdigest(),groups=info),indent=2)+'\n')


if __name__=='__main__':
    assert __debug__
    root,work=map(Path,sys.argv[1:])
    run(extract(root),work)
