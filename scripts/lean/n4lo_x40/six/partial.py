"""Assemble disjoint complete groups only, indexed against the signed trace."""
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np
import sympy as sp
from m6.source import partition,data


def read(name):
    return json.loads((data/name).read_text())


def array(values):
    if isinstance(values,dict):
        assert min(map(int,values))>=-5
        values=[float(sp.sympify(values.get(str(i),'0'))) for i in range(-5,1)]
    assert len(values)<=6 and np.isfinite(values).all()
    return np.pad(values,(6-len(values),0))


def compute(root):
    signed={}
    for part in read('trace/summary.json')['parts']:
        path=root/part['file']
        assert sha256(path.read_bytes()).hexdigest()==part['sha256']
        with gzip.open(path) as f:
            rows=json.load(f)
        assert signed.keys().isdisjoint(rows)
        signed.update({k:v=='0' for k,v in rows.items()})
        del rows
    assert (len(signed),sum(signed.values()))==(3956,841)
    tables={m:sorted(k for k in signed if len(set(k.split(',')))==m+1) for m in range(4,9)}
    assert [len(t) for t in tables.values()]==[11,54,237,928,2726]
    done=set()
    sums={}
    def add(label,keys,series):
        assert keys and len(keys)==len(set(keys)) and done.isdisjoint(keys)
        assert all(not signed[k] for k in keys)
        done.update(keys)
        sums[label]=dict(count=len(keys),B4=array(series).tolist())
    add('four_five',[k for k in tables[4]+tables[5] if not signed[k]],read('cross/summary.json')['four_and_five_masses'])
    four=read('m6/four/integrated.json')
    for m,name in [(6,'six'),(7,'seven')]:
        def arity(k):
            if m==6:
                return len(partition(k)[-1][1])
            common,=[s for s,n in Counter(k.split(',')[1:]).items() if n==2]
            return 8-len(common)
        def roots(n):
            return {k for k in tables[m] if not signed[k] and arity(k)==n}
        binary=read('m6/binary/binary.json' if m==6 else 'm7/binary.json')
        ids=binary['plan']['indices']
        if m==6:
            ids=sum(ids.values(),[])
        keys=[tables[m][i] for i in ids]
        assert set(keys)==roots(2)
        add(name+'_binary',keys,(binary['sum'] if m==6 else binary)['B4'])
        outer=read(f'm{m}/outer/integrated.json')
        assert set(outer['groups'])==roots(3)
        summed=sum(array(row['B4']) for row in outer['groups'].values())
        assert np.allclose(summed,array(outer['B4']),rtol=1e-12,atol=1.e-10)
        add(name+'_ternary',list(outer['groups']),outer['B4'])
        rows=four['groups' if m==6 else 'transfer']
        assert set(rows)<=roots(4)
        keys=[k for k in rows if 'B4' in rows[k]]
        for k in keys:
            assert k==tables[m][rows[k]['index']]
        assert np.allclose(sum(array(rows[k]['B4']) for k in keys),array(four[name]),rtol=1e-12)
        add(name+'_four',keys,four[name])
    census={m:dict(complete=sum(k in done for k in t),zero=sum(signed[k] for k in t),
                   open=sum(k not in done and not signed[k] for k in t)) for m,t in tables.items()}
    return dict(order='epsilon^-5 through epsilon^0',blocks=sums,by_masses=census,complete=len(done),
                open=len(signed)-len(done)-sum(signed.values()),B4=np.sum([r['B4'] for r in sums.values()],axis=0).tolist())


if __name__=='__main__':
    assert __debug__
    print(json.dumps(compute(Path(sys.argv[1])),indent=2))
