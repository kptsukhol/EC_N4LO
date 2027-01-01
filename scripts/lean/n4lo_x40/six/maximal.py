"""Project every nine-distinct-denominator source on its maximal sector."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import gzip
import json
import sys

from flint import fmpq_mpoly, fmpq_mpoly_ctx, fmpz_mat

pairs = ['s'+''.join(i) for i in combinations('123456',2)]
ctx = fmpq_mpoly_ctx.get(pairs+['d'])
small = fmpq_mpoly_ctx.get(['r'+str(i) for i in range(5)]+['d'])
r = small.gens()


def coords(key):
    return [int('1' in p if key=='x1' else all(i in key for i in p[1:])) for p in pairs]


def project(keys,poly):
    # Keep Q² as the first column so the pivot test also catches affine relations.
    names = ['s123456',*keys,*pairs]
    rows = [coords(k) for k in names]
    R,den,rank = fmpz_mat(rows).transpose().rref()
    piv = [next(j for j in range(R.ncols()) if R[i,j]) for i in range(rank)]
    assert rank == 15
    if piv[:10] != list(range(10)):
        j = next(i for i in range(10) if i not in piv)
        rel = {names[k]:int(R[i,j]) for i,k in enumerate(piv) if R[i,j]}
        assert names[0] not in rel and all(k in keys for k in rel)
        assert [sum(v*coords(k)[i] for k,v in rel.items()) for i in range(15)] == [den*u for u in rows[j]]
        return {'relation':[names[j],int(den),rel]}
    A = fmpz_mat([rows[i] for i in piv])
    assert abs(A.det())==1
    y = [small.constant(1)]+[small.constant(0)]*9+list(r[:-1])
    def transform(M,values):
        return [sum((int(c)*v for c,v in zip(line,values,strict=True) if c),small.constant(0))
                for line in M.tolist()]
    inv = transform(A.inv(),y)
    assert transform(A,inv)==y
    projected = fmpq_mpoly(poly,ctx).compose(*inv,r[-1])
    orders = {tuple(map(int,t[:-1])) for t,_ in projected.terms()}
    return dict(extra=[names[i] for i in piv[10:]],num=str(projected),
                rank=max(map(sum,orders),default=-1),monomials=len(orders))


def process(job):
    path,meta = job
    assert sha256(path.read_bytes()).hexdigest()==meta['sha256']
    data = json.load(gzip.open(path))
    assert len(data)==meta['groups'] and sum(v!='0' for v in data.values())==meta['nonzero']
    rows={}
    for k,v in data.items():
        keys = k.split(',')
        if v!='0' and len(set(keys))==9:
            rows[k]=project(keys,v)
    return {k:v=='0' for k,v in data.items()},rows


def coverage(empty):
    base=Path(__file__).resolve().parents[4]/'results/lean/n4lo_x40/six'
    diagonal=json.loads((base/'diagonal/diagonal.json').read_text())['phase_average']
    near=json.loads((base/'near/status.json').read_text())
    crossed=json.loads((base/'cross/summary.json').read_text())['crossings']
    assert set(crossed)==set(json.loads((base/'near/central.json').read_text()))<=set(near)
    done=set(near)|set(diagonal)
    counts=Counter((len(set(k.split(',')))-1,z) for k,z in empty.items())
    assert done=={k for k in empty if len(set(k.split(',')))<=6}
    assert all(empty[k]==(v[0]=='zero') for k,v in near.items())
    assert all(empty[k]==(v=='0') for k,v in diagonal.items())
    zeros=sorted(k for k in empty if empty[k])
    census=json.loads((base/'exchange/inventory.json').read_text())['trace_reduction']
    assert sha256(json.dumps(zeros).encode()).hexdigest()==census['empty_keys_sha256']
    return {i:dict(nonzero=counts[i,False],empty=counts[i,True]) for i in range(4,9)}


if __name__=='__main__':
    assert __debug__
    root,dest = map(Path,sys.argv[1:])
    info = json.loads((root/'report.json').read_text())
    assert info['mode']=='full'
    allkeys,rows = {},{}
    with ProcessPoolExecutor(4) as pool:
        for keys,part in pool.map(process,[(root/f'part{i}.json.gz',m) for i,m in enumerate(info['parts'])]):
            assert allkeys.keys().isdisjoint(keys)
            allkeys.update(keys)
            rows.update(part)
    assert len(allkeys)==3956
    census=coverage(allkeys)
    ranks=Counter(row['rank'] for row in rows.values() if 'rank' in row)
    assert rows['x1,s123,s124,s23,s24,s35,s356,s45,s456']['monomials']==43
    payload = json.dumps(rows,sort_keys=True,separators=(',',':')).encode()
    with dest.open('xb') as f:
        f.write(gzip.compress(payload,mtime=0))
    print(json.dumps(dict(input_parts=[m['sha256'] for m in info['parts']],by_masses=census,distinct=len(rows),
          dependent=len(rows)-sum(ranks.values()),rank=dict(sorted(ranks.items())),
          monomials=sum(row.get('monomials',0) for row in rows.values()),
          sha256=sha256(payload).hexdigest()),indent=2))
