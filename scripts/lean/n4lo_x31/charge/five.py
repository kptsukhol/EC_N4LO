"""Shared five-particle reduction of the charged longitudinal and VA projections."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import lzma
import os
from pathlib import Path
import resource

import memory_guard
from tangent_color.__main__ import ROOT, assemble, get_moments, integrate, load, reduce
from dot4 import repair

HERE = Path(__file__).resolve().parent
PURE = ('FFF','FFA','FAA')
FLAVOR = ('FFf','FAf')


def source(label):
    if label.startswith('O') and label[1:] in PURE:
        return assemble(label,[Path(os.environ['VA_FIVE'])/folder/f'{label[1:]}.json.gz'
                               for folder in ('odd-exchange','odd-gluon')])
    if label.startswith('O'):
        return assemble(label,[HERE/'odd-rrr'/f'{label[1:]}.json.gz'])
    paths = [HERE/'rrr'/f'{label}.json.gz']
    if label in PURE:
        paths.append(HERE/'rrr-gluon'/f'{label}.json.gz')
    return assemble(label, paths)


def close(m,tables):
    if m == 4:
        repair(tables)
        repair(tables, ('x1','s15','s134','s1245'))
    if memory_guard.headroom() < memory_guard.RESERVE:
        raise MemoryError('low headroom')


def run(out, labels, workers, reuse):
    limit = 2*memory_guard.GIB
    if not 1 <= workers <= 40 or memory_guard.headroom() < max(
            memory_guard.START, memory_guard.RESERVE+(workers+1)*limit):
        raise MemoryError('check workers or headroom')
    resource.setrlimit(resource.RLIMIT_AS,(limit,limit))
    out.mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(min(workers,len(labels))) as pool:
        columns = dict(zip(labels,pool.map(source,labels),strict=True))
    tables = {k:v[0] for k,v in columns.items()}
    if not reuse:
        weights = reduce(tables,workers,close)
        control = load(ROOT/'tangent_color/coefficients.json.xz')['ordinary']
    for label,t in tables.items():
        path = out/f'{label}.json.xz'
        if reuse:
            data = load(path)
            assert columns[label][1] == data['coverage']
        else:
            data = dict(weights=weights[label], coverage=columns[label][1],
                        ordinary=get_moments({label:t},control))
            path.write_bytes(lzma.compress(json.dumps(data,sort_keys=True).encode()))
        result = integrate(data)
        assert not result['unresolved'] and 1 in result['evaluated_part'], label
        print(label,len(data['weights']),'weights through epsilon',flush=True)
        (out/f'{label}.json').write_text(json.dumps(result,indent=1)+'\n')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('labels',nargs='+',choices=(*PURE,*FLAVOR,'OFFf','OFAf','OFFF','OFFA','OFAA'))
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--reuse',action='store_true')
    a = p.parse_args()
    run(a.out,a.labels,a.workers,a.reuse)
