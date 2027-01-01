"""Bare two- and three-loop single-adjoint rows from forward DIS.

raw.json has the divided color weight and retains the two projector labels.
In sources.json, exchange maps forward.base IDs to doubled weights in
forward.diagrams order, gauge lists (JJ parent, cut) by gauge.records, and
source is the SHA-256 of the combined spin.cpp input for this family.
"""
from collections import defaultdict
import fcntl
from hashlib import sha256
import json
from pathlib import Path
import resource
import shutil
import subprocess
from tempfile import TemporaryDirectory
import traceback

import chords
import gauge
import gauge_words
from batch import jobs
import compact
from forcer.packed import reduce_isp
import memory_guard as guard


ROOT = gauge.DIS.parents[3]
CACHE = ROOT/'local/cache/n4lo_x40/dis'
OUT = ROOT/'results/lean/n4lo_x40/dis/colors/lower'
KEYS = ('2q','2g','3q','3g')
SETUP = """ScratchSize 150M
LargeSize 300M
SmallSize 32M
SmallExtension 96M
SortIOSize 1M
"""


def compute(path,key):
    exchange = jobs(key)
    interactions = defaultdict(list)
    for row in gauge.records(int(key[0]),key[1]):
        interactions[row['top']].append(row)
    files,meta = {},{}
    for top in sorted(exchange.keys() | interactions.keys()):
        rows = exchange[top]
        weights = {}
        for row in rows:
            w = [2*v for v in chords.weights(row,key)]
            assert all(v.denominator==1 for v in w)
            weights[row[0]] = list(map(int,w))
        with (path/'words').open('w') as f:
            compact.source(rows,key,f,weights=weights)
            gauge_words.source(interactions[top],f)
        rec = dict(exchange=weights, gauge=[(r['jj'],r['cut']) for r in interactions[top]])
        rec['source'] = sha256((path/'words').read_bytes()).hexdigest()
        meta[top] = rec
        if not (path/'words').stat().st_size:
            continue
        poly = path/f'{top}.poly'
        table = CACHE/'forcer/maps'/top
        with (path/'words').open() as f,poly.open('w') as out:
            subprocess.run([CACHE/'trace', table.with_suffix('.txt'), table.with_suffix('.masks')],
                           stdin=f,stdout=out,check=True)
        if poly.stat().st_size:
            files[top] = poly
    (path/'form.set').write_text(SETUP)
    try:
        raw = reduce_isp(path,files)
    except Exception:
        if (path/'reduce.log').exists():
            print((path/'reduce.log').read_text()[-2500:],flush=True)
        raise
    assert 'lab' in raw and 'ep' in raw
    # Both the chord and gauge inputs use twice the physical color weight.
    return f'({raw})/2',meta


def process(task):
    root,key = task
    try:
        assert resource.getrlimit(resource.RLIMIT_AS)[1]==3*guard.GIB
        resource.setrlimit(resource.RLIMIT_FSIZE,(guard.GIB,guard.GIB))
        if shutil.disk_usage(root).free < 5*guard.GIB:
            raise OSError('low scratch space')
        path = root/key
        path.mkdir()
        print('start',key,flush=True)
        raw,meta = compute(path,key)
        (root/f'{key}.json').write_text(json.dumps([raw,meta]))
        shutil.rmtree(path)
        print('done',key,flush=True)
        return True
    except Exception:
        traceback.print_exc()
        return False


if __name__ == '__main__':
    assert __debug__
    guard.WORKER = 3*guard.GIB
    with open(__file__,'rb') as lock, TemporaryDirectory(prefix='dis-lower-') as tmp:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        root = Path(tmp)
        print('headroom GiB',round(guard.headroom()/guard.GIB,2),flush=True)
        if not guard._run(process,[(root,k) for k in KEYS],1):
            raise RuntimeError('incomplete DIS reduction')
        raw,meta = {},{}
        for k in KEYS:
            raw[k],meta[k] = json.loads((root/f'{k}.json').read_bytes())
        OUT.mkdir(parents=True,exist_ok=True)
        for f,x in [('sources',meta),('raw',raw)]:
            path = OUT/f'{f}.json'
            path.with_suffix('.new').write_text(json.dumps(x,sort_keys=True,indent=1)+'\n')
            path.with_suffix('.new').replace(path)
