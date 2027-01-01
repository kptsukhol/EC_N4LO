"""Incremental extension of the signed native VRR reductions to additional colors."""
from argparse import ArgumentParser
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import fcntl
from hashlib import sha256
import json
import lzma
import os
from pathlib import Path
import queue
import shutil
from tempfile import TemporaryDirectory
import time

import batch
from .collect import add, identify, parse_head, rules
from . import native
from .native import orbit, split
from .replay import ARCHIVE, INPUTS, OUTPUTS, restore, summary

ROOT=Path('/tmp/x31-color/extra')
EXTRA=ARCHIVE.with_name('extra.json.xz')


@lru_cache(1)
def published():
    return native.load(ARCHIVE)


def load(root=ROOT):
    """Return all completed reductions. Resolve cross-project and original children."""
    root=Path(root)
    if root.is_file():
        with lzma.open(root,'rt') as f:
            return verify(json.load(f))
    known = published().copy()
    additional = native.load(root)
    if known.keys() & additional.keys():
        raise ValueError('overlap with published targets')
    known.update(additional)
    changed=True
    while changed:
        changed=False
        for row in additional.values():
            for k in list(row):
                child=resolve(k,known)
                if child is None or any(v.startswith('native') for v in child):
                    continue
                a,b=row.pop(k)
                for name,(p,q) in child.items():
                    add(row,name,a*p,b*q)
                changed=True
    return known


def resolve(key,known):
    if not key.startswith('native'):
        return None
    row=known.get(orbit(key))
    if row is None:
        row=native.pair_sum(key,known)
    return row


def substitute(weights,root=ROOT,known=None):
    """Apply signed polynomial pairs in d. Unknown terms are left literal."""
    if known is None:
        known=load(root)
    result={}
    for name,(a,b) in weights.items():
        row=resolve(name,known)
        if row is None:
            add(result,name,a,b)
        else:
            for key,(p,q) in row.items():
                add(result,key,a*p,b*q)
    return result


def ready(path):
    try:
        return json.loads((path/'status.json').read_text())['exported']
    except (FileNotFoundError,json.JSONDecodeError):
        return False


@lru_cache(None)
def terms(path):
    g=json.loads((path/'group.json').read_text())
    src=g['source']
    props=tuple(map(tuple,src['den']+src['extra']))
    targets=list(map(parse_head,(path/'targets').read_text().splitlines()))
    assert g['n']==4 and len(props)==10
    assert targets==[(1,)*4+tuple(item['pow'])+tuple(-i for i in p)
        for item in [src]+g.get('also',[]) for p,_ in item['terms']]
    assert 'unreduced integrals: 0.' in (path/'run.log').read_text()
    masters={nu for row in rules(path,targets).values() for nu in row}
    return {identify(4,props,nu)[0] for nu in masters}


def scan(root):
    keys=set()
    counts={}
    for stage in ('first','second'):
        area=root.parent/stage/'vrun'
        try:
            plan=json.loads((area/'plan.json').read_text())
        except (FileNotFoundError,json.JSONDecodeError):
            continue
        count=0
        for ids in plan:
            project=area/str(ids[0])
            if not ready(project):
                project=area.parent/'repair'/'vrun'/str(ids[0])
            if ready(project):
                keys.update(terms(project))
                count+=1
        counts[stage]=[count,len(plan)]
    if (root/'needed.json').exists():
        try:
            keys.update(json.loads((root/'needed.json').read_text()))
        except json.JSONDecodeError:
            pass
    return sorted(k for k in keys if k.startswith('native')),counts


def verify(data):
    """Rebuild each signed index list and compare every coefficient in d."""
    if data['base'] != sha256(ARCHIVE.read_bytes()).hexdigest():
        raise ValueError('changed base archive')
    with TemporaryDirectory() as tmp:
        root=Path(tmp)
        restore(dict(projects=data['projects'],rows={}),root)
        rows=load(root)
        if summary(data['rows'],rows)!=data['rows']:
            raise ValueError('extra coefficients differ')
    return rows


def record(root,out):
    selected=sorted(f.parent for f in root.glob('*/status.json') if ready(f.parent))
    known=load(root)
    projects={}
    keys=set()
    for folder in selected:
        labels=json.loads((folder/'group.json').read_text())
        if not all(orbit(k) in known for k in labels):
            raise ValueError(f'unreduced targets at {folder}')
        keys.update(labels)
        projects[folder.name]={f:(folder/f).read_text() for f in INPUTS+OUTPUTS
                               if f!='prefer' or (folder/f).exists()}
    if not projects:
        raise ValueError('no exports')
    data=dict(base=sha256(ARCHIVE.read_bytes()).hexdigest(),
              projects=projects,rows=summary(keys,known))
    verify(data)
    encoded=lzma.compress(json.dumps(data,sort_keys=True,separators=(',',':')).encode())
    tmp=out.with_suffix('.tmp')
    tmp.write_bytes(encoded)
    tmp.replace(out)
    print(len(keys),'extra targets',len(projects),'projects',len(encoded),'bytes')


def plan(root):
    known=load(root)
    inputs,counts=scan(root)
    children=sorted({k for row in known.values() for k in row if k.startswith('native')})
    submitted={orbit(k) for f in root.glob('*/group.json') for k in json.loads(f.read_text())}
    unavailable={k for k in inputs+children if resolve(k,known) is None}
    groups=defaultdict(list)
    for key in sorted(unavailable):
        sig=orbit(key)
        if sig not in submitted:
            groups[split(key)[:2]].append(key)
            submitted.add(sig)
    print(counts,'sources',len(inputs),'published',sum(orbit(k) in published() for k in inputs),
          'unmapped',len(unavailable),'children',len(children),'new orbits',sum(map(len,groups.values())),
          'projects',len(groups),flush=True)
    return list(groups.values()),sorted(unavailable)


def submit(root,groups,cpus):
    q=queue.Queue()
    for keys in groups:
        q.put_nowait(keys)

    def worker(cpu):
        while True:
            try:
                keys=q.get_nowait()
            except queue.Empty:
                return
            if shutil.disk_usage(root).free < 14*2**30:
                raise OSError('insufficient scratch space')
            label=sha256(json.dumps(keys).encode()).hexdigest()[:16]
            out=root/label
            native.prepare(out,keys)
            batch.execute(out,[label],cpu)

    with ThreadPoolExecutor(len(cpus)) as pool:
        list(pool.map(worker,cpus))


def finished(root):
    for stage in ('first','second'):
        area=root.parent/stage/'vrun'
        try:
            ids=json.loads((area/'plan.json').read_text())
        except (FileNotFoundError,json.JSONDecodeError):
            return False
        for group in ids:
            name=str(group[0])
            if not (ready(area/name) or ready(area.parent/'repair'/'vrun'/name)):
                return False
    return True


def run(root,cpus,watch=0,finish=False):
    if not cpus or len(set(cpus))!=len(cpus) or not set(cpus)<=os.sched_getaffinity(0):
        raise ValueError(cpus)
    root.mkdir(parents=True,exist_ok=True)
    deadline=time.monotonic()+watch
    with (root/'supervisor.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        while True:
            done=finish and finished(root)
            groups,missing=plan(root)
            if groups:
                submit(root,groups,cpus)
                continue
            if done or time.monotonic()>=deadline:
                if finish and not missing:
                    record(root,root/'latest.json.xz')
                return int(bool(missing) or (finish and not done))
            time.sleep(min(45,max(0,deadline-time.monotonic())))


def test():
    """Exercise incomplete exports, the scheduler lock, old rows and duplicate keys."""
    with lzma.open(ARCHIVE,'rt') as f:
        key=next(iter(json.load(f)['rows']))
    n,props,nu=split(key)
    # Keep the active routing and choose a new cut power outside the input set.
    nu=(17,)+nu[1:]
    def literal(ps,powers):
        return 'native'+json.dumps([n,ps,powers],separators=(',',':'))
    other=literal(props,nu)
    alias=literal(props[::-1],nu[:n]+nu[n:][::-1])
    assert other!=alias and orbit(other)==orbit(alias)
    with TemporaryDirectory() as tmp:
        root=Path(tmp)/'extra'
        pending=root/'job'
        pending.mkdir(parents=True)
        (root/'needed.json').write_text(json.dumps([key,alias,other]))
        (pending/'status.json').write_text('{"exported"')
        groups,missing=plan(root)
        assert len(groups)==len(groups[0])==1 and set(missing)=={other,alias}
        (pending/'group.json').write_text(json.dumps([other]))
        assert plan(root)[0]==[]
        assert not ready(pending) and orbit(other) not in load(root)
        with (root/'supervisor.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            try:
                run(root,[min(os.sched_getaffinity(0))])
            except BlockingIOError:
                pass
            else:
                raise ValueError('second supervisor acquired lock')
    print('PASS pending status, exclusive launch, published and duplicate orbits')


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=ROOT)
    p.add_argument('--cpus',default='18,19')
    p.add_argument('--watch',type=int,default=0)
    p.add_argument('--finish',action='store_true',help='stop on full primary coverage, write scratch replay')
    group=p.add_mutually_exclusive_group()
    group.add_argument('--plan',action='store_true')
    group.add_argument('--record',nargs='?',const=EXTRA,type=Path)
    group.add_argument('--verify',nargs='?',const=EXTRA,type=Path)
    group.add_argument('--test',action='store_true')
    args=p.parse_args()
    if args.test:
        test()
    elif args.plan:
        plan(args.root)
    elif args.record:
        record(args.root,args.record)
    elif args.verify:
        print(len(load(args.verify)),'verified orbits including original archive')
    else:
        raise SystemExit(run(args.root,list(map(int,args.cpus.split(','))),args.watch,args.finish))
