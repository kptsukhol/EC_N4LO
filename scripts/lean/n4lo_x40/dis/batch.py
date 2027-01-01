"""Compute one independently replayable sum per (order, target, propagator family)."""
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import json
import sys
import shutil
import traceback
import time

from forward import base, numerator
from forcer.backend import route,run


def jobs(key):
    n,t=int(key[0]),key[1]
    by=defaultdict(list)
    for j,seq,edges,photons in base(n,t):
        r=route(list(dict.fromkeys(edges))+photons)
        by[r.topology].append((j,seq,edges,photons))
    return by


def direct(rows,key,path):
    table=numerator(rows,key[1],path)
    expr='+\n'.join(route(v['vectors']).trace(v['trace'],len(rows[0][3])) for v in table.values())
    return run(path,{'forward':expr})['forward']


def compute(args):
    root,key,topo,rows=args
    start=time.monotonic()
    out=root/key/(topo+'.json')
    ids=[row[0] for row in rows]
    fingerprint=sha256(json.dumps(rows).encode()).hexdigest()
    if out.exists():
        data=json.loads(out.read_text())
        assert (data['ids'],data['source'])==(ids,fingerprint)
        return
    print('start', key,topo,len(rows),flush=True)
    path=out.with_suffix('')
    path.mkdir(parents=True,exist_ok=True)
    if root.name=='direct':
        ans=direct(rows,key,path)
    else:
        from compact import generate
        from forcer.packed import reduce_isp
        if shutil.disk_usage(path).free < 5*2**30:
            raise OSError("low scratch space")
        file=generate(rows,key,topo,path)
        print("ibp",key,topo,file.stat().st_size,flush=True)
        ans=reduce_isp(path,{topo:file}) if file.stat().st_size else "0"
    data=dict(ids=ids,source=fingerprint,raw=ans)
    out.with_suffix('.new').write_text(json.dumps(data)+'\n')
    out.with_suffix('.new').replace(out)
    if root.name!='direct':
        file.unlink()
    print('done',key,topo,round(time.monotonic()-start,2),flush=True)


def process(arg):
    try:
        compute(arg)
        return True
    except Exception:
        print('error',arg[1],arg[2],traceback.format_exc(),flush=True)
        return False


if __name__=='__main__':
    from memory_guard import run as guarded
    assert __debug__
    root=Path(sys.argv[1]).resolve()
    todo=[]
    tables={k[:2]:jobs(k[:2]) for k in set(arg[:2] for arg in sys.argv[3:])}
    for arg in sys.argv[3:]:
        key,_,name=arg.partition(':')
        table=tables[key]
        for topo in ([name] if name else table):
            todo.append((root,key,topo,table[topo]))
    assert len({(key,topo) for _,key,topo,_ in todo})==len(todo)
    pending=[]
    for task in todo:
        _,key,topo,_=task
        if (root/key/(topo+'.json')).exists():
            compute(task)  # Check existing source IDs even when admission is closed.
        else:
            pending.append(task)
    sys.exit(0 if guarded(process,pending,int(sys.argv[2])) else 1)
