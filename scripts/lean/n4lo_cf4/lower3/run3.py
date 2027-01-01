"""Collect all charts of one or multiple compatible Taylor bubble outputs."""
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
import json
import os
from pathlib import Path
import subprocess
import sys

from collect import collect,sha

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'reduce'))
from run import inspect


def check_saved(path,expected):
    saved=json.loads(path.read_bytes())
    if saved!=expected:
        changed=sorted(k for k in saved.keys()|expected.keys()
                       if k not in saved or k not in expected or saved[k]!=expected[k])
        raise ValueError(f'{path} has incompatible solver settings {changed}')


def check_inputs(registry,route,binary,root,*,create=False):
    signature=root/'identity.json'
    if not create and not signature.exists():return
    sig=dict(registry=sha(registry),route=sha(route),solver=sha(binary))
    if signature.exists():check_saved(signature,sig)
    elif create:signature.write_text(json.dumps(sig,indent=1)+'\n')
    return sig


def run(registry,route,binary,workers,root,dirs,*,direct_fields=None):
    assert __debug__ and 1<=workers<=40
    assert len(set(dirs))==len(dirs) and not os.getenv('LOWER3_GIDS')
    parents={}
    inputs=defaultdict(list)
    if dirs:
        assert direct_fields is None
        p,d,n=map(int,(dirs[0]/'done').read_text().split()[1:4])
    else:
        assert direct_fields is not None
        p,d,n=direct_fields
    for path in dirs:
        info=inspect(path,p,d,n)
        assert info['path'] not in parents
        parents[info['path']]=info
        for name in info['lower']:inputs[int(Path(name).stem)].append(path/name)
    root.mkdir(exist_ok=True,parents=True)
    job=root/f'{p}_{d}_{n}'
    job.mkdir(exist_ok=True)
    cache=root/'selections'
    cache.mkdir(exist_ok=True)
    sig=check_inputs(registry,route,binary,root,create=True)
    ordered=sorted(inputs,key=lambda i:-sum(f.stat().st_size for f in inputs[i]))
    limit=int(os.getenv('LOWER3_BYTES','8000000000'))
    assert limit>0
    print(p,d,n,len(dirs),'parents',len(ordered),'groups',flush=True)

    def reduce(gid):
        paths=inputs[gid]
        raw=job/f'{gid}.out'
        log=job/f'{gid}.log'
        done=job/f'{gid}.done'
        sources={str(path):sha(path) for path in paths}
        if done.exists():
            old=json.loads(done.read_text())
            assert old['sources']==sources and old['output']==sha(raw)
            return old
        args=['/usr/bin/time','-f','%U %M','prlimit','--core=0',f'--as={limit}',binary,
              route,str(p),str(d),str(n),raw,cache,*paths]
        with log.open('wb') as emit:proc=subprocess.run(args,stdout=emit,stderr=emit)
        if proc.returncode:
            print('failed',gid,str(log),log.read_text()[-500:],flush=True)
            return
        cpu,kb=log.read_text().splitlines()[-1].split()
        assert all(int(line.split()[0])==gid for line in raw.read_text().splitlines())
        rec=dict(sources=sources,output=sha(raw),cpu=float(cpu),peak_kb=int(kb))
        done.write_text(json.dumps(rec,indent=1)+'\n')
        print('done',gid,cpu,kb,flush=True)
        return rec

    with ThreadPoolExecutor(workers) as pool:
        results=dict(zip(ordered,pool.map(reduce,ordered),strict=True))
    failures=[gid for gid in ordered if not results[gid]]
    if failures:raise RuntimeError(failures)
    (job/'inputs.json').write_text(json.dumps(dict(**sig,parents=parents,results=results),indent=1)+'\n')
    files=[job/f'{i}.out' for i in sorted(ordered)]
    result=collect(registry,files,p,d,n)
    result['input_sha256']=sha(job/'inputs.json')
    result['cpu']=sum(x['cpu'] for x in results.values())
    result['peak_kb']=max((x['peak_kb'] for x in results.values()),default=0)
    out=job/'normalized.json'
    out.write_text(json.dumps(result,separators=(',',':'))+'\n')
    print(out,result['terms'],len(result['normalized']),round(result['cpu'],2),result['peak_kb'])


if __name__=='__main__':
    registry,route,binary,workers,root,*dirs=sys.argv[1:]
    run(Path(registry),Path(route),Path(binary),int(workers),Path(root),[Path(x).resolve() for x in dirs])
