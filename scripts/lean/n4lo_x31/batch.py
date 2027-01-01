"""Run one single-thread Kira process per allocated CPU and share equal sectors."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import queue
import shutil
import subprocess
import sys
import time

from cut_kira import write


def jobs(data,omit):
    groups=defaultdict(list)
    for i,g in enumerate(data):
        if i not in omit:
            groups[tuple(map(tuple,g['den']))].append(i)
    return sorted(groups.values(), key=lambda idx: (-len(data[idx[0]]['den']),idx))


def solve(path,data,ids,cpu,gib=6):
    g,*also=[data[i] for i in ids]
    t=len(g['den'])
    n=14-t-len(g['extra'])
    dots=max(sum(data[i]['pow'])-t for i in ids)
    rank=max(sum(p) for i in ids for p,c in data[i]['terms'])
    windows=[(dots,max(1,rank)),(dots+1,1)]
    write(path,n,g,windows,min(9,n+t-max(1,rank)+1),also)
    execute(path,ids,cpu,gib)


def execute(path,ids,cpu,gib=6):
    env=dict(os.environ,FERMATPATH=str(Path.home()/'programs/fermat/ferl64/fer64'),
             OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    cmd=['taskset','-c',str(cpu),'prlimit',f'--as={gib*2**30}','--',
         'timeout','-k','5','1200',str(Path.home()/'programs/kira-3.1/bin/kira'),
         '--parallel=1','jobs.yaml']
    start=time.monotonic()
    with (path/'run.log').open('w') as log:
        rc=subprocess.run(cmd,cwd=path,env=env,stdout=log,stderr=subprocess.STDOUT).returncode
    ok=(rc==0 and 'unreduced integrals: 0.' in (path/'run.log').read_text()
        and (path/'results/ps/kira_targets.m').is_file())
    record=dict(ids=ids,rc=rc,cpu=cpu,exported=ok,elapsed=round(time.monotonic()-start,2))
    (path/'status.json').write_text(json.dumps(record)+'\n')
    print(path.name,record,flush=True)


def run(root,data,plan,cpus,gib=6):
    if not cpus or not set(cpus)<=os.sched_getaffinity(0) or len(set(cpus))!=len(cpus):
        raise ValueError(cpus)
    root.mkdir(parents=True)
    (root/'plan.json').write_text(json.dumps(plan)+'\n')
    tasks=queue.Queue()
    for ids in plan: tasks.put_nowait(ids)
    def worker(cpu):
        while True:
            if shutil.disk_usage(root).free < 14*2**30:
                raise OSError("insufficient scratch space")
            try: ids=tasks.get_nowait()
            except queue.Empty: return
            solve(root/str(ids[0]),data,ids,cpu,gib)
    with ThreadPoolExecutor(len(cpus)) as pool:
        list(pool.map(worker,cpus))
    failed=[ids for ids in plan if not json.loads((root/str(ids[0])/'status.json').read_text())['exported']]
    print('Kira exports',len(plan)-len(failed),'of',len(plan),'failed',failed,flush=True)
    return int(bool(failed))


def retry(work,cpu,gib):
    """Re-run memory failures in fresh directories. Skip already scheduled retries."""
    data=json.loads(work.with_suffix('.json').read_text())
    root=work/'repair/vrun'
    root.mkdir(parents=True,exist_ok=True)
    reserved=json.loads((root/'plan.json').read_text()) if (root/'plan.json').exists() else []
    assert cpu in os.sched_getaffinity(0)
    for ids in json.loads((work/'vrun/plan.json').read_text()):
        old=work/'vrun'/str(ids[0])
        path=root/old.name
        if ids in reserved or path.exists() or not (old/'status.json').exists():
            continue
        state=json.loads((old/'status.json').read_text())
        if state['exported'] or 'std::bad_alloc' not in (old/'run.log').read_text():
            continue
        assert ids==state['ids']
        if shutil.disk_usage(root).free<14*2**30:
            raise OSError("insufficient scratch space")
        solve(path,data,ids,cpu,gib)
        if not json.loads((path/'status.json').read_text())['exported']:
            raise ValueError(f'failed retry at {path}')


if __name__=='__main__':
    if sys.argv[1]=='retry':
        sys.exit(retry(Path(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])))
    data=json.loads(Path(sys.argv[1]).read_text())
    omit=set(json.loads(Path(sys.argv[2]).read_text()))
    plan=jobs(data,omit)
    assert sorted([i for ids in plan for i in ids]+list(omit))==list(range(len(data)))
    sys.exit(run(Path(sys.argv[3]),data,plan,list(map(int,sys.argv[4].split(','))),
                 int(sys.argv[5]) if len(sys.argv)>5 else 6))
