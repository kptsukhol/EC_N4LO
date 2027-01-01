"""Share same-topology pins and close every foreign RHS before exporting a batch."""
from pathlib import Path
import sys,time,traceback,json
import reduce,repair
from integrate import collect
from reduce import guard

BATCHES={
 'chords':[[35,37,38,39],[36,32,33,34],[30,24,25,26],[31,27,28,29],list(range(40,49)),list(range(49,52))],
 'cubic':[[58,52,53],[59,54,55],[60,56,57],[61,62,63],list(range(64,68))],
 'gluons':[[72,71],[68,69,74,75],[77,81],[70,73,76,78,79,80,82,83,84]],
}


def run(name,wait=False):
    wd=Path(name)
    label=wd.parent.name
    groups=BATCHES[label]
    gs=json.loads(Path(label+'.json').read_bytes())
    assert set(gs)=={f'v{i:03d}' for i in sum(groups,[])}
    keys=[f'v{i:03d}' for i in groups[int(wd.name)]]
    if wait:
        t=time.monotonic()
        while not (wd/'success').exists():
            log=(wd/'reduce.log').read_bytes()[-500:]
            if b'terminated by signal' in log or b'exited with non-zero' in log or time.monotonic()-t>2000:
                raise RuntimeError(f'Missing result of {name}')
            time.sleep(2)
    else:
        reduce.args=reduce.argparse.Namespace(extra=0)
        reduce.graphs=gs
        assert reduce.worker((wd,keys))
    reduce.args=reduce.argparse.Namespace(extra=1)
    for job in repair.plan(wd):
        assert repair.worker(job)
    group=collect(wd,gs)
    assert list(group['rows'])==keys
    tmp=wd/'reduced.tmp'
    tmp.write_text(json.dumps(group,indent=1))
    tmp.replace(wd/'reduced.json')
    print('Verified',name,len(keys),sum(g['count'] for g in group['rows'].values()),flush=True)


def process(lane):
    try:
        for name in lane:
            run(name.lstrip(':'),name.startswith(':'))
        return True
    except Exception:
        traceback.print_exc()
        return False


if __name__=='__main__':
    assert __debug__
    tasks=[s.split(',') for s in sys.argv[1:]]
    names=[x.lstrip(':') for t in tasks for x in t]
    assert len(set(names))==len(names) and 0<len(tasks)<=3
    guard.WORKER=4*guard.GIB
    sys.exit(0 if guard._run(process,tasks,len(tasks)) else 1)
