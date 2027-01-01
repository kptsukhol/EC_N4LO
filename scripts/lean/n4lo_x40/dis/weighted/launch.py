"""Run at most two weighted reductions alongside a single 8 GiB FORM worker."""
import fcntl
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import memory_guard as guard


def worker(task):
    root, key, top = task
    ref = HERE.parents[4]/'local/cache/n4lo_x40/dis/fast'/key/(top+'.json')
    if ref.exists() and not (root/key/top).exists():
        print('already covered by FORCER', key, top, flush=True)
        return True
    with (root/f'{key}-{top}-reduce.log').open('a') as log:
        ret = subprocess.run(['/usr/bin/time','-v',sys.executable,'-Bu',HERE/'reduce.py',root,key+'/'+top],
                             stdout=log, stderr=subprocess.STDOUT)
    print(key,top,'exit',ret.returncode,flush=True)
    return ret.returncode == 0


if __name__ == '__main__':
    assert __debug__
    root = Path(sys.argv[1]).resolve(strict=True)
    tasks = [(root,*s.split('/')) for s in sys.argv[2:]]
    assert tasks and len(set(tasks)) == len(tasks)
    assert all(k in ('4q','4g') and t.startswith('M') and t.isalnum() for _,k,t in tasks)
    os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    with open(__file__) as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        # Reserve the entire FORM allocation even when it is idle. The 20/5
        # GiB thresholds leave 7 GiB for this pair of single-core workers.
        guard.WORKER = (guard.START - guard.RESERVE - guard.WORKER)//2
        assert guard.WORKER >= 3500000000
        sys.exit(0 if guard._run(worker,tasks,2) else 1)
