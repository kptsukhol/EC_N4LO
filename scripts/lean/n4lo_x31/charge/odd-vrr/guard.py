"""Run a serial source or verification with sibling-aware memory thresholds."""
import os, sys, subprocess, time
from pathlib import Path
sys.path.insert(0,str(Path(os.environ.get('EC_HOME',Path.home()/'EC_N4LO'))/'scripts/lean/n4lo_x40/dis'))
import memory_guard as mg
mg.WORKER=1400*1024*1024
def process(task):
    return subprocess.run([sys.executable,'-B',*task],env=dict(os.environ,
        OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')).returncode==0
if __name__=='__main__':
    print('spare GiB',round(mg.headroom()/mg.GIB,2),flush=True)
    sys.exit(0 if mg.run(process,[sys.argv[1:]],1) else 1)
