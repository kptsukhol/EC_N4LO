"""Account-aware supervisor for the three-way generic-d exchange calculation."""
import os,sys,subprocess
from pathlib import Path
sys.path.insert(0,str(Path(os.environ.get('EC_HOME',Path.home()/'EC_N4LO'))/'scripts/lean/n4lo_x40/dis'))
import memory_guard as mg
assert (mg.START,mg.RESERVE)==(20*mg.GIB,5*mg.GIB)
def process(task):
    return subprocess.run([sys.executable,'-B',*task],env=dict(os.environ,
        OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')).returncode==0
if __name__=='__main__':
    print('spare GiB',round(mg.headroom()/mg.GIB,2),flush=True)
    work,=sys.argv[1:]
    todo=[['odd_pairs.py',work,str(j)] for j in range(0,184,8)]
    mg.WORKER=950*1024**2
    if not mg.run(process,todo,3):sys.exit(1)
    mg.WORKER=2*mg.GIB
    for script in ['odd_pairs.py','verify_odd_pairs.py']:
        if not mg.run(process,[[script,work]],1):sys.exit(1)
