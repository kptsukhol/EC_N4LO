"""Run one local process group under the EC 20/5 guard."""
from pathlib import Path
import os,sys,subprocess,signal,time
home=Path(os.environ.get('EC_HOME',Path.home()/'EC_N4LO'))
sys.path.insert(0,str(home/'scripts/lean/n4lo_x40/dis'))
import memory_guard as guard
G=guard.GIB
assert (guard.START,guard.RESERVE)==(20*G,5*G)
os.environ.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',OMP_THREAD_LIMIT='1',MALLOC_ARENA_MAX='2',KMP_STACKSIZE='2M',PYTHONDONTWRITEBYTECODE='1')
os.sched_setaffinity(0,sorted(os.sched_getaffinity(0))[-2:])
if guard.headroom()<20*G:sys.exit('insufficient account headroom')
p=subprocess.Popen(sys.argv[1:],start_new_session=True)
# The pure-color Kira back substitution used 2518 MiB on the production run.
limit=(4096 if Path(sys.argv[1]).name=='kira' else 1950)*2**20
peak=0
try:
    while p.poll() is None:
        try:
            rss=sum(int((Path("/proc")/pid/"statm").read_text().split()[1])*4096 for pid in [str(p.pid)]+Path(f"/proc/{p.pid}/task/{p.pid}/children").read_text().split())
        except (FileNotFoundError, ProcessLookupError):continue
        peak=max(peak,rss)
        if rss>limit or guard.headroom()<5*G:sys.exit('memory guard stop')
        time.sleep(.2)
finally:
    if p.poll() is None:
        os.killpg(p.pid,signal.SIGKILL)
        p.wait()
    print('peak group MiB',round(peak/2**20),file=sys.stderr)
sys.exit(p.returncode)
