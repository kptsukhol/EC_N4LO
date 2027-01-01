from inspect_pilot import tests
from odd_vrr import *
def process(t):
    return tests(t) if len(t)==1 else packet(t)
if __name__=='__main__':
    assert __debug__ and guard.START==20*guard.GIB and guard.RESERVE==5*guard.GIB
    guard.WORKER=720<<20
    if guard.headroom()<guard.START:raise MemoryError('under 20 GiB')
    out=Path(sys.argv[1]).resolve()
    raw=physical(out)
    tasks=[(Path(sys.argv[2]).resolve(),)]+batches(out,raw,False)
    raise SystemExit(0 if guard.run(process,tasks,7) else 1)
