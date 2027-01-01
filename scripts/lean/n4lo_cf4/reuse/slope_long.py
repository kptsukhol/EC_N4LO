"""Use the first field's denominator to size the other two, keeping six test terms."""
import os,sys
from pathlib import Path
from slope_batch import field,finish,fit,normalize,read,CONTROL,PRIMES,WORK
from reconstruct import label,replay

def depth(first):
    first['normalized']=normalize(first)
    pairs=fit(first)
    assert pairs and all(pair for _,_,pair in pairs)
    required=max(len(a)+len(b)+5 for _,_,(a,b) in pairs)
    assert required<=first['N'],required
    short=max(32,8*((max(len(a) for _,_,(a,b) in pairs)+6+7)//8))
    assert short<=first['N']
    return short

def confirm_first(saved,long):
    # The saved 64 orders can determine a fit with no orders left to test.
    # Use the independently fitted longer field to predict its denominator.
    first=read(saved)
    first['normalized']=normalize(first)
    def fitted(rec):
        return {label(m,k):pair for m,k,pair in fit(rec)}
    predicted=dict(replay(first,fitted(long),long['p']))
    assert predicted==fitted(first)

if __name__=='__main__':
    _,mode,solver,workers,gid=sys.argv
    solver=Path(solver).resolve(strict=True)
    workers,gid=int(workers),int(gid)
    assert __debug__ and mode=='run' and gid in (4,8,9) and 1<=workers<=len(os.sched_getaffinity(0))
    control=field(gid,CONTROL,1,workers,solver)
    files=[]
    if (WORK/f'sums/{gid}/{PRIMES[0]}_819781_64.json').is_file():
        files.append(field(gid,PRIMES[0],64,workers,solver))
    files.append(field(gid,PRIMES[len(files)],80,workers,solver))
    long=read(files[-1])
    short=depth(long)
    if len(files)==2:
        confirm_first(files[0],long)
    print('replay orders',short,flush=True)
    files.extend(field(gid,p,short,workers,solver) for p in PRIMES[len(files):])
    finish(gid,files,control)
