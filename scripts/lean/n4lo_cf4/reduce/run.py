"""Restartable local Taylor reduction. One independent worker per shifted chart."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import file_digest
import fcntl
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tempfile
import time


def sha(path):
    with path.open('rb') as f:
        return file_digest(f,'sha256').hexdigest()


def shift_signature():
    if not os.getenv('CF4_SHIFT'):return {}
    return {key:sha(Path(os.environ[key])) for key in ('CF4_SHIFT','CF4_PREPARE')}


def packed_rows(path,fields,expected):
    with path.open('rb') as f:
        tag,p,d,n,mask,rows=struct.unpack('<8s4iQ',f.read(32))
    assert tag==b'CF4PACK1' and [p,d,n]==fields and 32<=n<=128
    assert mask==expected and 0<mask<16384
    assert rows>0 and path.stat().st_size>=32+12+24*rows
    return rows


def inspect(folder,p,d,n):
    path,prime,center,depth,raw,kept,mast,tail=(folder/'done').read_text().split()
    assert (int(prime),int(center),int(depth))==(p,d,n)
    cols=24+4*n
    counts={}
    for f in sorted(folder.iterdir()):
        if f.name=='done':continue
        if f.suffix=='.z':
            assert f.stem==str(int(f.stem)) and f.stem not in counts
            num=packed_rows(f,[p,d,n],int(f.stem)+1)
        else:
            assert f.name=='master' or f.name.isdigit()
            num,rem=divmod(f.stat().st_size,cols)
            assert not rem
        counts[f.name]=num
    assert counts.pop('master')==int(mast) and sum(counts.values())==int(tail)
    # A child group can be entirely scaleless after the tensor contraction.
    assert int(raw)>0 and 0<=int(kept)<=int(raw)
    assert int(kept) or not (int(mast) or int(tail))
    return dict(path=path,raw=int(raw),kept=int(kept),master=int(mast),lower=counts)


def run(src,dest,exe,workers,p,d,n,keys):
    assert __debug__ and 0<workers<=40 and len(set(keys))==len(keys)
    assert 0<d<p<(1<<30) and 0<n<=128
    source=json.loads((src/'done.json').read_text())
    dest.mkdir(exist_ok=True,parents=True)
    ident=dict(binary=sha(exe),registry=sha(src/'registry.json'),**shift_signature())
    cap=int(os.environ.get('CF4_MIB',12288))*2**20
    account=Path(f'/sys/fs/cgroup/user.slice/user-{os.getuid()}.slice')
    def job(key):
        assert key in source
        parent=dest/key
        parent.mkdir(exist_ok=True)
        with (parent/'lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            sig=dict(**ident,source=sha(src/(key+'.txt')),plan=sha(src/(key+'.route')))
            assert sig['source']==source[key]['output']
            bind=parent/'input.json'
            if bind.exists():
                assert json.loads(bind.read_text())==sig
            else:
                bind.write_text(json.dumps(sig,indent=1)+'\n')
            for ext in ('txt','route'):
                name=key+'.'+ext
                if not (parent/name).exists():(parent/name).symlink_to(src/name)
                assert (parent/name).resolve()==(src/name).resolve()
            name=f'{p}_{d}_{n}'
            done=parent/name
            record=parent/(name+'.json')
            if done.exists():
                assert json.loads(record.read_text())['output']==inspect(done,p,d,n)
                return
            if shutil.disk_usage(parent).free<100*2**30:raise RuntimeError('low scratch space')
            # A host-wide free(1) reading misses the per-user cgroup ceiling.
            if (account/'memory.max').exists():
                limit=(account/'memory.max').read_text().strip()
                if limit!='max':
                    threshold=int(limit)-cap-12*2**30
                    assert threshold>0
                    while True:
                        usage=dict(line.split() for line in (account/'memory.stat').read_text().splitlines())
                        if sum(int(usage[k]) for k in ['anon','kernel','shmem'])<threshold:break
                        time.sleep(30)
            attempt=Path(tempfile.mkdtemp(dir=parent,prefix=name+'.'))
            log=attempt/'job.log'
            cmd=['/usr/bin/time','-f','%U %M','prlimit','--core=0',f'--as={cap}',exe,
                 parent/key,str(p),str(d),str(n),attempt/'data']
            with log.open('wb') as out:
                proc=subprocess.run(cmd,stdout=out,stderr=subprocess.STDOUT)
            if proc.returncode:
                print('FAILED',key,log,log.read_text()[-400:],flush=True)
                return key
            result=inspect(attempt/'data',p,d,n)
            cpu,kb=log.read_text().splitlines()[-1].split()
            rec=dict(**sig,output=result,cpu=float(cpu),peak_kb=int(kb),log=str(log))
            record.write_text(json.dumps(rec,indent=1)+'\n')
            (attempt/'data').rename(done)
            print('done',key,cpu,kb,result['master'],sum(result['lower'].values()),flush=True)
    with ThreadPoolExecutor(workers) as pool:
        failures=[k for k in pool.map(job,keys) if k]
    if failures:raise RuntimeError(failures)


if __name__=='__main__':
    src,dest,exe,workers,p,d,n,*keys=sys.argv[1:]
    run(Path(src).resolve(),Path(dest).resolve(),Path(exe).resolve(),*map(int,(workers,p,d,n)),keys)
