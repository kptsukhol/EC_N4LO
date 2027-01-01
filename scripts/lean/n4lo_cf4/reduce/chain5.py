"""Run weighted five-loop reductions from native zstd sources to four-loop charts.

CF4_Q_WORKERS limits concurrent factor.py subprocesses at a single level.
The default is one. Each process retains its own CF4_MIB memory limit.
CF4_TOP_CACHE supplies projected 14-, 13- or 12-line quotients only after
the full merged inputs match. CF4_Q12_CACHE can place 12-line fields on
a second disk with separate direct.json reports.
"""
from collections import defaultdict
import fcntl
from contextlib import nullcontext
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tempfile

import numpy as np
from cuts import Shared
import p46
from run import packed_rows,sha

HERE=Path(__file__).resolve().parent


def split(db,sid,src,dst,p,n,family=None,mask=None,digest=None):
    """Separate verified master rows from all their strict pinches."""
    sector=db.sectors[sid]
    if family is not None:
        sys.path.insert(0,str(HERE.parent/'nonplanar'))
        from native_chart import labels as native_labels
        labels=native_labels(db,sid,family,mask)
    else:
        mask=sum(1<<(i-1) for i in sector['slots'])
        labels={tuple(k):i for i,k in db.by_sector[sid]}
        if sid==p46.SID:
            assert not labels and sector['family']==p46.FID
            labels[p46.CORNER]=0
    terms={}
    # NumPy 1.x treats integer shape 1 as a scalar at the control point.
    fmt=np.dtype([('nu','i1',20),('v','<i4',(n,))])
    assert src.stat().st_size%fmt.itemsize==0
    # factor.cpp appends the masters after the last pinch. For our private
    # temporary output verify this ordering and trim just the short trailer.
    inplace=src==dst
    with src.open('rb') as f,(nullcontext() if inplace else dst.open('xb')) as g:
        while len(data:=np.fromfile(f,dtype=fmt,count=1<<16)):
            x=data['nu']
            assert not (x[:,14:]>0).any() and (data['v']>=0).all() and (data['v']<p).all()
            m=(x[:,:14]>0)@(1<<np.arange(14))
            assert ((m&mask)==m).all()
            top=m==mask
            if inplace:
                assert not (terms and not top.all())
                assert not (top[:-1]&~top[1:]).any()
                if digest is not None:digest.update(data[:len(data)-int(top.sum())])
            for nu,v in data[top]:
                label=labels[tuple(nu)]
                assert label not in terms
                terms[label]=v.tolist()
            if not inplace:data[~top].tofile(g)
    if inplace and terms:
        with dst.open('r+b') as f:f.truncate(dst.stat().st_size-len(terms)*fmt.itemsize)
    return terms


def arrival_rows(path,fields,stem='bubble'):
    width=20+4*fields[2]
    if not path.name.startswith(stem+'.z'):
        rows,rem=divmod(path.stat().st_size,width)
        assert not rem
        return rows
    mask=int(path.name.removeprefix(stem+'.z'))
    assert 0<mask<(16384 if stem=='bubble' else 2048) and path.name==f'{stem}.z{mask}'
    return packed_rows(path,fields,mask)


def contents(folder,fields):
    lines=(folder/'done').read_text().splitlines()
    header=lines[0].split()
    assert list(map(int,header[:3]))==fields
    files={}
    for row in lines[1:]:
        name,c,*size=row.split()
        assert name not in files and Path(name).name==name
        path=folder/name
        if name.startswith('bubble.z'):
            assert size==[str(path.stat().st_size)]
        else:
            assert not size
        files[name]=int(c)
        assert arrival_rows(path,fields)==files[name]
    return header[3:],files


class Chain:
    def __init__(self,root,routes,exe,p,d,n):
        self.db=Shared()
        self.root=root
        self.routes=routes
        self.exe=exe
        self.fields=[p,d,n]
        self.args=list(map(str,self.fields))
        self.cap=int(os.getenv('CF4_MIB',4096))*2**20
        self.cuts=defaultdict(list)
        self.bubbles=defaultdict(list)
        self.masters={}
        self.sources={}
        self.checked={}

    def remember(self,path,value):
        st=path.stat()
        self.checked[path]=(st.st_dev,st.st_ino,st.st_size,st.st_mtime_ns,st.st_ctime_ns,value)

    def digest(self,path):
        # A single field can feed the same multi-GB file to several stages.
        # The cache lasts only for this run. Restarts rehash stored streams.
        if path in self.checked:
            st=path.stat()
            *old,value=self.checked[path]
            if old==[st.st_dev,st.st_ino,st.st_size,st.st_mtime_ns,st.st_ctime_ns]:return value
        value=sha(path)
        self.remember(path,value)
        return value

    def execute(self,dest,cmd):
        if shutil.disk_usage(self.root).free<8*2**30:raise RuntimeError('low scratch space')
        log=dest.with_suffix('.log')
        with log.open('w') as out:
            subprocess.run(['/usr/bin/time','-f','%U %M','prlimit','--core=0',f'--as={self.cap}',
                            *cmd],stdout=out,stderr=out,check=True)
        print(dest.name,log.read_text().splitlines()[-1],flush=True)

    def stage(self,name,mode,route,files):
        dst=self.root/name
        stamp=dst/'manifest.json'
        exe=self.exe
        if mode=='native' and stamp.is_file() and os.getenv('CF4_SAVED_NATIVE_EXE'):
            exe=Path(os.environ['CF4_SAVED_NATIVE_EXE'])
        inputs=[*files,exe]
        if mode!='merge':inputs.append(route)
        sig={str(f.resolve()):self.digest(f) for f in inputs}
        assert len(sig)==len(inputs)
        if 'CF4_LOCAL_CUTS' in os.environ:sig['local_cuts']=True
        if not stamp.is_file():
            assert not dst.exists()
            temp=Path(tempfile.mkdtemp(dir=self.root,prefix=name+'-'))/'output'
            args=[f.with_suffix('') for f in files] if mode=='native' else files
            self.execute(temp,[self.exe,mode,str(route),*self.args,temp,*args])
            info,_=contents(temp,self.fields)
            assert info[0]==mode
            (temp/'manifest.json').write_text(json.dumps(sig)+'\n')
            temp.rename(dst)
        saved=json.loads(stamp.read_text())
        assert len(sig)==len(saved)
        assert sig=={str(Path(k).resolve()) if k!='local_cuts' else k:v for k,v in saved.items()}
        return contents(dst,self.fields)

    def descend(self,tag,groups,level=15,native=False):
        # Each remapped side branch loses at least one physical denominator.
        for depth in range(15):
            if not groups:return
            pending=defaultdict(list)
            for fid,inputs in sorted(groups.items()):
                name=f'{tag}-{depth}-{fid}'
                data,files=self.stage(name,'native' if native else 'children',
                                      self.routes/(fid+'.route5'),inputs)
                count=int(data[1])
                if native:
                    assert count==self.sources[fid]['rows']
                    self.sources[fid]['deferred']=count-int(data[2])
                else:
                    assert count*(20+4*self.fields[2])==sum(f.stat().st_size for f in inputs)
                for k in sorted(files):
                    path=self.root/name/k
                    if k=='bubble' or k.startswith('bubble.'):
                        if k!='bubble':assert 0<int(k[7:].removeprefix('z'))<16384
                        self.bubbles[fid].append(path)
                    elif k.startswith('side.'):
                        pending[k[5:]].append(path)
                    else:
                        assert k.startswith('cut.')
                        sid=int(k[4:].split('.')[0])
                        assert len(self.db.sectors[sid]['slots'])<level
                        self.cuts[k[4:]].append(path)
            groups=pending
            native=False
        assert not groups

    def add_master(self,m,v):
        p,_,n=self.fields
        assert len(v)==n and int(m)>0
        t=self.masters.setdefault(str(m),[0]*n)
        for i,c in enumerate(v):t[i]=(t[i]+int(c))%p

    def start_quotient(self,key,pool):
        base,*native=key.split('.')
        sid=int(base)
        sector=self.db.sectors[sid]
        args=[]
        family=sector['family']
        mask=sum(1<<(i-1) for i in sector['slots'])
        if native:
            family,m=native
            mask=int(m)
            assert self.db.path(family,mask)[0]==sid
            args=['--family',family,'--mask',m]
        parts=self.cuts.pop(key)
        if native and len(parts)==1:
            # A single direct mask is already collected in descent.cpp.
            src=parts[0]
        else:
            name=f'sum-{key}'
            _,files=self.stage(name,'merge',mask,parts)
            if not files:return
            src=self.root/name/'sum'
        dest=self.root/f'q-{key}'
        if family in self.sources and ((not native and mask==16383) or mask.bit_count() in (12,13)):
            cache=os.getenv('CF4_TOP_CACHE')
            if mask.bit_count()==12:
                cache=os.getenv('CF4_Q12_CACHE',cache)
            if (dest/'projection.json').is_file() or (cache and not dest.exists()):
                from shard5 import reuse_top
                reuse_top(self,family,key,src,dest,cache)
        pending=None
        if not dest.exists():
            tmp=Path(tempfile.mkdtemp(dir=self.root,prefix='q-'))
            p,d,n=self.args
            script=HERE.parent/'nonplanar'/'factor.py'
            cache=Path(os.getenv('CF4_FACTOR_CACHE',self.root/'cache')).resolve()
            cmd=[sys.executable,'-B',script,cache,str(sid),
                 src,tmp/'pinches','--prime',p,'--dim',d,'--orders',n,*args]
            if pool is None:
                self.execute(tmp/'reduction',cmd)
                future=None
            else:
                future=pool.submit(self.execute,tmp/'reduction',cmd)
            pending=tmp,cache/p/'solver',future
        return sid,mask,family,bool(native),src,dest,pending

    def finish_quotient(self,task,groups):
        if task is None:return
        sid,mask,family,native,src,dest,pending=task
        if pending is not None:
            tmp,solver,future=pending
            if future is not None:future.result()
            p,_,n=self.fields
            residual=sha256()
            terms=split(self.db,sid,tmp/'pinches',tmp/'pinches',p,n,
                        family if native else None,mask,residual)
            record=dict(terms=terms,source=self.digest(src),output=residual.hexdigest(),
                        code=sha(solver))
            (tmp/'record.json').write_text(json.dumps(record)+'\n')
            tmp.rename(dest)
            self.remember(dest/'pinches',record['output'])
        data=json.loads((dest/'record.json').read_text())
        assert data['source']==self.digest(src) and data['output']==self.digest(dest/'pinches')
        for m,v in data['terms'].items():
            if m=='0':
                assert sid==p46.SID
                masters,other=p46.terms(*self.fields,v)
                for key,a in masters.items():self.add_master(key,a)
                for j,((fid,nu),a) in enumerate(other.items()):
                    assert sum(t>0 for t in nu)<mask.bit_count()
                    path=dest/f'dot{j}'
                    path.write_bytes(struct.pack(f'<20b{len(a)}i',*nu,*a))
                    groups[fid].append(path)
            else:
                self.add_master(m,v)
        if (dest/'pinches').stat().st_size:
            groups[family].append(dest/'pinches')

    def reduce(self,key,groups):
        self.finish_quotient(self.start_quotient(key,None),groups)

    def reduce_level(self,keys,groups,workers):
        if workers==1 or len(keys)<2:
            for key in keys:self.reduce(key,groups)
            return
        # Only the external solver runs on worker threads. The coordinator
        # merges inputs and publishes completed receipts in the serial order.
        from collections import deque
        from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
        pending=deque()
        active=set()
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for key in keys:
                # Refill a free slot even when the first cut is still running.
                if len(active)==workers:
                    _,active=wait(active,return_when=FIRST_COMPLETED)
                task=self.start_quotient(key,pool)
                if task is None:continue
                future=task[-1][2] if task[-1] is not None else None
                if future is not None:active.add(future)
                pending.append((future,task))
                while pending and (pending[0][0] is None or pending[0][0].done()):
                    self.finish_quotient(pending.popleft()[1],groups)
            for _,task in pending:self.finish_quotient(task,groups)

    def run(self,parents):
        assert __debug__ and parents
        workers=int(os.getenv('CF4_Q_WORKERS','1'))
        if workers<1:raise ValueError('CF4_Q_WORKERS must be positive')
        jobs={}
        for fid,folder in sorted(parents.items()):
            meta=json.loads((folder/'verified.json').read_text())
            native=folder/'native.zst'
            assert meta['sha256']==self.digest(native)
            self.sources[fid]=dict(path=str(native),rows=meta['rows'],sha256=meta['sha256'])
            jobs[fid]=[native]
        self.descend('start',jobs,native=True)
        for level in range(14,0,-1):
            groups=defaultdict(list)
            keys=[k for k in sorted(self.cuts)
                  if len(self.db.sectors[int(k.split('.')[0])]['slots'])==level]
            self.reduce_level(keys,groups,workers)
            self.descend(str(level),groups,level)
        assert not self.cuts
        result=dict(fields=self.fields,parents=self.sources,masters=self.masters,
                    bubbles={k:list(map(str,v)) for k,v in self.bubbles.items()})
        (self.root/'summary.json').write_text(json.dumps(result,indent=1)+'\n')
        return result


if __name__=='__main__':
    root,routes,exe,p,d,n,*folders=sys.argv[1:]
    root=Path(root).resolve()
    root.mkdir(exist_ok=True,parents=True)
    parents={Path(f).name:Path(f).resolve() for f in folders}
    assert len(parents)==len(folders)
    with (root/'lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        chain=Chain(root,Path(routes).resolve(),Path(exe).resolve(),int(p),int(d),int(n))
        data=chain.run(parents)
        print(len(data['masters']),'direct masters',len(data['bubbles']),'bubble sources')
