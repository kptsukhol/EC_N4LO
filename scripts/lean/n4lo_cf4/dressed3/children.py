"""Reduce the four- and three-loop descendants of a five-loop source batch."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

from image import sha,inspect
from chain5 import arrival_rows
from run import shift_signature
from collect import factor4
from products import merge
from run3 import run as lower3, check_inputs as check_lower, check_saved


def contributions(route,basis,gid,raw,p,d,n):
    item=basis[gid]
    fixed=sum(1<<i for i,t in enumerate(item['shifts']) if t)
    pref=dict((tuple(v),choices) for v,choices in
              json.loads((route/f'{gid}.cuts').read_bytes())['preferred'])
    seen=set()
    for row in struct.iter_unpack(f'<i20b{n}i',raw):
        nu=row[1:15]
        assert not any(row[15:21]) and nu not in seen
        seen.add(nu)
        assert -row[0]==fixed|sum(1<<i for i,t in enumerate(nu) if t>0)
        m,nested,ab=pref[nu][0]
        assert not nested and len(ab)==2
        v,k=factor4(item['history'],ab,p,d,n)
        w=row[21:]
        assert all(0<=t<p for t in w)
        yield m,k,[sum(w[j]*v[i-j] for j in range(i+1))%p for i in range(n)]


def check_inputs(registry,route,solver,three,root,*,create=False):
    check_lower(route/'registry.json',route/'lower.route',three,root/'three')
    bind=root/'schedule/inputs.json'
    if not create and not bind.exists():return
    maps=Path(os.environ['CF4_MAPS']).resolve() if os.getenv('CF4_MAPS') else None
    identity=dict(registry=sha(registry),four=sha(solver),child=sha(route/'registry.json'),**shift_signature())
    if maps:identity['maps']=sha(maps/'links.json')
    prune=os.getenv('CF4_PRUNE')
    if prune is not None:
        assert prune=='1' and maps and Path(os.environ['CF4_CHILD5']).samefile(route)
        identity['lower_support']=sha(route/'lower.route')
    reuse=os.getenv('CF4_REUSE')
    if reuse:
        reuse=Path(reuse).resolve()
        provenance=reuse/'schedule/inputs.json'
        old=json.loads(provenance.read_bytes())
        assert reuse!=root and all(old.get(k)==identity.get(k) for k in ('registry','child','maps','lower_support'))
        identity['prior']=[str(reuse),sha(provenance)]
    if bind.exists():check_saved(bind,identity)
    elif create:bind.write_text(json.dumps(identity)+'\n')
    return maps,prune,reuse


def run(summary,registry,route,solver,three,root,workers,dirs,streams=None):
    assert __debug__ and 0<workers<=40 and dirs
    chain=json.loads(summary.read_bytes())
    p,d,n=chain['fields']
    basis=json.loads(registry.read_bytes())
    inputs=defaultdict(list)
    rows={}
    sources={}
    arrival=streams.arrival if streams else arrival_rows
    size_of=streams.size if streams else lambda f:f.stat().st_size
    for path in dirs:
        lines=(path/'done').read_text().splitlines()
        prefix,*values=lines[0].split()
        fid=Path(prefix).parent.name if prefix!='-' else path.name
        assert fid not in sources
        assert [p,d,n]==list(map(int,values[:3]))
        raw,direct,pinches,count=map(int,values[3:])
        parent=chain['parents'].get(fid)
        if parent:
            assert (raw,direct)==(parent['rows'],parent['deferred'])
            assert prefix+'.zst'==parent['path']
        else:
            assert prefix=='-' and raw==direct==0
        assert sum(arrival(Path(t),chain['fields']) for t in chain['bubbles'].get(fid,()))==pinches
        seen=0
        for row in lines[1:]:
            name,num,*size=row.split()
            gid,sep,mask=name.removesuffix('.zst').partition('.f')
            gid,c=int(gid),int(num)
            assert 0<=gid<len(basis) and c>0
            if name.endswith('.zst'):
                assert n==1 and name==f'{gid}.zst'
                expected,=map(int,size)
                assert expected>0
            elif sep:
                assert n>1 and 0<int(mask)<2048 and name==f'{gid}.f{int(mask)}'
                expected,=map(int,size)
                assert expected>=c*24
            else:
                assert not size and name==str(gid)
                expected=c*(20+4*n)
            f=path/name
            assert f not in rows and size_of(f)==expected
            rows[f]=c
            seen+=c
            inputs[gid].append(f)
        assert count==seen
        sources[fid]=dict(source=parent['sha256'] if parent else None,record=sha(path/'done'))
    assert sources.keys()==chain['parents'].keys()|chain['bubbles'].keys()
    if any(f.suffix=='.zst' for f in rows):
        # Refuse a mismatched reader before binding its hash or retiring arrivals.
        result=subprocess.run(['prlimit','--core=0',solver,'--scalar-zstd'],stdout=subprocess.PIPE)
        if result.returncode or result.stdout!=b'CF4_SCALAR_ZSTD 1\n':
            raise ValueError('build jet4 with CF4_SCALAR_ZSTD for compressed scalar rows')
    job=root/f'{p}_{d}_{n}'
    job.mkdir(exist_ok=True,parents=True)
    cache=root/'schedule'
    cache.mkdir(exist_ok=True)
    maps,prune,reuse=check_inputs(registry,route,solver,three,root,create=True)
    if streams:
        assert maps and not reuse
        streams.start_children(chain,dirs,rows)
    cap=int(os.environ.get('CF4_MIB',4096))*2**20
    def reduce(gid):
        name=f'{level}.{gid}' if maps else str(gid)
        dest=job/name
        files=pending[level][gid]
        if streams and level==12:
            sig={str(f):streams.five['children'][str(f)][1] for f in files}
            if streams.four:assert dest.exists()
        else:
            sig={str(f):sha(f) for f in files}
        plan=route/f'{gid}.route'
        sig[str(plan)]=sha(plan)
        plans=[plan]
        if maps:
            plans.append(maps/f'{gid}.map4')
            sig[str(plans[-1])]=sha(plans[-1])
        receipt=job/f'{name}.json'
        if reuse and (reuse/job.name/name).exists():
            dest=reuse/job.name/name
            receipt=dest.with_suffix('.json') if not maps else dest.parent/(name+'.json')
        if dest.exists():
            saved=json.loads(receipt.read_bytes())
            data=dest/'data' if maps else dest
            assert sig==saved['inputs'] and saved['result']==inspect(data,p,d,n)
            if maps:assert saved['side']==sha(dest/'side/done')
            return data
        for plan in plans:
            fname=cache/plan.name
            if not fname.exists():fname.symlink_to(plan)
            assert fname.samefile(plan)
        tmp=Path(tempfile.mkdtemp(dir=job,prefix=f'{name}-'))
        log=tmp/'log'
        env=dict(os.environ,CF4_LEVEL=str(level))
        assert not env.get('CF4_TRAIN')
        with log.open('w') as out:
            task=subprocess.run(['/usr/bin/time','-f','%U %M','prlimit','--core=0',f'--as={cap}',
                                 solver,cache/str(gid),str(p),str(d),str(n),tmp/'data',*files],
                                stdout=out,stderr=out,env=env)
        if task.returncode:
            print('failed',gid,log,log.read_text()[-250:],flush=True)
            return None
        record=inspect(tmp/'data',p,d,n)
        assert record['raw']==sum(rows[f] for f in files)
        side=sha(tmp/'side/done') if maps else None
        receipt.write_text(json.dumps(dict(inputs=sig,result=record,side=side))+'\n')
        resources=log.read_text().splitlines()[-1]
        (tmp if maps else tmp/'data').rename(dest)
        print('done',name,resources,record['raw'],flush=True)
        return dest/'data' if maps else dest
    pending=defaultdict(lambda:defaultdict(list))
    pending[12 if maps else 0]=inputs
    paths=[]
    gids=[]
    with ThreadPoolExecutor(workers) as pool:
        while pending:
            level=max(pending)
            size=size_of if level==12 else lambda f:f.stat().st_size
            # Keep the original child and side-branch order after compression.
            if n==1 and level in (0,12):size=lambda f:24*rows[f]
            order=sorted(pending[level],key=lambda gid:-sum(size(f) for f in pending[level][gid]))
            current=list(pool.map(reduce,order))
            assert all(current),[j for j,f in zip(order,current) if not f]
            paths.extend(current)
            gids.extend(order)
            del pending[level]
            if not maps:break
            for data in current:
                side=data.parent/'side'
                seen=set()
                for row in (side/'done').read_text().splitlines():
                    name,count,*size=row.split()
                    stem,sep,mask=name.partition('.z')
                    lines,gid=map(int,stem.split('.'))
                    assert 5<=lines<level and 0<=gid<len(basis) and name not in seen
                    seen.add(name)
                    path=side/name
                    if sep:
                        assert prune and int(mask).bit_count()<=lines and size==[str(path.stat().st_size)]
                    else:assert not size
                    rows[path]=arrival_rows(path,chain['fields'],stem)
                    assert rows[path]==int(count)
                    if rows[path]:pending[lines][gid].append(path)
                assert seen|{'done'}=={f.name for f in side.iterdir()}
            if streams and level==12:streams.finish_level(current)
    lower=root/'three'
    # A direct five-loop master can exhaust the source before any
    # four-loop children are generated. Keep the empty lower receipt.
    if not paths:
        assert not inputs and not gids and not rows and chain['masters']
    lower3(route/'registry.json',route/'lower.route',three,workers,lower,paths,
           direct_fields=None if paths else (p,d,n))
    parts=lower/job.name/'normalized.json'
    table=defaultdict(lambda:[0]*n)
    def add(m,k,w):
        a=table[int(m),tuple(map(tuple,k))]
        for i,c in enumerate(w):a[i]=(a[i]+c)%p
    inv=pow(1024,-1,p)
    for m,w in chain['masters'].items():add(m,(),[x*inv%p for x in w])
    for m,k,w in json.loads(parts.read_bytes())['normalized']:add(m,k,w)
    for gid,f in zip(gids,paths,strict=True):
        for m,k,w in contributions(route,basis,gid,(f/'master').read_bytes(),p,d,n):add(m,k,w)
    # A routed pinch can use another family without inserting its source.
    auxiliary={f:sources.pop(f) for f in sorted(sources.keys()-chain['parents'].keys())}
    assert all(v['source'] is None for v in auxiliary.values())
    img=dict(p=p,d=d,N=n,sources=sources,summary=sha(summary),lower=sha(parts),
             normalized=[[m,k,w] for (m,k),w in sorted(table.items()) if any(w)])
    if auxiliary:img['auxiliary']=auxiliary
    reduced=merge(img)
    assert all(not k for m,k,w in reduced)
    (job/'image.json').write_text(json.dumps(img,separators=(',',':'))+'\n')
    print('inputs',sorted(sources),'4L',len(inputs),'products',len(table),'masters',len(reduced))


if __name__=='__main__':
    summary,registry,route,solver,three,root,workers,*dirs=sys.argv[1:]
    run(*(Path(x).resolve() for x in [summary,registry,route,solver,three,root]),
        int(workers),[Path(x).resolve() for x in dirs])
