"""Unshifted three-exchange cores using the virtual B(1,1) route, one parent at a time."""
from pathlib import Path
import json
import os
import subprocess as sp
import sys
import traceback

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
WORK=ROOT/'local/cache/n4lo_chord/slope'
ROUTE=WORK/'routes'
NATIVE=WORK/'native'
MANIFEST=ROOT/'results/lean/n4lo_cf4/reuse/slope_route.json'
sys.path.insert(0,str(HERE.parent/'dressed3'))
from children import contributions,lower3,merge,sha,inspect
from reconstruct import normalize,fit,record

CONTROL=1000003
PRIMES=(998244353,1000000097,999997099)


def read(path):
    return json.loads(path.read_bytes())


def repeated_manifest(folder, name):
    pin=read(MANIFEST.with_name('slope_repeated.json'))[name]
    path=folder/'manifest.json'
    assert sha(path)==pin
    data=read(path)
    par,=data['parents']
    assert par['name']==name and par['gid']==0
    assert data['source_sha256']==sha(MANIFEST.with_name('slope_source.json'))
    return path


def seal(path,data):
    raw=json.dumps(data,separators=(',',':'),sort_keys=True)+'\n'
    if path.exists():
        assert path.read_text()==raw,path
    else:
        with path.open('x') as out:
            out.write(raw)


def prepare(gid):
    info=read(MANIFEST)
    for k,v in info['tables'].items():
        assert sha(ROUTE/k)==v
    item=info['parents'][gid]
    assert gid==item['gid']
    source=ROUTE/(item['name']+'.in')
    plan=ROUTE/f'{gid}.route'
    assert sha(source)==item['input_sha256'] and sha(plan)==item['route_sha256']
    assert sha(ROUTE/f'{gid}.cuts')==item['cuts_sha256']
    NATIVE.mkdir(exist_ok=True)
    prefix=NATIVE/str(gid)
    def ext(s):
        return prefix.with_suffix('.'+s)
    if not ext('route').exists():
        ext('route').symlink_to(plan)
    assert ext('route').resolve()==plan
    if not ext('pack').exists():
        with source.open('rb') as f,ext('pack').open('xb') as out,ext('project.log').open('xb') as log:
            sp.run([WORK/'project','pack'],stdin=f,stdout=out,stderr=log,check=True)
    if not ext('zst').exists():
        with ext('stats').open('x') as out,ext('log').open('x') as log:
            sp.run([WORK/'scalar',ext('pack'),plan,prefix],stdout=out,stderr=log,check=True)
    rows=ext('stats').read_text().splitlines()
    groups,products,raw,kept,count,top=map(int,rows[0].split())
    assert groups and products and raw>=kept>=count>0 and not top
    assert sum(int(row.split()[1]) for row in rows[1:])==count
    proof=dict(parent=item,scale=1024,rows=count,products=products,packed=sha(ext('pack')),
               scalar=sha(ext('zst')),projector=sha(WORK/'project'),collector=sha(WORK/'scalar'))
    seal(ext('json'),proof)
    print('native',gid,products,count,flush=True)
    return item


def field(gid,prime,n,workers,solver):
    item=prepare(gid)
    d=734 if prime==CONTROL else 819781
    tag=f'{prime}_{d}_{n}'
    prefix=NATIVE/str(gid)
    folder=WORK/f'sums/{gid}'
    folder.mkdir(parents=True,exist_ok=True)
    upper=folder/tag
    lower=WORK/f'solve{gid}'
    receipt=folder/(tag+'.json')
    if gid==11 and prime==CONTROL and (WORK/'pilot11').exists():
        upper=WORK/'pilot11'
    if not upper.exists():
        with (folder/(tag+'.log')).open('x') as out:
            sp.run([WORK/'jet4',prefix,str(prime),str(d),str(n),upper],stdout=out,stderr=sp.STDOUT,check=True)
    stats=inspect(upper,prime,d,n)
    assert stats['path']==str(prefix)
    assert stats['raw']==stats['kept']==read(prefix.with_suffix('.json'))['rows']
    normalized=lower/tag/'normalized.json'
    if not normalized.exists():
        lower3(ROUTE/'registry.json',ROUTE/'lower.route',solver,workers,lower,[upper])
    data=read(normalized)
    assert [data[k] for k in ('p','d','N')]==[prime,d,n]
    assert data['registry']==sha(ROUTE/'registry.json')
    inputs=normalized.parent/'inputs.json'
    assert data['input_sha256']==sha(inputs)
    stages=read(inputs)
    assert stages['parents']=={str(prefix):stats}
    assert stages['route']==sha(ROUTE/'lower.route') and stages['solver']==sha(solver)
    assert set(stages['results'])==set(stats['lower'])
    for k,v in stages['results'].items():
        assert v['sources']=={str(upper/k):sha(upper/k)}
        output=normalized.parent/(k+'.out')
        assert sha(output)==v['output']==data['files'][str(output)]
    direct=list(contributions(ROUTE,read(ROUTE/'parents.json'),gid,(upper/'master').read_bytes(),prime,d,n))
    assert len(direct)==stats['master']
    img=dict(p=prime,d=d,N=n,summary=sha(MANIFEST),lower=sha(normalized),
             sources={item['name']:dict(master=sha(upper/'master'),placements=item['marks'],
                      native=sha(prefix.with_suffix('.json')),solver=sha(WORK/'jet4'))},
             normalized=data['normalized']+direct)
    img['normalized']=merge(img)
    assert img['normalized'] and all(not k for m,k,v in img['normalized'])
    seal(receipt,img)
    print('image',gid,prime,n,len(img['normalized']),flush=True)
    return receipt


def finish(gid,files,control):
    result=record(files,control)
    assert result['shapes']==[read(MANIFEST)['parents'][gid]['name']]
    result['convention']='J_G4 before F4, rational coefficients of the virtual five-loop masters ascending in d-4'
    result['J_G']={str(int(i)+1):x for i,x in result['J_G'].items()}
    assert '1' in result['J_G'] and all(v['exact']=='0' for k,v in result['J_G'].items() if int(k)<-4)
    seal(control.parent/'result.json',result)
    print('completed',gid,len(result['terms']),result['J_G']['1'],flush=True)


def run(gid,solver,workers):
    folder=WORK/f'sums/{gid}'
    if (folder/'result.json').exists():
        old=read(folder/'result.json')
        paths={sha(f):f for f in folder.glob('*_*_*.json')}
        finish(gid,[paths[s] for s in old['inputs']],folder/'1000003_734_1.json')
        return
    control=field(gid,CONTROL,1,workers,solver)
    files=[field(gid,PRIMES[0],64,workers,solver)]
    first=read(files[0])
    first['normalized']=normalize(first)
    pairs=fit(first)
    assert all(pair for _,_,pair in pairs)
    needed=max(len(a)+len(b)+5 for _,_,(a,b) in pairs)
    assert needed<=64
    short=min(64,max(32,(needed+7)//8*8))
    files.extend(field(gid,p,short,workers,solver) for p in PRIMES[1:])
    finish(gid,files,control)
    # Each parent owns a private set of transfers. Retain both ends and all
    # selection files. Drop only the verified numeric Taylor streams.
    for f in files:
        stage=WORK/f'solve{gid}'/f.stem
        assert sha(stage/'normalized.json')==read(f)['lower']
        assert sha(stage/'inputs.json')==read(stage/'normalized.json')['input_sha256']
        for k,v in read(stage/'inputs.json')['results'].items():
            path=folder/f.stem/k
            assert k.isdecimal() and path.resolve(strict=True)==path and path.stat().st_nlink==1
            assert v['sources']=={str(path):sha(path)} and sha(stage/(k+'.out'))==v['output']
            path.unlink()


if __name__=='__main__':
    assert __debug__
    mode,solver,threads,*keys=sys.argv[1:]
    solver=Path(solver).resolve(strict=True)
    workers=int(threads)
    assert 1<=workers<=len(os.sched_getaffinity(0))
    assert mode in ('native','control','run') and keys and len(set(keys))==len(keys)
    if len(keys)==1 and keys[0].startswith('F3_'):
        name,=keys
        WORK=WORK/'repeated'/name
        ROUTE=WORK/'routes'
        NATIVE=WORK/'native'
        MANIFEST=repeated_manifest(WORK,name)
        keys=['0']
    failed=[]
    for gid in map(int,keys):
        try:
            if mode=='native':
                prepare(gid)
            elif mode=='control':
                field(gid,CONTROL,1,workers,solver)
            else:
                run(gid,solver,workers)
        except Exception:
            traceback.print_exc()
            failed.append(gid)
    if failed:
        raise SystemExit(f'Incomplete parent IDs {failed}')
