"""Share four-body scalar targets across source files and color factors."""
from hashlib import sha256
from pathlib import Path
import json
import lzma
import sys

from flint import fmpq, fmpq_poly
from catalog.collect import X, add, identify, parse_head, rules
from weight import evaluate, pair, projects, read, unpack, ROOT


def sources(color):
    if color not in ('FFf','FAf','S','Fff','FFA','FAA'):
        raise ValueError(color)
    yield 'P'+color,ROOT/'vrr_pairs'/f'{color}.json.xz'
    if color not in ('FFf','Fff'):
        yield 'G'+color,ROOT/'vrr_gluon'/f'{color}.json.xz'


def basis(group):
    return tuple(map(tuple,group['den']+group['extra']))


def indices(group,p):
    return (1,)*4+tuple(group['pow'])+tuple(-i for i in p)


def archive(work,out,partial=False):
    tables=[]
    abelian=(work/'vrr.json').exists()
    data=read(work/'vrr.json' if abelian else work.with_suffix('.json'))
    seen=read(ROOT/'vrr/covered.json') if abelian else []
    for path,ids in projects(work):
        if path.parent.name=='vrun':
            try: ready=read(path/'status.json')['exported']
            except (FileNotFoundError,json.JSONDecodeError): ready=False
            if not ready:
                if partial: continue
                raise ValueError(f'Kira export missing at {path}')
        g=read(path/'group.json')
        assert [g['source']]+g.get('also',[])==[data[i] for i in ids]
        seen.extend(ids)
        props=basis(g['source'])
        targets=list(map(parse_head,(path/'targets').read_text().splitlines()))
        expected=[indices(src,p) for src in [g['source']]+g.get('also',[]) for p,_ in src['terms']]
        assert g['n']==4 and len(props)==10 and targets==expected
        assert 'unreduced integrals: 0.' in (path/'run.log').read_text()
        rows=[]
        for key,terms in rules(path,targets).items():
            row={}
            for nu,(a,b) in terms.items():
                name,sign=identify(4,props,nu)
                if X in props and key[4+props.index(X)]%2: sign=-sign
                add(row,name,sign*a,b)
            rows.append((key,{name:pair(*v) for name,v in row.items()}))
        tables.append((props,rows))
    if not partial:
        assert sorted(seen)==list(range(len(data)))
    with lzma.open(out,'wt',preset=3) as f: json.dump(tables,f,separators=(',',':'))
    print(len(tables),'projects',sum(len(r) for _,r in tables),'targets',flush=True)


def load(files):
    cache={}
    for file in files:
        with lzma.open(file,'rt') as f:
            for props,rows in json.load(f):
                ds=tuple(map(tuple,props))
                for key,row in rows:
                    k=ds,tuple(key)
                    if k in cache:
                        raise ValueError(f'duplicate scalar target {k}')
                    cache[k]=row
    return cache


def apply(data,cache):
    acc={}
    requests={}
    used=0
    for g in data:
        ds=basis(g)
        for p,c in g['terms']:
            key=ds,indices(g,p)
            if key not in cache:
                requests[key]=(g,p)
                continue
            source=fmpq_poly([fmpq(c.get(str(i),'0')) for i in range(1+max(map(int,c)))])
            for name,(a,b) in unpack(cache[key]).items():
                add(acc,name,source*a,b)
                if name in acc:
                    a,b=acc[name]
                    acc[name]=a/b.leading_coefficient(),b/b.leading_coefficient()
            used+=1
    print('reused',used,'remaining',len(requests),'masters',len(acc),flush=True)
    return acc,requests


def missing(requests):
    rows={}
    for key,(g,p) in requests.items():
        ds=key[0],tuple(g['pow'])
        rows.setdefault(ds,dict(g,terms=[]))['terms'].append([p,{'0':'1'}])
    return list(rows.values())


def plan(previous,sources):
    # Exclude targets already submitted in another batch even while it runs.
    prior=set()
    for path in previous:
        if path.suffix=='.json':
            prior.update((basis(g),indices(g,p)) for g in read(path) for p,_ in g['terms'])
        else:
            prior.update(load([path]))
    req={}
    for src in sources:
        for g in read(src):
            for p,_ in g['terms']:
                key=basis(g),indices(g,p)
                if key not in prior: req[key]=g,p
    return missing(req)


def collect(work,colors,dotted):
    from catalog import dots, extra
    from sectors import Sectors
    cache=load([work/(stem+'.xz') for stem in ['FFF','first']+
                (['second'] if {'FFA','FAA'}.intersection(colors) else [])])
    known=extra.load(work/'extra' if (work/'extra').exists() else extra.EXTRA)
    for color in colors:
        coverage={}
        rows=[]
        for stem,path in sources(color):
            raw=lzma.decompress(path.read_bytes())
            sectors=Sectors(4)
            sectors.load(path)
            data=read(work/(stem+'.json'))
            if json.loads(json.dumps(list(sectors.collect())))!=data:
                raise ValueError(f'{stem} momentum or coefficient mismatch')
            coverage[stem]=dict(sha256=sha256(raw).hexdigest(),groups=len(json.loads(raw)),
                                sectors=len(data),terms=sum(len(g['terms']) for g in data))
            rows.extend(data)
        primary,req=apply(rows,cache)
        if req:
            raise ValueError(f'{color} missing {len(req)} targets')
        weights=dots.substitute(extra.substitute(primary,known=known),dotted)
        result=evaluate(weights,'VRR')
        if result['unresolved']:
            raise ValueError((color,result['unresolved']))
        result.update(coverage=coverage,weights={k:pair(*v) for k,v in sorted(weights.items())})
        if color=='Fff':
            from constants import normalize
            control=read(ROOT/'fff_flavor/Fff.json')['cuts']['VRR']
            assert all(normalize(v)==normalize(control.get(str(j),0))
                       for j,v in result['evaluated_part'].items())
            assert set(map(int,control))<=result['evaluated_part'].keys()
        with lzma.open(work/(color+'.json.xz'),'wt') as f:
            json.dump(result,f,indent=2)
        print(color,coverage,len(weights),'final weights',flush=True)


if __name__=='__main__':
    cmd,out,*paths=sys.argv[1:]
    if cmd in ('archive','partial'):
        archive(Path(paths[0]),Path(out),cmd=='partial')
    elif cmd=='new':
        sep=paths.index('--')
        data=plan(map(Path,paths[:sep]),map(Path,paths[sep+1:]))
        Path(out).write_text(json.dumps(data,separators=(',',':'))+'\n')
    elif cmd=='check':
        from catalog import native,dots
        data=read(Path(paths[0]))
        direct=read(ROOT/'vrr/covered.json')
        rows=[g for i,g in enumerate(data) if i not in direct]
        w,req=apply(rows,load([out]))
        w=dots.substitute(native.substitute(w,ROOT/'catalog/native.json.xz'),Path(paths[1]))
        with lzma.open(ROOT/'vrr/weighted.json.xz','rt') as f:
            assert not req and {k:pair(*v) for k,v in w.items()}==json.load(f)['weights']
        print(len(w),'FFF master coefficients agree at generic d')
    elif cmd=='collect':
        if len(paths)<2: raise ValueError('specify the dot project and one or more colors')
        collect(Path(out),paths[1:],Path(paths[0]))
    else:
        raise ValueError(cmd)
