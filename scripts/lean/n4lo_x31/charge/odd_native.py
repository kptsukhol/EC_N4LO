"""Exact signed native VRR rows for the connected VA four-parton cuts."""
from pathlib import Path
from functools import lru_cache
from hashlib import sha256
import gzip,json,tempfile
from catalog import extra,native,replay
from catalog.collect import identify,add,parse_head,rules
from weight import pair,unpack
HERE=Path(__file__).resolve().parent
ARCHIVE=HERE/'odd_native.json.gz'

@lru_cache(None)
def scale_free(key):
    """Massless tadpole or bubble with a *simple* cut on the separating leg."""
    if not key.startswith('native'): return False
    n,ps,nu=native.split(key)
    if n!=4:return False
    dyn={v for v,k in zip(ps,nu[n:]) if k>0 and v[-1]}
    if len(dyn)<2:return True
    if len(dyn)>2:return False
    a,b=sorted(dyn)
    delta=tuple(x-y for x,y in zip(a,b))
    if a[4]!=1 or b[4]!=1 or sum(map(abs,delta))!=1:return False
    i=next(i for i,c in enumerate(delta) if c)
    return nu[i]==1

def direct(path):
    keys=json.loads((path/'group.json').read_bytes())
    targets=[parse_head(t) for t in (path/'targets').read_text().splitlines()]
    if [native.split(k)[2] for k in keys]!=targets:raise ValueError('target order')
    table=rules(path,targets)
    for k in keys:
        n,ps,nu=native.split(k)
        label,sgn=identify(n,ps,nu)
        if label!=k:raise ValueError('project changed input basis')
        row={}
        for v,(a,b) in table[nu].items():
            name,sign=identify(n,ps,v)
            if not scale_free(name):add(row,name,a*sgn*sign,b)
        yield k,row

def resolve(k,known):
    if scale_free(k):return {}
    return extra.resolve(k,known)

def close(paths,known):
    basis=known.copy()
    rows=[(k,r) for path in paths for k,r in direct(path)]
    pending=[]
    while True:
        before=len(basis)
        pending=[]
        for key,row in rows:
            if native.orbit(key) in basis:continue
            out={}
            for name,(a,b) in row.items():
                if not name.startswith('native'):
                    add(out,name,a,b)
                    continue
                child=resolve(name,basis)
                if child is None:break
                for label,(p,q) in child.items():add(out,label,a*p,b*q)
            else:
                basis[native.orbit(key)]=out
                continue
            pending.append((key,row))
        if len(basis)==before:break
    return {k:v for k,v in basis.items() if k not in known},pending

def encode(row):
    return {k:pair(*v) for k,v in sorted(row.items())}

def replay_archive(data,known):
    if data['base']!=sha256(extra.EXTRA.read_bytes()).hexdigest():raise ValueError('changed extra')
    with tempfile.TemporaryDirectory() as tmp:
        paths=[]
        for name,files in data['projects'].items():
            if Path(name).name!=name or name in ('.','..'):raise ValueError(name)
            path=Path(tmp)/name
            keys=json.loads(files['group.json'])
            native.prepare(path,keys)
            for f in replay.INPUTS:
                text=(path/f).read_text() if (path/f).exists() else None
                if text!=files.get(f):raise ValueError((name,f))
            for f in replay.OUTPUTS:
                dest=path/f
                dest.parent.mkdir(parents=True,exist_ok=True)
                dest.write_text(files[f])
            paths.append(path)
        rows,pending=close(paths,known)
        if pending:raise ValueError(('native closure',len(pending)))
    check={k:encode(rows[native.orbit(k)]) for k in data['rows']}
    if check!=data['rows'] or len(check)!=len(rows):raise ValueError('changed coefficients')
    return rows

def check_scale_free():
    """A cut derivative, an off-shell shift and an extra denominator are excluded."""
    p = ((-1,-1,-1,-1,1),(-1,0,0,0,1),(0,0,0,0,0),(0,0,0,0,1),
         (0,0,1,1,0),(0,1,0,1,0),(1,0,1,0,0),(1,1,0,0,0),
         (0,1,0,0,1),(0,0,1,0,1))
    nu = (1,1,1,1,0,1,2,1,1,0,-1,-1,0,0)
    for changes in ({},{0:2},{4:1,5:0},{4:1}):
        v=tuple(changes.get(i,k) for i,k in enumerate(nu))
        if scale_free(identify(4,p,v)[0])!= (not changes):
            raise ValueError(('unexpected scaleless classification',v))

@lru_cache(None)
def load_archive(path=ARCHIVE):
    with gzip.open(path,'rt') as stream:data=json.load(stream)
    if data['base']!=sha256(extra.EXTRA.read_bytes()).hexdigest():raise ValueError('changed base')
    rows={native.orbit(k):unpack(row) for k,row in data['rows'].items()}
    if len(rows)!=len(data['rows']):raise ValueError('duplicate orbits')
    return rows

def substitute(weights,known=None,archive=ARCHIVE):
    """Resolve the primary signed coefficients, before catalog.dots."""
    if known is None:known=extra.load(extra.EXTRA)
    rows=known.copy()
    if archive is not None:rows.update(load_archive(archive))
    result=extra.substitute({k:v for k,v in weights.items() if not scale_free(k)},known=rows)
    missing=[k for k in result if k.startswith('native')]
    if missing:raise ValueError(('unresolved native',missing))
    return result

if __name__=='__main__':
    check_scale_free()
    known=extra.load(extra.EXTRA)
    with gzip.open(ARCHIVE,'rt') as stream:data=json.load(stream)
    rows=replay_archive(data,known)
    if {k:encode(v) for k,v in rows.items()}!={k:encode(v) for k,v in load_archive().items()}:
        raise ValueError('archive rows')
    print(len(rows),'verified signed orbits')
