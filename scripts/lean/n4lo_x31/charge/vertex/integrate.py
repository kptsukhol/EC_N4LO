"""Close, map and sum Euclidean three-loop vertex masters."""
from collections import defaultdict
from functools import cache
import json,hashlib,re,sys
from pathlib import Path

import match
from catalog.collect import add, fraction, indices
from flint import fmpq_poly as P
import sympy as s
from weight import pair,rational_series,val,unpack
from reduce import targets

sys.path.insert(0,str(Path(match.__file__).resolve().parents[2]/'soft_nnnlo_other_colors'))
from gamma_series import normalized_gammas,e,z2
from constants import normalize

HEAD=r'v\d+\[-?\d+(?:,-?\d+){11}\]'
TERM=re.compile(r'([+-])\s*('+HEAD+r')(?:\*([()0-9d+*/^-]+))?')
ONE=P([1])


def decode(key):
    f,ns=key[:-1].split('[')
    assert re.fullmatch(HEAD,key)
    return f,indices(ns)


def parse(path):
    table=path.read_text().strip()
    assert table.startswith('{') and table.endswith('}')
    body=table[1:-1].strip()
    for rule in body.split('\n,\n') if body else []:
        lhs,raw=map(str.strip,rule.split('->'))
        assert raw and re.fullmatch(HEAD,lhs)
        out={}
        if raw not in ('+ 0','0'):
            for line in raw.splitlines():
                m=TERM.fullmatch(line.strip())
                assert m,line
                a,b=fraction(m[3])
                add(out,m[2],a if m[1]=='+' else -a,b)
        yield lhs,out


def encode(row):
    return {str(k):pair(*v) for k,v in sorted(row.items())}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def collect(path,graphs):
    batch=json.loads((path/'graphs.json').read_text())
    assert all(g==graphs[k] for k,g in batch.items())
    assert (path/'success').exists()
    assert 'unreduced integrals: 0.' in (path/'reduce.log').read_text()
    final=set()
    rules={}
    hashes={}
    for file in [*(path/'results').glob('*/kira_*.m'),*(path/'close').glob('*/results/*/kira_*.m')]:
        final.update(l.split()[0] for l in (file.parent/'masters.final').read_text().splitlines() if l)
        hashes[str(file.relative_to(path))]=digest(file)
        for k,row in parse(file):
            if row=={k:(ONE,ONE)}:
                assert k in final
            else:
                assert k not in rules or rules[k]==row
                rules[k]=row
    maps={}
    @cache
    def expand(k):
        if k in rules:
            r={}
            for key,(a,b) in rules[k].items():
                for n,(p,q) in expand(key).items():
                    add(r,n,a*p,b*q)
            return r
        assert k in final,k
        f,ns=decode(k)
        ds=[v for j,v in zip(ns,batch[f][1]['den'],strict=True) if j]
        ids=match.maps(ds) if set(ns)<={0,1} else {}
        if len(ids)!=1:
            raise ValueError(('unmapped master',k,list(ids)))
        n,=ids
        maps[k]=dict(row=n,**ids[n])
        return {n:(ONE,ONE)}
    rows={}
    for fam,(gid,g) in batch.items():
        keys=targets(g)
        assert (path/fam).read_text().splitlines()==[f'{fam}[{k}]' for k in keys]
        row=dict(id=gid,count=len(keys))
        for kind in ['V','D']:
            out={}
            for key,src in g[kind].items():
                a,b=fraction(str(src).replace('(+','(').lstrip('+'))
                for n,(p,q) in expand(f'{fam}[{key}]').items():
                    add(out,n,a*p,b*q)
            row[kind]=encode(out)
        rows[fam]=row
    return dict(master_maps=maps,hashes=hashes,rows=rows)


def evaluate(row):
    d=P([4,-2])
    raw=defaultdict(int)
    orders={}
    for key,(a,b) in row.items():
        i=int(key)
        master=match.read()[i]
        a,b=a(d),b(d)*P([0,0,0,1])
        hi=1+val(b)-val(a)
        assert hi<=master['hi'],(i,hi,master['hi'])
        orders[i]=hi
        for j,v in rational_series(a,b,1-master['lo']).items():
            for t,c in master['coeff'].items():
                if j+t<=1:
                    raw[j+t]+=v*c
    lo=min(raw)
    factor=normalized_gammas([(1+e,3),(1-e,6),(2-2*e,-3)],3,1-lo)
    result={}
    for j in range(lo,2):
        x=normalize(sum(raw[t]*factor.coeff(e,j-t) for t in range(lo,j+1)))
        assert x.free_symbols<={s.Symbol(f'z{i}') for i in (2,3,5,7)},x
        result[j]=str(x)
    return dict(needed=orders,coeff=result,weights=encode(row))


def sum_rows(rows,graphs):
    assert rows.keys()==graphs.keys()
    totals=defaultdict(dict)
    for fam,row in rows.items():
        gid,g=graphs[fam]
        assert row['id']==gid and row['count']==len(targets(g))
        for color,src in g['colors'].items():
            a,b=fraction(str(src).replace('(+','(').lstrip('+'))
            for kind in ['D','V']:
                for key,(p,q) in unpack(row[kind]).items():
                    add(totals[color+'_'+kind],key,a*p,b*q)
    return {k:evaluate(v) for k,v in sorted(totals.items())}


def run(file,folders):
    graphs=json.loads(file.read_text())
    groups={}
    rows={}
    for p in folders:
        group=collect(p,graphs)
        assert not rows.keys()&group['rows'].keys()
        rows.update(group['rows'])
        groups[next(iter(group['rows']))]=group
    out=dict(source=digest(file),groups=groups,totals=sum_rows(rows,graphs))
    print(json.dumps(out,indent=1))


if __name__=='__main__':
    assert __debug__
    run(Path(sys.argv[1]),list(map(Path,sys.argv[2:])))
