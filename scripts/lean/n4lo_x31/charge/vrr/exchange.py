"""Corrections from identical-quark interference in the other colors."""
from pairs import *
import tempfile
sys.path.insert(0,str(src/'vrr_pairs'))
import source as so
def source_table(col):
    path=root/(col+'.json.xz') if col!='FFF' else root.parent/'vrr/projected.json.xz'
    tab=load(path)
    if col=='FFF':tab=[g for g in tab if g['channel']=='exchange']
    return path,tab

def exchange(out,polys):
    rows=list(map(so.route,so.sources()))
    meta=load(root/'mapping.json.xz')
    assert len(rows)==len(meta)==len(polys)==448
    for (_,_,_,_,g),m,p in zip(rows,meta,polys):
        assert all(m[k]==v for k,v in g.items()) and (p=='0')==m['zero']
    reports=[]
    for col in ['FFF','FFA','FAA']:
        path,tab=source_table(col)
        tag=derive()['E']
        sectors=Sectors(4)
        initial=defaultdict(int)
        weighted=defaultdict(int)
        by_group=defaultdict(set)
        census=Counter()
        for (ident,_,ds,co,_),m,poly in zip(rows,meta,polys):
            if col not in co or poly=='0': continue
            assert ident.startswith('E.')
            idx=m['groups'][col]
            assert ds==tuple(map(tuple,tab[idx]['den']))
            s=co[col]*fmpq_mpoly(poly,sectors.ctx)
            w=tag[int(ident[-1])-1]
            by_group[idx].add(w)
            initial[idx]+=s
            weighted[idx]+=w*s
            census[ident[-1]]+=1
        assert set(initial)==set(range(len(tab)))
        mixed=[i for i in initial if len(by_group[i])>1]
        assert len(mixed)==2
        for i,g in enumerate(tab):
            assert g['tag']==1
            assert initial[i]==fmpq_mpoly(g['num'],sectors.ctx)
            ds=[orient(tuple(v)) for v in g['den']]+[X,X]
            sectors.put(ds,weighted[i])
        data=list(sectors.collect())
        assert all(len(g['den'])+len(g['extra'])==10 for g in data)
        report=dict(color=col,tag_vector=tag,mixed=mixed,nonzero_spin_by_tag=dict(census),
             inputs={str(p.relative_to(root.parent)):sha256(p.read_bytes()).hexdigest() for p in (root/'mapping.json.xz',path)},
             groups=len(data),targets=sum(len(g['terms']) for g in data),
             sha256=write(out/('P'+col+'.json'),data))
        reports.append(report)
        print(col,report['groups'],report['targets'],report['sha256'],flush=True)
    write(out/'exchange.json',reports)

if __name__=='__main__':
    out=Path(sys.argv[1] if len(sys.argv)>1 else '.').resolve()
    out.mkdir(exist_ok=True,parents=True)
    if len(sys.argv)==3:
        polys=so.read(Path(sys.argv[2]))
    else:
        with tempfile.TemporaryDirectory(dir=out) as p:
            polys=so.spin(list(map(so.route,so.sources())),Path(p))
    exchange(out,polys)
