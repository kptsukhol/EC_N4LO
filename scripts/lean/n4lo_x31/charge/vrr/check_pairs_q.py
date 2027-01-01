"""Regenerate FORM traces, compare charge before grouping and Clifford checks."""
from pairs import *
import math,tempfile
import numpy as np
sys.path.insert(0,str(src/'vrr_pairs'))
import source as so
from exchange import source_table
import check_pairs as chk

def moment(d,raw,meta,groups,weighted,polys):
    ps=chk.momenta(d,3251)
    ext=np.vstack([ps,np.random.default_rng(701).normal(size=d)*.25])
    gs=chk.gammas(d)
    chk.polarization(d,gs)
    vals=chk.invariants(ext,d)
    q=ps.sum(axis=0)
    def prop(u):return chk.dot(u,u)
    true=defaultdict(list)
    err=0
    for (ident,terms,den,co),g,poly in zip(raw,meta,polys,strict=True):
        old=np.vstack([ps[np.argsort(g['order'])],g['loop']@ext])
        tag=int(ident[-1])-1
        assert np.allclose(old[tag],ps[0])
        y=chk.tensor(terms,old,gs)
        err=max(err,abs(chk.evaluate(poly,vals)-y)/max(1,abs(y)))
        # Use the two W assignments at example charges QA=2/3,QB=-1/3,
        # QC=4/3, with no direct use of the derived tag vectors.
        Q1,Q2=([(2,1,4,-4),(1,2,-4,4)] if ident[0]=='D' else
               [(2,1,2,-2),(1,2,1,-1)])
        x=2*chk.dot(q,old[tag])
        charge=(Q1[tag]+Q2[tag])/3
        for col in groups:
            if col not in co:continue
            if col not in g.get('groups',{}):
                assert g['zero']
                continue
            i=g['groups'][col]
            assert np.allclose(sorted(prop(a@old) for a in den),sorted(prop(a@ext) for a in groups[col][i]['den']))
            true[col,i].append(float(co[col])*charge*y/(x*x))
    for col,tab in groups.items():
        for i,g in enumerate(tab):
            y=math.fsum(true[col,i])
            x=2*chk.dot(q,ps[0])
            val=chk.evaluate(weighted[col,i],vals)/x**2
            err=max(err,abs(val-y)/max(1,abs(y)))
    assert err<1e-10,err
    return float(err)

def run(out):
    info={j['color']:j for j in json.loads((out/'pairs.json').read_text())}
    if (out/'exchange.json').exists():
        info.update({j['color']:j for j in json.loads((out/'exchange.json').read_text())})
    raw=list(so.sources())
    rows=list(map(so.route,raw))
    with tempfile.TemporaryDirectory(dir=out) as p:
        polys=so.spin(rows,Path(p))
    meta=load(root/'mapping.json.xz')
    assert len(rows)==len(meta)==len(polys)==448
    for (ident,terms,den,co,g),m,poly in zip(rows,meta,polys,strict=True):
        assert all(m[k]==v for k,v in g.items())
        assert (poly=='0')==m['zero'] and len(den)==7
    groups={c:source_table(c)[1] for c in info}
    weighted={}
    report=dict(traces=len(polys),terms={})
    for col,source in groups.items():
        sectors=Sectors(4)
        spin=defaultdict(int)
        charge=defaultdict(int)
        n=0
        for (ident,_,ds,co,_),p in zip(rows,polys,strict=True):
            if col not in co or p=='0': continue
            s=co[col]*fmpq_mpoly(p,sectors.ctx)
            spin[ds]+=s
            i=int(ident[-1])-1
            # Sum the direct and charge-conjugated flavor assignments before
            # any scalar grouping (charges here QA=3, QB=2, QC=-1).
            raw_a=(3,-2,-1,1) if ident[0]=='D' else (3,-2,3,-3)
            raw_b=(-2,3,1,-1) if ident[0]=='D' else (-2,3,-2,2)
            w=raw_a[i]+raw_b[i]
            if w: n+=1
            charge[ds]+=w*s
        assert len(spin)==len(source)
        for i,g in enumerate(source):
            ds=tuple(map(tuple,g['den']))
            assert spin[ds]==fmpq_mpoly(g['num'],sectors.ctx)
            if 'group_weights' in info[col]:
                assert charge[ds]==info[col]['group_weights'][i]*spin[ds]
            weighted[col,i]=str(charge[ds]).replace(' ','')
            sectors.put([orient(v) for v in ds]+[X,X],charge[ds])
        data=list(sectors.collect())
        expected=(out/('P'+col+'.json')).read_bytes()
        assert json.loads(json.dumps(data))==json.loads(expected)
        assert sha256(expected).hexdigest()==info[col]['sha256']
        report['terms'][col]=dict(nonzero_weighted_traces=n,original_groups=len(source),
                                 exact_weighted_sector_reconstruction=True)
    for nc in (2,3,4): chk.color_check(nc)
    report['color_SU']=[2,3,4]
    report['max_scaled_deviation']={str(d):moment(d,raw,meta,groups,weighted,polys) for d in [4,6]}
    write(out/'checks.json',report)
    print(report)
if __name__=='__main__':run(Path(sys.argv[1] if len(sys.argv)>1 else '.').resolve())
