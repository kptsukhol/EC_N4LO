"""Combine pure-glue projections, reusing the transverse one- and two-loop polarization subgraphs."""
import argparse
from integrate import *
from verify import verify
from supervisor import BATCHES
from detector_check import check
from compare import polynomial,parse

def load(p):
    return json.loads(p.read_bytes())


def graph_rows(groups):
    rows={}
    for group in groups.values():
        assert not rows.keys() & group['rows'].keys()
        rows.update(group['rows'])
    return rows


def published(path):
    assert digest(path)=='67b431d9b690c2744407fbf1bad46e9f751dced5a1d09c0c614c3fd2628d54d2'
    form=''.join(path.read_text().split()).replace('multzeta[{5,3}]','z5_3')
    form=re.sub(r'Zeta\[(\d)\]',r'z\1',form)
    CF,CA=s.symbols('CF CA')
    ref=s.sympify(form,locals={'ep':e,'Pi':s.pi,'NFV':0,'NF':0,'CF':CF,'CA':CA})
    return {c:normalize(sum(e**j*ref.expand().coeff(CF,c.count('F')).coeff(CA,c.count('A')).coeff(e,j)
                        for j in range(-6,2))) for c in ('FFF','FFA','FAA')}


def check_planar(rows,graphs,totals,colors):
    # Project before any master evaluation. Only 44 of the 82 sources survive.
    keep={}
    for k,(name,g) in graphs.items():
        weights={}
        for c,n in zip(colors,(1,2,4),strict=True):
            a,b=fraction(str(g['colors'].get(c,'0')).replace('(+','(').lstrip('+'))
            add(weights,'P',n*a,b)
        if weights:
            a,b=weights['P']
            coeff=f"({a.str(var='d')})/({b.str(var='d')})"
            keep[k]=(name,dict(g,colors={'P':coeff}))
    assert len(keep)==44 and len(graphs)==82
    direct=sum_rows({k:rows[k] for k in keep},keep)
    for tag,row in direct.items():
        original=sum(n*polynomial(totals[c+tag[1:]]) for c,n in zip(colors,(1,2,4),strict=True))
        assert (polynomial(row)-original).expand()==0,tag


def combine(src,prior,groups,colors):
    old=load(prior)
    verify(src/'vertices.json',old)
    graphs=load(src/'vertices.json')
    prev=graph_rows(old['groups'])
    assert graphs.keys()==prev.keys()=={f'v{i:03d}' for i in range(1,24)}
    weights=load(src/'reweight.json')|load(src/'pure.json')
    assert weights.keys()==graphs.keys()-{'v017','v021'}
    graphs={k:v for k,v in graphs.items() if k in weights}
    for key,(name,g) in graphs.items():
        assert name==prev[key]['id']
        g['colors']=weights[key]
    rows={k:prev[k] for k in weights}
    inputs={name:digest(src/name) for name in ('vertices.json','reweight.json','pure.json')}
    inputs['prior']=digest(prior)
    for label,blocks in groups.items():
        file=src/f'{label}.json'
        data=load(file)
        new=graph_rows(blocks)
        assert new.keys()==data.keys() and not data.keys()&graphs.keys()
        for k,(name,g) in data.items():
            assert name==new[k]['id']
        rows.update(new)
        graphs.update(data)
        inputs[file.name]=digest(file)
    for key,(name,g) in graphs.items():
        g['colors']={c:v for c,v in g['colors'].items() if c in colors}
    totals=sum_rows(rows,graphs)
    assert set(totals)=={c+'_'+k for c in colors for k in ('V','D')}
    if len(colors)==3:
        check_planar(rows,graphs,totals,colors)
    return dict(sha256=inputs,totals=totals)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('src',type=Path)
    p.add_argument('prior',type=Path)
    p.add_argument('ref',type=Path)
    p.add_argument('cross',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--until',choices=('FFF','FFA','FAA'),default='FAA')
    p.add_argument('--replay',action='store_true')
    a=p.parse_args()
    colors=('FFF','FFA','FAA')
    colors=colors[:colors.index(a.until)+1]
    a.out.mkdir(exist_ok=True)
    groups={}
    for label in list(BATCHES)[:len(colors)]:
        fn=a.out/(label+'.integrated.json')
        path=a.src/(label+'.json')
        if a.replay:
            group=load(fn)
            assert group['source']==digest(path)
        else:
            blocks={i:load(Path(label)/str(i)/'reduced.json') for i in range(len(BATCHES[label]))}
            group=dict(source=digest(path),groups=blocks)
        verify(path,group,reduced_only=True)
        groups[label]=group['groups']
        assert graph_rows(group['groups']).keys()==load(path).keys()
        if not a.replay:
            fn.write_text(json.dumps(group,indent=1)+'\n')
    result=combine(a.src,a.prior,groups,colors)
    print('evaluated',list(result['totals']),flush=True)
    ref=published(a.ref)
    result['sha256']['cross']=digest(a.cross)
    cross=load(a.cross)
    result['VVV']={}
    phase=normalize(s.series(s.cos(3*s.pi*e),e,0,8).removeO())
    for c in colors:
        for d in ('V','D'):
            terms=result['totals'][c+'_'+d]['coeff']
            assert all(-6<=int(j)<=1 or not s.sympify(v) for j,v in terms.items())
        residual=(polynomial(result['totals'][c+'_V'])-ref[c]).expand()
        if residual:
            raise ValueError((c,'V mismatch',residual))
        print(c,'V through epsilon^1 verified',flush=True)
        b12=parse(cross['B12_bare'][c])
        assert (b12-parse(cross['V1D2_bare'][c])-parse(cross['V2D1_bare'][c])).expand()==0
        cut=(b12+phase*sum(polynomial(result['totals'][c+'_'+d]) for d in ('V','D'))).expand()
        assert not any(cut.coeff(e,j) for j in range(-12,-6))
        result['VVV'][c]={j:str(cut.coeff(e,j)) for j in range(-6,2)}
    result['hard']=check(a.ref.parent/'anc',cross,result['totals'],colors)
    dest=a.out/(a.until+'.json')
    if a.replay:
        assert json.loads(json.dumps(result))==load(dest)
    else:
        dest.write_text(json.dumps(result,indent=1)+'\n')


if __name__=='__main__':
    assert __debug__
    main()
