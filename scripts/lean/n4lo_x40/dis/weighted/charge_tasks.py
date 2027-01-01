"""Two spin-one projections, with independent color columns per topology."""
from pathlib import Path
import subprocess
import sys
import sympy as sp
from interaction_tasks import basis,jt
from charge import graphs
from charge.even import parse,ep
import memory_guard as guard

DIRECT='cVFFff/4q/Md288'
COLORS=('Ffff','QFF','QFA','FFFF','FFff','FAff','FFFA','FFAA','FAAA','FFFf','FFAf','FAAf')


def plan():
    jobs,relations=[],{}
    for top,group in graphs.inputs().items():
        family='4q/'+top
        relations[family]=basis(group,COLORS,graphs.DIV)
        for c,terms in relations[family].items():
            if terms=={c:'1'}:
                for mode in 'BV':
                    color='c'+mode+c
                    _,meta,_=graphs.projection('4q',top,color)
                    jobs.append((color,family,meta['source']))
    def order(row):
        color,family,_=row
        return (0 if family.startswith('4q/Mno') else 2 if family.startswith('4q/Md') else 1,
                COLORS.index(color[2:]),family,color)
    assert set(COLORS)==graphs.DIV.keys() and len(relations)==94
    assert len({(c,f) for c,f,_ in jobs})==len(jobs)
    return sorted(jobs,key=order),relations


def replay(task):
    out,color,root=task
    args=[sys.executable,'-B',Path(__file__).with_name('check.py'),out/(color+'.json.gz'),out/(color+'.json')]
    if root:args.append(root/color)
    return subprocess.run(args).returncode==0


def collect(jobs,relations,out,mode,colors=COLORS):
    controls=jt.read(graphs.DATA/"controls.json")
    active={k for row in relations.values() for c in colors for k in row.get(c,{})}
    rows={}
    for k in active:
        tag='c'+mode+k
        checked=jt.read(out/(tag+'.json'))
        expect={f:h for t,f,h in jobs if t==tag}
        if tag==DIRECT.split('/')[0] and DIRECT not in checked:
            checked[DIRECT]=controls[DIRECT]
        assert set(checked)=={tag+'/'+f for f in expect}
        for family,h in expect.items():
            name=tag+'/'+family
            ans=checked[name]
            if name in controls:
                assert parse(ans['raw'])==parse(controls[name]['raw'])
            group=graphs.inputs()[family.split('/')[1]]
            assert ans['source']==h and ans['ids']==graphs.g.encode(group,k)[0]
            rows[k,family]=parse(ans['raw'])
    born=4*(3-2*ep)*(1 if mode=='B' else 2-2*ep)
    norm=sp.series(1/born,ep,0,5).removeO()
    result=jt.read(graphs.DATA/(mode+'.json'))
    assert len(result)==10
    for c in colors:
        raw=sp.expand(sum(sp.Rational(q)*rows[k,family] for family,row in relations.items()
                          for k,q in row.get(c,{}).items()))
        assert sp.cancel(raw*ep**4).is_polynomial(ep)
        value=sp.expand(norm*raw)
        result[c]=str(sum(value.coeff(ep,i)*ep**i for i in range(-4,1)))
    return result


if __name__=='__main__':
    assert __debug__
    jobs,relations=plan()
    assert len(jobs)==914 and sum(map(len,relations.values()))==484
    if len(sys.argv)==2:
        Path(sys.argv[1]).write_text(''.join(f'{c}\t{f}\t{h}\n' for c,f,h in jobs))
    else:
        assert sys.argv[1]=='--assemble'
        out,*source=map(Path,sys.argv[2:])
        root,=source or [None]
        out.mkdir(exist_ok=True,parents=True)
        if root:
            expected={c+'/'+f for c,f,_ in jobs}
            seen={str(p.parent.relative_to(root)) for p in root.glob('c*/4q/M*/answer.json')}
            seen.add(DIRECT)
            if expected!=seen:
                raise ValueError(('coverage',len(seen),len(expected),sorted(expected^seen)[:5]))
        guard.WORKER=3*guard.GIB
        tasks=[(out,k,root) for k in sorted({c for c,_,_ in jobs})]
        if not guard.run(replay,tasks,4):raise RuntimeError('incomplete charge replay')
        for mode in 'BV':
            jt.seal(out/(mode+'4.json'),collect(jobs,relations,out,mode))
