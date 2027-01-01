"""Dispatch independent DIS flavor projections and reconstruct all dependent rows."""
from pathlib import Path
from collections import Counter
import sys
from interaction_tasks import basis
from source import sea,jt

COLORS=('Ffff','FFff','FAff','fS','FS','AS','QFF','FFFf','FFAf','FAAf')


def plan():
    jobs,relations=[],{}
    counts=Counter()
    for key,d in sea.inputs().items():
        for top,group in d.items():
            for c,terms in basis(group,COLORS,sea.DIV).items():
                counts[c]+=1
                family=key+'/'+top
                if terms=={c:'1'}:
                    _,meta,_=sea.projection(key,top,'sea'+c)
                    jobs.append(('sea'+c,family,meta['source']))
                else:
                    assert all(COLORS.index(b)<COLORS.index(c) for b in terms)
                    relations[c+'/'+family]=terms
    assert [counts[c] for c in COLORS]==[3,26,26,8,23,25,11,69,73,70]
    assert len({(c,f) for c,f,_ in jobs})==len(jobs)==317 and len(relations)==17
    def order(job):
        color,family,_=job
        key,top=family.split('/')
        size=sum(color[3:] in w for *_,w in sea.inputs()[key][top]['rows'])
        tier=0 if top.startswith('Mno') else 1 if not top.startswith('Md') else 2 if size>=250 else 3
        return tier,COLORS.index(color[3:]),-size,family
    return sorted(jobs,key=order),relations


def collect(jobs,relations,c,root):
    assert c in COLORS
    needed={c}
    for name,terms in relations.items():
        if name.startswith(c+'/'):needed.update(terms)
    rows={}
    for b in sorted(needed):
        checked=jt.read(root/b/'checked.json')
        expect={color+'/'+f:h for color,f,h in jobs if color=='sea'+b}
        if not expect or checked.keys()!=expect.keys():
            raise ValueError((b,'incomplete coverage',checked.keys()^expect.keys()))
        for name,h in expect.items():
            _,key,top=name.split('/')
            ans=checked[name]
            group=sea.inputs()[key][top]
            assert ans['source']==h and ans['ids']==sea.graphs.encode(group,b)[0]
            rows[name[3:]]=ans['raw']
    for name,terms in relations.items():
        b,family=name.split('/',1)
        if b==c:
            assert name not in rows
            rows[name]='+'.join(f"({v})*({rows[t+'/'+family]})" for t,v in terms.items())
    out={}
    for key,d in sea.inputs().items():
        names=[c+'/'+key+'/'+top for top,g in d.items() if any(sea.graphs.selected(g,c))]
        assert set(names)=={n for n in rows if n.startswith(c+'/'+key+'/')}
        if not names:
            assert (key,c)==('4g','Ffff')
        out[key]='+'.join('('+rows[n]+')' for n in sorted(names)) or '0'
    return {c:out}


if __name__=='__main__':
    assert __debug__
    jobs,relations=plan()
    if len(sys.argv)==2:
        jt.seal(Path(sys.argv[1]),relations)
        for row in jobs:print(*row,sep='\t')
    else:
        _,color,root,out=sys.argv
        jt.seal(Path(out),collect(jobs,relations,color,Path(root)))
