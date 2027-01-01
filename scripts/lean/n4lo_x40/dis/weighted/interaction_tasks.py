"""Compute a basis of the cut color weights and assemble the four-loop DIS sums."""
from collections import Counter
from pathlib import Path
import sys
import sympy as sp
from source import interaction as graphs, jt

COLORS = ('QFA','FFAA','FAAA')
RESULTS = graphs.INPUTS.parent


def basis(group,colors=COLORS,div=graphs.DIV):
    # Each row refers to one cut and one choice of the quartic Lorentz tensors.
    rows=set()
    for _,_,_,w in group['rows']:
        size=len(next(iter(w.values())).split())
        rows.update(zip(*(map(int,w.get(c,'0 '*size).split()) for c in colors),strict=True))
    mat=sp.Matrix(sorted(rows))
    reduced,pivots=mat.rref()
    if not pivots:
        assert not any(mat)
        return {}
    assert mat[:,list(pivots)]*reduced[:len(pivots),:]==mat
    out={}
    for j,c in enumerate(colors):
        if any(mat[:,j]):
            out[c]={colors[b]:str(reduced[i,j]*div[colors[b]]/div[c])
                    for i,b in enumerate(pivots) if reduced[i,j]}
    return out


def plan():
    jobs,relations=[],{}
    counts=Counter()
    for key,t in graphs.inputs().items():
        for top,group in t.items():
            family=key+'/'+top
            for c,terms in basis(group).items():
                counts[c]+=1
                if terms=={c:'1'}:
                    _,meta,_=graphs.projection(key,top,'int'+c)
                    jobs.append(('int'+c,family,meta['source']))
                else:
                    assert c=='FAAA' and set(terms)<=set(COLORS[:2])
                    relations[family]=terms
    assert counts==dict(QFA=56,FFAA=129,FAAA=116)
    assert len(relations)==10 and len({(c,f) for c,f,_ in jobs})==len(jobs)==291
    def order(job):
        c,f,_=job
        key,top=f.split('/')
        return (0 if top.startswith('Mno') else 2 if top.startswith('Md') else 1,
                COLORS.index(c[3:]),key,top)
    return sorted(jobs,key=order),relations


def collect(jobs,relations,c,root):
    if c not in COLORS:
        raise ValueError(c)
    rows={}
    for channel in (COLORS if c=='FAAA' else (c,)):
        checked=jt.read(root/channel/'checked.json')
        expect={color+'/'+f:h for color,f,h in jobs if color=='int'+channel}
        if checked.keys()!=expect.keys():
            raise ValueError((channel,'incomplete coverage',checked.keys()^expect.keys()))
        for name,h in expect.items():
            _,key,top=name.split('/')
            ans=checked[name]
            assert ans['source']==h and ans['ids']==graphs.encode(graphs.inputs()[key][top],channel)[0]
            rows[name]=ans['raw']
    if c=='FAAA':
        for family,terms in relations.items():
            rows['intFAAA/'+family]='+'.join(f"({v})*({rows['int'+k+'/'+family]})" for k,v in terms.items())
    raw=jt.read(RESULTS/c/'raw.json')
    assert set(raw)=={'4q','4g'}
    for key in raw:
        names=['int'+c+'/'+key+'/'+top for top,group in graphs.inputs()[key].items()
               if any(graphs.selected(group,c))]
        assert set(names)=={n for n in rows if n.startswith('int'+c+'/'+key+'/')}
        raw[key]='+'.join('('+v+')' for v in [raw[key],*(rows[n] for n in sorted(names))])
    return raw


if __name__=='__main__':
    assert __debug__
    jobs,relations=plan()
    if len(sys.argv)==2:
        jt.seal(Path(sys.argv[1]),relations)
        for row in jobs:
            print(*row,sep='\t')
    else:
        _,color,root,out=sys.argv
        jt.seal(Path(out),collect(jobs,relations,color,Path(root)))
