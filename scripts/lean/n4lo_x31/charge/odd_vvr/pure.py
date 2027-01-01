"""Build both VA orientations on all 60 abelian and 95 gluon or ghost graphs."""
from odd_vvr import *
import gluons
import concurrent.futures
sys.path.insert(0,str(home/'scripts/lean/n4lo_x40/dis'))
import memory_guard
import resource


def raw():
    for word in g.source.words():
        vertices=list(word)
        vertices[word.rindex('A')]='C'
        vertices[word.rindex('B')]='D'
        mom=dict(A=k,B=l,C=g.neg(k),D=g.neg(l),G=r,J=g.J)
        yield (word,{'FFF':8,**gluons.chords(word)},''.join(vertices),mom,
               [k,l],(),('metric','A','C'),('metric','B','D'))
    yield from gluons.gluons()


def chunk(job):
    wd,graphs=job
    if memory_guard.headroom()<memory_guard.START:
        raise MemoryError('insufficient headroom')
    resource.setrlimit(resource.RLIMIT_AS,(1500<<20,1500<<20))
    run(wd,graphs)
    return json.loads((wd/'odd.json').read_bytes())


if __name__=='__main__':
    assert __debug__
    work=Path(sys.argv[1]).resolve()
    work.mkdir(exist_ok=True)
    graphs=[a for a in raw() if not set(g.prop(a[2],a[3])).intersection(g.source.EXTERNAL)]
    assert len({v[0] for v in graphs})==len(graphs)==155
    assert sum('FFF' in v[1] for v in graphs)==60
    chunks=[(work/f'source{i}',graphs[i::20]) for i in range(20)]
    with concurrent.futures.ProcessPoolExecutor(4) as pool:
        rows=[r for block in pool.map(chunk,chunks) for r in block]
    assert len(rows)==len({v['id'] for v in rows})==1240
    print('physical',len(rows),'nonzero',sum(v['num']!='0' for v in rows))
    (work/'odd.json').write_text(json.dumps(rows,separators=(',',':'))+'\n')
