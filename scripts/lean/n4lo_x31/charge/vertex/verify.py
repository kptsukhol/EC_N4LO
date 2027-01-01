"""Replay archived master maps, source identities and Laurent assembly at generic d."""
from integrate import *
from catalog import signature,apply,UNIT

def verify(graphs_file, result, *, reduced_only=False):
    graphs=json.loads(graphs_file.read_bytes())
    assert result['source']==digest(graphs_file)
    rows={}
    for group in result['groups'].values():
        assert not rows.keys() & group['rows'].keys()
        rows.update(group['rows'])
        ids=set()
        for name,info in group['master_maps'].items():
            f,nu=decode(name)
            assert f in group['rows'] and set(nu)<={0,1}
            matrix=info['matrix']
            assert abs(s.Matrix(matrix).det())==1
            ref=match.read()[info['row']]
            assert sorted(apply(v,matrix) for v in ref['cuts'])==sorted(UNIT[:2])
            den=[v for v,n in zip(graphs[f][1]['den'],nu,strict=True) if n]
            assert signature(ref['den'],matrix)==signature(den,UNIT)
            ids.add(str(info['row']))
        for row in group['rows'].values():
            assert (row['D'].keys()|row['V'].keys()) <= ids
    assert rows.keys()==graphs.keys()
    if not reduced_only:
        assert json.loads(json.dumps(sum_rows(rows,graphs)))==result['totals']
    print(len(rows),'rows and',sum(r['count'] for r in rows.values()),'targets verified')


if __name__=='__main__':
    import lzma
    assert __debug__
    path=Path(sys.argv[2])
    data=lzma.decompress(path.read_bytes()) if path.suffix=='.xz' else path.read_bytes()
    verify(Path(sys.argv[1]),json.loads(data))
