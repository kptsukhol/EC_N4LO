"""Emit the four-loop color jobs or sum a complete set of their checked returns."""
from pathlib import Path
import sys
from source import jobs, projection, adjoint, identity, jt


def tasks():
    tables = {k:jobs(k) for k in ('4q','4g')}
    for key,table in tables.items():
        assert len(adjoint.groups(key)) == {'4q':60,'4g':43}[key]
        for top in table.keys()-adjoint.groups(key).keys():
            meta,_ = identity(table[top],key,'FFFA')
            assert not any(v for vs in meta['weights'] for v in vs)
    # Start slow nonplanars early and interleave the two targets.
    for top in sorted(set().union(*(adjoint.groups(k) for k in tables)),reverse=True):
        for key,table in tables.items():
            if top in adjoint.groups(key):
                _,meta,_ = projection(table.get(top,[]),key,top,'adjoint')
                yield 'adjoint',key+'/'+top,meta['source']
    for color,expected in [('FFAA',94),('FAAA',68),('QFA',22)]:
        count = 0
        for key,table in tables.items():
            for top,rows in sorted(table.items(),reverse=True):
                meta,_ = identity(rows,key,color)
                if any(v for vs in meta['weights'] for v in vs):
                    count += 1
                    yield color,key+'/'+top,meta['source']
        assert count == expected


def collect(rows, checked, color):
    expected = {c+'/'+f:h for c,f,h in rows if c == color}
    if not expected or set(checked) != set(expected):
        raise ValueError((color,'missing',sorted(expected.keys()-checked.keys()),
                          'unexpected',sorted(checked.keys()-expected.keys())))
    for name,digest in expected.items():
        assert checked[name]['source'] == digest, name
    raw = {}
    if color == 'adjoint':
        raw = jt.read(jt.ROOT/'results/lean/n4lo_x40/dis/colors/lower/raw.json')
        assert set(raw) == {'2q','2g','3q','3g'}
    for key in ('4q','4g'):
        names = sorted(n for n in expected if n.startswith(color+'/'+key+'/'))
        assert names
        raw[key] = '+'.join('('+checked[n]['raw']+')' for n in names)
    return raw


if __name__ == '__main__':
    assert __debug__
    rows = list(tasks())
    assert len({(color,family) for color,family,_ in rows}) == len(rows) == 287
    if len(sys.argv) == 1:
        for row in rows:
            print(*row,sep='\t')
    else:
        _,color,inputs,output = sys.argv
        jt.seal(Path(output),collect(rows,jt.read(Path(inputs)),color))
