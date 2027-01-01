"""All mapped exchange traces in d=4 and a deterministic d=6 subset."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json,lzma,sys
from source import sources
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"vrrr_gluon"))
from check import check
from moments import select
from selfenergy import select as insertions


def main(work):
    def read(stem):
        with lzma.open(work/f'{stem}.json.xz','rt') as f:return json.load(f)
    maps=read('routing')
    data=read('projected')
    rows=[[] for _ in data]
    words=set()
    for row,r in zip(sources(),maps,strict=True):
        assert row[0]==r['id'] and r['factor']==4
        rows[r['group']].append((row,r))
        w=''.join(x for x in row[1] if type(x)==str)
        words.add(w.translate(str.maketrans(''.join(dict.fromkeys(w)),'abcd')))
    assert all(rows) and len(maps)==6400 and len(data)==4378
    ids={ident for ident,*_ in insertions()}
    covered=sorted({r['group'] for r in maps if r['id'] in ids})
    assert len(covered)==28 and len(ids)==50 and all((r['id'] in ids)==(r['group'] in covered) for r in maps)
    assert sum(data[i]['num']!='0' for i in covered)==22
    extra={i:g for i,g in select(data) if i not in covered}
    assert len(extra)==5
    (work/'moments.json').write_text(json.dumps(extra))
    table=json.loads((Path(__file__).resolve().parents[4]/'results/lean/n4lo_cf4/reuse/all_chords.json').read_text())
    assert table['basis'][0]=='CF^4' and table['algebra']['universal_rank']==105
    assert all(table['algebra']['words'][w][0]=='1' for w in words)
    total=Counter(sum(v[-1] for v in g['den'])for g in data)
    nonzero=Counter(sum(v[-1] for v in g['den'])for g in data if g['num']!='0')
    assert sum(nonzero.values())==3268
    hashes={k:sha256((work/f'{k}.json.xz').read_bytes()).hexdigest()for k in ('projected','routing')}
    print(json.dumps(dict(records=len(maps),color_words=len(words),groups=total,nonzero=nonzero,
                          self_energy=covered,triangles=list(extra),
                          sha256=hashes,Clifford=[check(data,rows,d,'exchange',4)for d in (4,6)]),indent=2))

if __name__=='__main__':
    assert __debug__
    main(Path(sys.argv[1]))
