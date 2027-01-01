"""Trace four-gluon and exchange trees sharing three invariant masses."""
from collections import Counter, defaultdict
from pathlib import Path
from time import monotonic
import json
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from gluon.source import groups,compact,run
from exchange.source import groups as exchange


def select(k):
    return len(set(k.split(',')))==6


def sources():
    g,maps = groups()
    records = {'1':[m for m in maps if select(m[-1])]}
    traces = defaultdict(Counter,{k:v for k,v in g.items() if select(k)})
    for n,slots,weight,labels in [(2,[1],-1,'ablr'),(3,[0,1,2],1,'lmrs')]:
        ex,maps = exchange(n,'123456',slots)
        records[str(n)] = [row for row in maps if select(row[-2])]
        rename = dict(zip(labels,'abch',strict=True))
        for k,terms in ex.items():
            if select(k):
                for term,coeff in terms.items():
                    traces[k][tuple(rename.get(v,v) for v in term)] += weight*coeff
    assert len(traces)==54 and not records['3']
    return {k:compact(traces[k]) for k in sorted(traces)},records


def main(work):
    t = monotonic()
    traces,maps = sources()
    (work/'maps.json').write_text(json.dumps(maps)+'\n')
    keys = list(traces)
    (work/'keys.json').write_text(json.dumps(keys)+'\n')
    result = {}
    for i in range(0,len(keys),3):
        batch = {k:traces[k] for k in keys[i:i+3]}
        values = run(work/f'form{i:02}',batch)
        (work/f'form{i:02}/values.json').write_text(json.dumps(values))
        print(i,[len(x) for x in values.values()],monotonic()-t,flush=True)
        result.update(values)
    (work/'source.json').write_text(json.dumps(result)+'\n')


if __name__=='__main__':
    assert __debug__
    main(Path(sys.argv[1]))
