"""Color projections of one-line exchanges, before adding interaction graphs."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

DIS = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(DIS))
from batch import jobs
from forward import diagrams
from colors.chords import _word, weight

DATA = DIS.parents[3]/'results/lean/n4lo_cf4/reuse/all_chords.json'
TABLE = json.loads(DATA.read_bytes())
assert TABLE['basis'] == ['CF^4','CF^3 CA','CF^2 CA^2','CF CA^3','dF4.dA4/NF']
SCALE = {'FFFA':2, 'FFAA':4, 'FAAA':24, 'QFA':1}


def placements(rows, key, color):
    col = list(SCALE).index(color)+1
    out = {}
    for row in rows:
        j, seq, edges, _ = row
        values = []
        for spin, _ in diagrams(seq,edges,key.endswith('g')):
            word = _word(row,key,spin)
            labels = dict(zip(dict.fromkeys(word),'abcd',strict=True))
            name = ''.join(labels[x] for x in word)
            entry = TABLE['algebra']['words'][name]
            assert Fraction(entry[1]) == weight(row,key,spin)
            v = Fraction(entry[col])*SCALE[color]
            assert v.denominator == 1
            values.append(int(v))
        assert j not in out and values
        out[j] = values
    return out


def identity(rows, key, color=None):
    ids = [row[0] for row in rows]
    digest = sha256(json.dumps(rows).encode()).hexdigest()
    if color is None:
        return dict(ids=ids, source=digest), None
    weights = placements(rows,key,color)
    meta = dict(color=color, subset='exchange', divisor=SCALE[color], base=digest,
                table=sha256(DATA.read_bytes()).hexdigest(), weights=[weights[i] for i in ids])
    return dict(ids=ids, source=sha256(json.dumps(meta).encode()).hexdigest(), **meta), weights


def inventory():
    tables = {k:jobs(k) for k in ('4q','4g')}
    out = {}
    for color in SCALE:
        groups = {}
        for key, table in tables.items():
            for top, rows in table.items():
                meta, _ = identity(rows,key,color)
                counts = Counter(v for vs in meta['weights'] for v in vs)
                groups[f'{key}/{top}'] = dict(source=meta['source'], counts=dict(sorted(counts.items())),
                                             nonzero=sum(counts.values())-counts[0])
        assert sum(sum(g['counts'].values()) for g in groups.values()) == 7310
        out[color] = groups
    return out


if __name__ == '__main__':
    assert __debug__
    print(json.dumps(inventory(), indent=1))
