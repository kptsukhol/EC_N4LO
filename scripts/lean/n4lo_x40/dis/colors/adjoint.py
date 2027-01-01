"""Bare one-CA forward source, combining exchange, cubic, gluon and ghost cuts."""
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
import json
from . import gauge, gauge_words
from .exchange import identity as exchange_identity
from compact import source
from forcer.backend import route


@lru_cache(maxsize=2)
def groups(key):
    result = defaultdict(list)
    for row in gauge.records(int(key[0]),key[1]):
        result[row['top']].append(row)
    ids = [(r['jj'],r['cut']) for group in result.values() for r in group]
    assert len(set(ids)) == len(ids)
    if key in ('4q','4g'):
        assert len(ids) == {'4q':4788,'4g':6720}[key]
    return dict(result)


def vertices(records):
    for row in records:
        lines, cut = row['hard'], row['cut']
        yield route(lines[:cut]+lines[cut+1:]).vx


def identity(rows, key, top):
    base, weights = exchange_identity(rows, key, 'FFFA')
    records = groups(key)[top]
    ids = [[r['jj'],r['cut']] for r in records]
    signature = dict(exchange=base['source'], gauge=sha256(json.dumps(records).encode()).hexdigest())
    meta = dict(base, color='adjoint', subset='exchange+cubic+gluon+ghost', cuts=ids, hashes_in=signature,
                source=sha256(json.dumps(signature).encode()).hexdigest())
    return meta, weights


def emit(rows,key,top,weights,out):
    source(rows,key,out,weights)
    # Keep the memory cost of the Clifford-word dictionary bounded. The C++
    # reader merges identical words and expands shared products across groups.
    records = groups(key)[top]
    for i in range(0,len(records),12):
        gauge_words.source(records[i:i+12],out)
