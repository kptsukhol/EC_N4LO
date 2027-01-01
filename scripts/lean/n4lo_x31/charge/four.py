"""Replay the charged four-particle cuts from scalar maps and exact signed masters."""
from hashlib import sha256
import argparse
import json
import lzma
from pathlib import Path

from catalog import dots,extra
from share_vrr import apply,archive,load
from weight import ROOT,evaluate,pair
from dot356 import substitute

HERE = ROOT/'charge'
COLORS = ('FFf','FAf','FFF','FFA','FAA')


def sources(c):
    if c.startswith('O'):
        files = [HERE/'vrr_sources'/f'{c}.json.xz']
        if c!='OFFf':
            files.append(HERE/f'vrr_sources/OG{c[1:]}.json.xz')
        return files
    return [HERE/'vrr_sources'/f'{prefix}{c}.json.xz'
            for prefix in ('P' if c=='FFf' else 'PG')]


def grouped(c):
    coverage,rows = {},[]
    for path in sources(c):
        raw = lzma.decompress(path.read_bytes())
        groups = json.loads(raw)
        coverage[path.name] = dict(sha256=sha256(raw).hexdigest(),groups=len(groups),
                                   terms=sum(len(g['terms']) for g in groups))
        rows.extend(groups)
    return coverage,rows


def integrate(c,cache,known,dotted):
    coverage,rows = grouped(c)
    primary,requests = apply(rows,cache)
    if requests:
        return None
    if c.startswith("O") and "f" not in c:
        from odd_native import substitute as signed_native
        reduced = signed_native(primary,known=known)
    else:
        reduced = extra.substitute(primary,known=known)
    weights = dots.substitute(reduced,dotted)
    substitute(weights)
    result = evaluate(weights,'VRR')
    if result['unresolved'] or 1 not in result['evaluated_part']:
        raise ValueError((c,result['unresolved']))
    result.update(coverage=coverage,weights={k:pair(*v) for k,v in sorted(weights.items())})
    return result


def run(work,energy,dotted,partial,odd,pure):
    files = [energy/f'{name}.xz' for name in ('FFF','first','second')]
    stages = ['first','other']
    colors = COLORS
    if odd or pure:
        stages.append('odd')
        colors = ('OFFf','OFAf')
    if pure:
        stages.extend(('ex','gg'))
        colors = ('OFFF','OFFA','OFAA')
    for name in stages:
        path = work/f'{name}.xz'
        archive(work/name,path,partial=partial)
        files.append(path)
    cache = load(files)
    known = extra.load(extra.EXTRA)
    for c in colors:
        print(c,flush=True)
        result = integrate(c,cache,known,dotted)
        if result is None:
            if not partial:
                raise ValueError(f'incomplete {c}')
            continue
        with lzma.open(work/f'{c}.json.xz','wt') as handle:
            json.dump(result,handle,indent=1)
        print(len(result['weights']),'weights through epsilon',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path)
    p.add_argument('energy',type=Path)
    p.add_argument('dotted',type=Path)
    p.add_argument('--partial',action='store_true')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--odd',action='store_true')
    mode.add_argument('--pure',action='store_true',help='odd FFF, FFA and FAA')
    a = p.parse_args()
    run(a.work,a.energy,a.dotted,a.partial,a.odd,a.pure)
