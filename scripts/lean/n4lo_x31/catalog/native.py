"""Incremental Kira seeds on the actual remaining sectors, including cut dots."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import re
import shutil
import sys

import batch
from cut_kira import write
from sectors import canonical, orient, U
from . import apply
from .collect import X, add, identify, parse_head, rules


def split(key):
    n, props, nu = json.loads(key[6:])
    return n, tuple(map(tuple,props)), tuple(nu)


def orbit(key):
    n, props, nu = split(key)
    active = [(v,k) for v,k in zip(props,nu[n:]) if k]
    # Fix the detected leg even when X occurs only as a numerator.
    ds = tuple(sorted(v for v,k in active if k>0 or v==X))
    _, mat = canonical(n,ds)
    cuts = tuple(sorted((mat[i],a) for i,a in enumerate(nu[:n])))
    assert sorted(mat[:n]) == sorted(U[:n])
    assert not any(v==X for v,k in active) or mat[0] == U[0]
    dens = tuple(sorted((orient(apply(v,mat)),a) for v,a in active))
    return cuts,dens


def prepare(out, keys):
    n, props, _ = split(keys[0])
    seeds = {}
    targets = []
    preferred = set()
    for key in keys:
        nn, ps, nu = split(key)
        assert (nn,ps) == (n,props) and len(nu)==14
        # A rank-one Kira master can instead be represented by a tagged dot.
        for slot in [None]+[j for j,a in enumerate(nu) if a>0 and j>=n and props[j-n]!=X]:
            corner = tuple(int(a>0)+int(slot==j) for j,a in enumerate(nu))
            if not identify(n,props,corner)[0].startswith('native'):
                preferred.add('ps['+','.join(map(str,corner))+']')
        mask = sum(1<<i for i,a in enumerate(nu) if a>0)
        dots = sum(max(0,a-1) for a in nu)
        rank = sum(max(0,-a) for a in nu)
        d,r = seeds.get(mask,(0,0))
        seeds[mask] = max(d,dots+1),max(r,rank,2)
        targets.append('ps['+','.join(map(str,nu))+']')
    # Preserve the original off-shell propagators, including unoccupied slots.
    truncate = min([8]+[t.bit_count()-r+1 for t,(d,r) in seeds.items()])
    write(out,n,dict(den=list(map(list,props)),extra=[],terms=[]),[(1,2)],truncate)
    fam = out/'config/integralfamilies.yaml'
    fam.write_text(re.sub('top_level_sectors: .*','top_level_sectors: '+str(sorted(seeds)),fam.read_text()))
    jobs = out/'jobs.yaml'
    red = ''.join('        - {topologies: [ps], sectors: [%d], r: %d, s: %d, d: %d}\n'
                  % (t,t.bit_count()+dots,rank,dots) for t,(d,r) in sorted(seeds.items())
                  for dots,rank in ([(d-1,r),(d,1)] if d>1 else [(d,r)]))
    config = re.sub(r'        - \{topologies: .*\n',red,jobs.read_text(),count=1)
    if preferred:
        (out/'prefer').write_text('\n'.join(sorted(preferred))+'\n')
        config = config.replace('      select_integrals:', '      preferred_masters: "prefer"\n      select_integrals:')
    jobs.write_text(config)
    (out/'targets').write_text('\n'.join(targets)+'\n')
    (out/'group.json').write_text(json.dumps(keys)+'\n')


def load(root):
    if Path(root).is_file():
        from .replay import replay
        return replay(root)
    known = {}
    for status in sorted(Path(root).glob('*/status.json')):
        try:
            state = json.loads(status.read_text())
        except (FileNotFoundError, json.JSONDecodeError):
            continue
        if not state['exported']:
            continue
        path = status.parent
        keys = json.loads((path/'group.json').read_text())
        targets = [parse_head(line) for line in (path/'targets').read_text().splitlines()]
        assert [split(k)[2] for k in keys] == targets
        reduced = rules(path,targets)
        for key in keys:
            n,props,nu = split(key)
            _,sgn = identify(n,props,nu)
            row = {}
            for v,(p,q) in reduced[nu].items():
                name,sign = identify(n,props,v)
                add(row,name,sgn*sign*p,q)
            if key in row:
                continue
            sig = orbit(key)
            if sig not in known or not any(k.startswith('native') for k in row):
                known[sig] = row
    # Seed-boundary terms in one export can already have a literal reduction in another.
    changed = True
    while changed:
        changed = False
        for row in known.values():
            for key in list(row):
                if not key.startswith('native'):
                    continue
                child = known.get(orbit(key))
                if child is None or any(k.startswith('native') for k in child):
                    continue
                a,b = row.pop(key)
                for name,(p,q) in child.items():
                    add(row,name,a*p,b*q)
                changed = True
    return known


def pair_sum(key, known):
    """Use s_ij = s_ijk − s_ik − s_jk on simple cuts when all three rows exist."""
    n,ps,nu = split(key)
    if any(t != 1 for t in nu[:n]) or sum(min(t,0) for t in nu) != -1:
        return
    i = nu.index(-1)-n
    v = ps[i]
    if sorted(v) != [0,0,0,1,1] or any(v[n:]):
        return
    for j,w in enumerate(ps):
        if (nu[n+j] <= 0 or sorted(w) != [0,0,1,1,1] or any(w[n:])
                or any(x>y for x,y in zip(v,w))):
            continue
        a = list(nu)
        a[n+i] = 0
        a[n+j] -= 1
        pinch = identify(n,ps,tuple(a))[0]
        if not pinch.startswith('native') or orbit(pinch) not in known:
            continue
        row = known[orbit(pinch)].copy()
        for pair in combinations([k for k,m in enumerate(w) if m],2):
            vec = tuple(int(k in pair) for k in range(5))
            if vec == v:
                continue
            # Pass only the active signed powers to the symmetry lookup.
            changed = ps[:i]+(vec,)+ps[i+1:]
            child = known.get(orbit(identify(n,changed,nu)[0]))
            if child is None:
                break
            for name,(p,q) in child.items():
                add(row,name,-p,q)
        else:
            return row


def substitute(weights, root):
    """Apply the available rows to a dict of (numerator,denominator) FLINT pairs."""
    known = load(root)
    result = {}
    for key,(a,b) in weights.items():
        row = known.get(orbit(key)) if key.startswith('native') else None
        if row is None and key.startswith('native'):
            row = pair_sum(key, known)
        if row is None:
            add(result,key,a,b)
        else:
            for name,(p,q) in row.items():
                add(result,name,a*p,b*q)
    return result


def run(file, root, cpus):
    root.mkdir(parents=True, exist_ok=True)
    inputs = [k for k in json.loads(file.read_text()) if k.startswith('native')]
    covered = {orbit(k) for fn in root.glob('*/group.json') for k in json.loads(fn.read_text())}
    groups = defaultdict(list)
    for k in inputs:
        sig = orbit(k)
        if sig not in covered:
            groups[split(k)[:2]].append(k)
            covered.add(sig)
    print('input',len(inputs),'new targets',sum(map(len,groups.values())),'jobs',len(groups),flush=True)
    def worker(i):
        for keys in list(groups.values())[i::len(cpus)]:
            if shutil.disk_usage(root).free < 14*2**30:
                raise OSError('insufficient scratch')
            label = sha256(json.dumps(keys).encode()).hexdigest()[:16]
            out = root/label
            try:
                prepare(out,keys)
            except FileExistsError:
                # Another worker can claim a queued group via config.mkdir.
                if (out/'group.json').exists() and json.loads((out/'group.json').read_text())==keys:
                    continue
                raise
            batch.execute(out,[label],cpus[i])
    if not cpus or len(set(cpus)) != len(cpus):
        raise ValueError(cpus)
    with ThreadPoolExecutor(len(cpus)) as pool:
        list(pool.map(worker,range(len(cpus))))
    rows = load(root)
    pending = [k for k in inputs if orbit(k) not in rows]
    children = {key for row in rows.values() for key in row if key.startswith('native')}
    print(len(inputs)-len(pending),'of',len(inputs),'mapped, new native labels',len(children))
    return int(bool(pending or children))


if __name__ == '__main__':
    sys.exit(run(Path(sys.argv[1]),Path(sys.argv[2]),list(map(int,sys.argv[3].split(',')))))
