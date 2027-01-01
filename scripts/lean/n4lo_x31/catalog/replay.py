"""Archive and replay signed VRR reductions, before the final basis change."""
import argparse
import json
import lzma
from pathlib import Path
from tempfile import TemporaryDirectory

import batch
from .native import load, orbit, prepare


ARCHIVE = Path(__file__).resolve().parents[4]/'results/lean/n4lo_x31/catalog/native.json.xz'
INPUTS = ('group.json','targets','jobs.yaml','config/kinematics.yaml',
          'config/integralfamilies.yaml','prefer')
OUTPUTS = ('results/ps/masters','results/ps/kira_targets.m')


def summary(keys, known):
    rows = {}
    for key in keys:
        row = known[orbit(key)]
        if any(k.startswith('native') for k in row):
            raise ValueError('unresolved master')
        rows[key] = {name:[[str(t) for t in (p/b.leading_coefficient()).coeffs()] for p in (a,b)]
                     for name,(a,b) in row.items()}
    return rows


def record(inputs, root):
    keys = [k for k in json.loads(inputs.read_text()) if k.startswith('native')]
    needed = {orbit(k) for k in keys}
    projects = {}
    seen = set()
    # Replacements carrying a preferred basis supersede the first two pilots.
    for path in sorted(root.glob('*/status.json'),reverse=True):
        if not json.loads(path.read_text())['exported']:
            continue
        folder = path.parent
        labels = json.loads((folder/'group.json').read_text())
        targets = {orbit(k) for k in labels}
        if targets & (needed-seen):
            projects[folder.name] = {f:(folder/f).read_text() for f in INPUTS+OUTPUTS
                                     if f!='prefer' or (folder/f).exists()}
            seen.update(targets)
    if seen != needed:
        raise ValueError(f'Missing {len(needed-seen)} orbits')
    return dict(rows=summary(keys,load(root)),projects=projects)


def restore(data, root, cpu=None):
    for name,project in data['projects'].items():
        if Path(name).name!=name or name in ('.','..'):
            raise ValueError(name)
        path = root/name
        path.mkdir()
        for f in INPUTS+(OUTPUTS if cpu is None else ()):
            if f=='prefer' and f not in project:
                continue
            (path/f).parent.mkdir(parents=True, exist_ok=True)
            (path/f).write_text(project[f])
        # The seeds vary by project. Independently reconstruct all propagators,
        # cut slots, momentum signs, top sectors and literal targets.
        with TemporaryDirectory() as tmp:
            check = Path(tmp)
            prepare(check,json.loads(project['group.json']))
            for f in ('targets','config/kinematics.yaml','config/integralfamilies.yaml'):
                if project[f] != (check/f).read_text():
                    raise ValueError(f'Inconsistent {name}/{f}')
        if cpu is None:
            (path/'status.json').write_text('{"exported":true}\n')
        else:
            batch.execute(path,[name],cpu)
            if not json.loads((path/'status.json').read_text())['exported']:
                raise ValueError(f'Kira failed for {name}')
    known = load(root)
    if summary(data['rows'],known) != data['rows']:
        raise ValueError('replayed coefficients differ')
    return known


def replay(archive=ARCHIVE, solve=None):
    with lzma.open(archive,'rt') as src:
        data = json.load(src)
    if solve:
        root,cpu = solve
        Path(root).mkdir(parents=True)
        return restore(data,Path(root),int(cpu))
    with TemporaryDirectory() as tmp:
        return restore(data,Path(tmp))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    group = p.add_mutually_exclusive_group()
    group.add_argument('--record',metavar=('INPUTS','PROJECTS'),nargs=2,type=Path)
    group.add_argument('--solve',metavar=('NEW_DIRECTORY','CPU'),nargs=2)
    args = p.parse_args()
    if args.record:
        data = record(*args.record)
        with TemporaryDirectory() as tmp:
            restore(data,Path(tmp))
        ARCHIVE.write_bytes(lzma.compress(json.dumps(data,sort_keys=True,separators=(',',':')).encode()))
    result = replay(solve=args.solve)
    with lzma.open(ARCHIVE,'rt') as src:
        data = json.load(src)
    print(len(data['rows']),'sources,',len(result),'orbits,',len(data['projects']),'projects')
