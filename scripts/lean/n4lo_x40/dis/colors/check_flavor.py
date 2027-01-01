"""Recompute the designated fourth-order flavor controls with FORM and FORCER."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import sys

from interaction_lower import DATA, guard, prepare, sea, worker
from weighted.restore import compare


def check(root, controls):
    tables = {'4q': {}, '4g': {}}
    tasks = []
    for name, row in controls.items():
        color,key,top = name.split('/')
        c = color.removeprefix('sea')
        _, source, _ = sea.projection(key,top,color)
        assert source['source'] == row['source'] and source['divisor'] == row['divisor']
        group = tables[key][top] = sea.inputs()[key][top]
        dest = root/color/key/top
        dest.mkdir(parents=True)
        (dest/'maps').symlink_to(root/'maps')
        tasks.append((dest,key,c,{top:group},True))
    prepare(root,tables)
    guard.WORKER = 4*guard.GIB
    if not guard.run(worker,tasks,3):
        raise RuntimeError('incomplete FORCER controls')
    for (dest,key,c,_,_), row in zip(tasks,controls.values(),strict=True):
        compare((dest/(c+key)).read_text(), f"({row['raw']})/{row['divisor']}")
    print(len(tasks), 'FORCER controls agree through the finite term')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    table = json.loads((DATA/'n4lo_x40/dis/weighted/controls.json').read_bytes())
    flavor = {k:v for k,v in table.items() if k.startswith('sea')}
    assert len(flavor) == 15 and {k.split('/')[0][3:] for k in flavor} == set(sea.DIV)
    with TemporaryDirectory() as tmp:
        check(Path(tmp), {k:flavor[k] for k in sys.argv[1:]} if sys.argv[1:] else flavor)
