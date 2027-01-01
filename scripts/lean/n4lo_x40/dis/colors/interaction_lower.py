"""Independent full third-order control and y² lower DIS rows from the JJ graph table."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import os
import subprocess
import sys
import traceback
import sympy as sp

from interaction import DATA, DIS, DIV, encode, inputs, selected
from forcer.packed import reduce_isp
from lower import CACHE, SETUP
import memory_guard as guard
sys.path.insert(0,str(DIS/'forcer'))
import maps
import sectors


def prepare(root):
    rows={}
    for table in inputs(root/'3.json.gz',3).values():
        for top,group in table.items():
            assert rows.setdefault(top,group['vx'])==group['vx']
    maps.main(root/'maps',rows)
    sectors.generate(root/'maps',rows)


def reduce(task):
    root,key,color=task
    table=inputs(root/'3.json.gz',3)[key]
    files={}
    with TemporaryDirectory(dir=root) as tmp:
        work=Path(tmp)
        (work/'form.set').write_text(SETUP)
        for top,group in table.items():
            if not any(selected(group,color)):continue
            _,raw=encode(group,color)
            mapping=root/'maps'/top
            poly=work/(top+'.poly')
            with (work/'words').open('wb') as f:
                subprocess.run([os.environ['DIS_GLUE']],input=raw,check=True,stdout=f)
            with (work/'words').open('rb') as f,poly.open('wb') as out:
                subprocess.run([CACHE/'trace',mapping.with_suffix('.txt'),mapping.with_suffix('.masks')],
                               stdin=f,stdout=out,check=True)
            if poly.stat().st_size:files[top]=poly
        value=reduce_isp(work,files)
        assert 'lab' in value and 'ep' in value
        result=f'({value})/{DIV[color]}'
        if color!='FFAA':
            base=DATA/'n4lo_x40/dis'
            ref=json.loads((base/('raw.json' if color=='FFFF' else 'colors/lower/raw.json')).read_bytes())[key]
            assert not sp.expand(sp.sympify(result)-sp.sympify(ref)),(key,color)
        (root/(color+key)).write_text(result)
        print(key,color,len(files),'OK',flush=True)
    return True


def worker(task):
    try:
        return reduce(task)
    except Exception:
        traceback.print_exc()
        return False


if __name__=='__main__':
    assert __debug__
    root=Path(sys.argv[1]).resolve()
    prepare(root)
    tasks=[(root,k,c) for c in ('FFAA','FFFA','FFFF') for k in ('3q','3g')]
    guard.WORKER=3*guard.GIB
    if not guard.run(worker,tasks,3):
        raise RuntimeError('Incomplete lower DIS sums')
    out={k:(root/('FFAA'+k)).read_text() for k in ('3q','3g')}
    (root/'third.json').write_text(json.dumps(out,indent=1)+'\n')
