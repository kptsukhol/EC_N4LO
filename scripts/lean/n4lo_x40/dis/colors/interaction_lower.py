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
import sea
import memory_guard as guard
sys.path.insert(0,str(DIS/'forcer'))
import maps
import sectors


def prepare(root,tables):
    rows={}
    for table in tables.values():
        for top,group in table.items():
            assert rows.setdefault(top,group['vx'])==group['vx']
    maps.main(root/'maps',rows)
    sectors.generate(root/'maps',rows)


def reduce(task):
    root,key,color,table,flavor=task
    if not any(any(selected(group,color)) for group in table.values()):
        assert flavor and (key,color) in [('2g','FFFf'),('3g','FFff')]
        (root/(color+key)).write_text('0')
        return True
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
                subprocess.run([os.environ.get('DIS_PLAIN',CACHE/'trace'),mapping.with_suffix('.txt'),mapping.with_suffix('.masks')],
                               stdin=f,stdout=out,check=True)
            if poly.stat().st_size:files[top]=poly
        value=reduce_isp(work,files)
        assert ('lab' in value)==(key[0]!='4')
        divisor=sea.divisor(key,color) if flavor else DIV[color]
        result=f'({value})/{divisor}'
        if not flavor and color!='FFAA':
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
    flavor=sys.argv[2:]==['--flavor']
    assert flavor or len(sys.argv)==2
    if flavor:
        tables={k:v for n in [2,3] for k,v in sea.inputs(root/f'{n}.json.gz',n).items()}
        channels={2:('FFFf',),3:('FFff','FS','FFAf','FFFf')}
    else:
        tables=inputs(root/'3.json.gz',3)
        channels={3:('FFAA','FFFA','FFFF')}
    prepare(root,tables)
    tasks=[(root,k,c,tables[k],flavor) for n,cols in channels.items() for c in cols for k in (f'{n}q',f'{n}g')]
    guard.WORKER=3*guard.GIB
    if not guard.run(worker,tasks,3):
        raise RuntimeError('Incomplete lower DIS sums')
    if flavor:
        out={c[4-n:]:{f'{n}{t}':(root/f'{c}{n}{t}').read_text() for t in 'qg'}
             for n,cols in channels.items() for c in cols}
    else:
        out={k:(root/('FFAA'+k)).read_text() for k in ('3q','3g')}
    (root/('flavor.json' if flavor else 'third.json')).write_text(json.dumps(out,indent=1)+'\n')
