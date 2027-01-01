"""Regenerate and verify three-loop two-particle V and D scalar targets."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from openline import *
from polarization import emit
from pure import pure
from chords import run_chords,graph,words
from cubic import run_cubic
from gluons import run_gluons
from clifford import verify
from cubic_check import check
from gluons_check import run_checks
from census import compare
import argparse

def read(stem):return json.loads(Path(stem+'.json').read_text())
def write(stem,rows):
    text=json.dumps(rows,separators=(',',':'))+'\n'
    Path(stem+'.json').write_text(text)
    print(stem,sha256(text.encode()).hexdigest(),flush=True)
def perform(args):
    dest=args.out.resolve()
    dest.mkdir(parents=True,exist_ok=True)
    os.chdir(dest)
    os.environ['TMPDIR']=str(dest)
    if not args.verify_only:
        run(dest)
        emit(dest)
    basic=read('open')|read('proper')
    assert list(basic)==[f'v{i:03d}' for i in range(1,24)]
    write('vertices',basic)
    verify('open.json',list(sources()))
    if args.fermionic:return
    if not args.verify_only:
        run_chords(dest)
        run_cubic(dest)
        run_gluons(dest)
        pure()
    verify('chords.json',[graph(w) for w in words()])
    check()
    run_checks()
    compare(*(read(stem) for stem in ('open','proper','pure','reweight','chords','cubic','gluons')))
    for name in ('chords','cubic','gluons'):
        extra=read(name)
        assert basic.keys().isdisjoint(extra)
        basic.update(extra)
    assert list(basic)==[f'v{i:03d}' for i in range(1,85)]
    for name in ('reweight','pure'):
        for key,multipliers in read(name).items():
            row=basic[key][1]['colors']
            assert row.keys().isdisjoint(multipliers)
            row.update(multipliers)
    write('all_vertices',basic)
def job(task):
    try:perform(task[0]);return True
    except Exception:traceback.print_exc();return False
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--fermionic',action='store_true')
    p.add_argument('--verify-only',action='store_true',help='reuse the individual json streams')
    args=p.parse_args()
    memory_guard.WORKER=1450<<20
    raise SystemExit(0 if memory_guard.run(job,[(args,)],1) else 1)
