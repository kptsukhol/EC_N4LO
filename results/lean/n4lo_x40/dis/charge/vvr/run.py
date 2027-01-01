"""Project and integrate the connected parity-even two-loop three-parton charge cut."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import traceback

ROOT=Path(__file__).resolve().parent
HOME=Path(os.environ.get('EC_HOME',Path.home()/'EC_N4LO')).resolve()
SRC=HOME/'scripts/lean/n4lo_x31'
V=Path(os.environ.get('EC_COLOR','/tmp/x31-vvrcolor')).resolve()
BASE=Path(os.environ.get('BASE','/tmp/x31-vvr')).resolve()
KERNEL=Path.home()/'programs/WolframEngine/15.0/Executables/WolframKernel'
sys.path.insert(0,str(HOME/'scripts/lean/n4lo_x40/dis'))
import memory_guard as guard
# counts before and after the neutral gluon is removed, scalar targets, Ward tests
COUNTS={'FFf':(24,12,615,8),'FAf':(44,18,969,13),'FFA':(354,168,3545,104),
        'FAA':(338,146,3054,96),'FFF':(200,100,3103,60)}


def project(c,work):
    source=(work/'abelian' if c=='FFF' else V/('fs' if c.endswith('f') else 'gl'))
    rows=[r for r in json.loads((source/'fixed.json').read_text()) if c in r['colors']]
    assert len(rows)==len({r['id'] for r in rows})
    ward=[r for r in rows if 'W:' in r['id']]
    charge=[]
    for r in rows:
        if 'W:' in r['id']: continue
        tag=int(r['id'].split(':')[-1])
        if tag==3: continue
        assert tag in (1,2)
        i=r['basis'][tag-1].index(1)
        x=['(1*u+1*v)','(1*u+1*w)','(1*v+1*w)'][i]
        assert r['den'].startswith(x+'*')
        charge.append(dict(r,den=x+'*'+r['den']))
    n=len(set().union(*(r['num'].keys() for r in charge)))
    found=(len(rows)-len(ward),len(charge),n,len(ward))
    assert found==COUNTS[c],(found,COUNTS[c])
    print(c,found,flush=True)
    (work/'charge').mkdir(exist_ok=True)
    (work/'charge/fixed.json').write_text(json.dumps(charge+ward))


def worker(task):
    try:
        return run_worker(task)
    except Exception:
        traceback.print_exc()
        return False


def run_worker(task):
    work,c=task
    os.sched_setaffinity(0,{cpu[c]})
    work.mkdir(exist_ok=True)
    os.chdir(work)
    dirs=['fs','fsclose']+([] if c.endswith('f') else ['gl','glclose'])
    os.environ.update(X31VVR=str(work),BASE=str(BASE),SRC='charge',COLOR=c,COLORS=c,TMPDIR=str(work),
                      TABLES=' '.join(str(V/k) for k in dirs),EC_COLOR=str(V),EC_HOME=str(HOME))
    def execute(stage,*cmd,at=work):
        stamp=work/(stage+'.ok')
        if stamp.exists():return
        with (work/(stage+'.log')).open('w') as log:
            print(c,stage,flush=True)
            cmd=['/usr/bin/time','-f','elapsed=%e rssKB=%M',*cmd]
            subprocess.run(cmd,cwd=at,stdout=log,stderr=subprocess.STDOUT,check=True)
        stamp.touch()
    if not args.replay and c=='FFF':
        execute('abelian',sys.executable,'-B',ROOT/'abelian.py')
        assert not (work/'abelian/jobs.yaml').exists()
    if not args.replay:project(c,work)
    lib=SRC/'vvr_color_integration'
    files=['anc','relations.json','PE.t']
    if not args.replay:files+=['ward.json','swap','garland.wl','hv.raw']
    files += [k+'.'+f for k in ['PA','NA','NB','PE'] for f in ['m','c','bc','fixed']]
    for k in files+['gpl.wl']:
        link=work/k
        path=(lib if k=='gpl.wl' else V)/k
        if not link.exists():link.symlink_to(path)
        assert link.resolve(strict=True)==path.resolve()
    if args.replay:
        archive=ROOT/c if c!='FFf' else ROOT.parent/'vvr_FFf'
        rows=archive if c!='FFf' else archive/c
    else:
        rows=work/c
        for stage in ['project','ward','probe']:
            execute(stage,KERNEL,'-noprompt','-script',SRC/'vvr_color'/(stage+'.wls'))
    execute('integrate','bash',lib/'integrate.sh',rows)
    scratch=Path(next(s.split()[-1] for s in (work/'integrate.log').read_text().splitlines() if s.startswith('VVR scratch ')))
    if args.replay:
        assert (scratch/'series.wl').read_bytes()==(archive/'series.wl').read_bytes()
        print('replayed',c,flush=True)
        return True
    code=(lib/'helicity.wls').read_text()
    assert code.count('(1/t[#1]).#2')==1
    (work/'charge_helicity.wls').write_text(code.replace('(1/t[#1]).#2','({1,1,0}/t[#1]^2).#2'))
    execute('helicity',KERNEL,'-noprompt','-script',work/'charge_helicity.wls')
    execute('compare',KERNEL,'-noprompt','-script',lib/'compare.wls',at=scratch)
    for f in ['series.wl','numeric.wl','comparison.wl']:
        out=work/f
        if not out.exists():out.symlink_to(scratch/f)
        assert out.read_bytes()==(scratch/f).read_bytes()
    print('complete',c,flush=True)
    return True


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('colors',nargs='+',choices=COUNTS)
    parser.add_argument('--jobs',type=int,choices=[1,2],default=1)
    parser.add_argument('--replay',action='store_true',help='Integrate the stored rows and compare the exact answer')
    args=parser.parse_args()
    assert len(set(args.colors))==len(args.colors)
    os.environ.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',
                      OMP_THREAD_LIMIT='1',KMP_STACKSIZE='2M',MALLOC_ARENA_MAX='2')
    assert guard.START>=20*guard.GIB and guard.RESERVE>=5*guard.GIB
    cores=sorted(os.sched_getaffinity(0))
    cpu={c:cores[(i+13)%len(cores)] for i,c in enumerate(args.colors)}
    guard.WORKER=4100000000
    # Wolfram reserves substantial virtual address space on startup.
    # Limit combined resident memory separately over all child processes.
    available=guard.headroom
    def monitored():
        todo=[os.getpid()]
        rss=0
        for p in todo:
            try:
                todo.extend(map(int,Path(f'/proc/{p}/task/{p}/children').read_text().split()))
                rss+=int(Path(f'/proc/{p}/statm').read_text().split()[1])*os.sysconf('SC_PAGE_SIZE')
            except (FileNotFoundError,ProcessLookupError):pass
        return 0 if rss > 4*guard.GIB else available()
    guard.headroom=monitored
    print('spare GiB',round(guard.headroom()/guard.GIB,2),flush=True)
    folder='replay_' if args.replay else 'work_'
    todo=[(Path.cwd()/(folder+c),c) for c in args.colors]
    # Independent bounded queue. No lock on unrelated DIS submission.
    sys.exit(0 if guard._run(worker,todo,args.jobs) else 1)
