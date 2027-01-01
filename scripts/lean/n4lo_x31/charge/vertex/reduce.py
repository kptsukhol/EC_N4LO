"""Three-loop form factors. Positive-square convention at 2p1.p2=1, unit massless cuts."""
from pathlib import Path
import argparse,resource
import json, os, re, shutil, subprocess, sys, time, traceback
from collections import defaultdict

import memory_guard as guard

KINE = """kinematics:
  incoming_momenta: [p1,p2,q]
  momentum_conservation: [q,-p1-p2]
  kinematic_invariants: [[s,2]]
  scalarproduct_rules:
    - [[p1,p1],0]
    - [[p2,p2],0]
    - [[p1+p2,p1+p2],s]
  symbol_to_replace_by_one: s
"""


def vector(v):
    assert len(v)==5 and any(v) and all(isinstance(a,int) for a in v)
    return ''.join(('+' if k>0 else '-') + p for p,k in zip(('p1','p2','k','l','m'),v)
                   for _ in range(abs(k))).lstrip('+')


def indices(t):
    a = tuple(map(int,t.split(',')))
    assert len(a)==12
    return a


def targets(g):
    return sorted(g['D'].keys()|g['V'].keys())


def project(wd,graphs,more=0):
    cfg=wd/'config'
    cfg.mkdir(parents=True,exist_ok=True)
    (cfg/'kinematics.yaml').write_text(KINE)
    fam='integralfamilies:\n'
    seeds='jobs:\n  - reduce_sectors:\n      reduce:\n'
    selection=''
    for f,(gid,g) in graphs.items():
        assert re.fullmatch('v[0-9]+',f)
        base=g['base']
        sector=sum(1<<i for i,x in enumerate(base) if x>0)
        assert len(g['den'])==len(base)==12 and min(base)>=0
        fam+=f'  - name: "{f}"\n    loop_momenta: [k,l,m]\n    top_level_sectors: [{sector}]\n    propagators:\n'
        fam+=''.join(f'      - ["{vector(v)}",0]\n' for v in g['den'])
        ts=targets(g)
        assert ts
        (wd/f).write_text(''.join(f'{f}[{t}]\n' for t in ts))
        maxima={}
        for t in ts:
            ns=indices(t)
            assert all(a<=b for a,b in zip(ns,base)),(gid,t,base)
            dot=sum(max(0,n-1) for n in ns)
            rank=sum(max(0,-n) for n in ns)
            maxima[dot]=max(maxima.get(dot,0),rank)
        windows=[(d,r) for d,r in maxima.items() if not any(u>d and b>=r for u,b in maxima.items())]
        windows.append((max(maxima)+1,1))
        for dots,rank in windows:
            dots+=more
            r=sector.bit_count()+dots
            seeds+=f'        - {{topologies: [{f}], sectors: [{sector}], r: {r}, s: {max(rank,1)+more}, d: {dots}}}\n'
        selection+=f'          - [{f},{f}]\n'
    (cfg/'integralfamilies.yaml').write_text(fam)
    if all(gid.startswith(('chord_','gluon_','four','vtriangle','quartic')) for gid,g in graphs.values()) and not more:
        truncation=1+min(sum(n>0 for n in indices(t))-sum(max(0,-n) for n in indices(t))
                         for gid,g in graphs.values() for t in targets(g))
        assert truncation in (4,5)
    else:
        truncation=3
    (wd/'jobs.yaml').write_text(seeds+"""      truncate_sp:
        - {topologies: [], l: """+str(truncation)+"""}
      select_integrals:
        select_mandatory_list:
"""+selection+"""      run_initiate: true
      run_triangular: true
      run_back_substitution: true
  - kira2math:
      target:
"""+selection)
    (wd/'graphs.json').write_text(json.dumps(graphs))


def worker(task):
    wd,families=task
    try:
        selected={k:graphs[k] for k in families}
        if not (wd/'graphs.json').exists():
            project(wd,selected,args.extra)
        assert json.loads((wd/'graphs.json').read_bytes())==selected
        if (wd/'success').is_file():
            return True
        if shutil.disk_usage(wd).free < 14*guard.GIB:
            raise OSError('low scratch')
        stack=int(os.getenv('VERTEX_STACK_KB',2048))*1024
        resource.setrlimit(resource.RLIMIT_STACK,(stack,stack))
        resource.setrlimit(resource.RLIMIT_CORE,(0,0))
        programs=Path.home()/'programs'
        kira=programs/'kira-3.1/bin/kira'
        env=dict(os.environ,FERMATPATH=str(programs/'fermat/ferl64/fer64'),MALLOC_ARENA_MAX='2',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
        start=time.monotonic()
        print('start',wd,len(families),sum(len(targets(g)) for _,g in selected.values()),flush=True)
        with (wd/'reduce.log').open('w') as log:
            ret=subprocess.run(['/usr/bin/time','-f','time=%e rssKB=%M','timeout','-k','5','1800',kira,'--parallel=1','jobs.yaml'],cwd=wd,env=env,stdout=log,stderr=subprocess.STDOUT)
        assert ret.returncode==0 and 'unreduced integrals: 0.' in (wd/'reduce.log').read_text(),(wd,ret.returncode)
        for f in families:
            assert (wd/'results'/f/f'kira_{f}.m').exists(),f
        (wd/'success').write_text(str(time.monotonic()-start))
        print('done',wd,round(time.monotonic()-start,1),flush=True)
        return True
    except Exception:
        traceback.print_exc()
        return False


if __name__=='__main__':
    assert __debug__
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('file',type=Path)
    p.add_argument('work',type=Path)
    p.add_argument('--extra',type=int,default=0)
    p.add_argument('--workers',type=int,choices=(1,2,3),default=3)
    p.add_argument('--families',nargs='+')
    args=p.parse_args()
    graphs=json.loads(args.file.read_bytes())
    picked=args.families or list(graphs)
    assert set(picked)<=graphs.keys() and len(set(picked))==len(picked)
    groups=defaultdict(list)
    for k in picked:
        g=graphs[k][1]
        groups[sum(b>0 for b in g['base'])].append(k)
    tasks=[(args.work/str(n),groups[n]) for n in sorted(groups,reverse=True)]
    guard.WORKER=8*guard.GIB//args.workers
    print('spare GiB',round(guard.headroom()/guard.GIB,1),'tasks',tasks,flush=True)
    sys.exit(0 if guard._run(worker,tasks,args.workers) else 1)
