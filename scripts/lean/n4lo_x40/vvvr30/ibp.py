"""Run a fixed-invariant Kira reduction from a projected graph."""
from pathlib import Path
import gzip,json,os,shutil,subprocess,sys,signal
from source import vector

ROOT=Path(__file__).resolve().parents[4]/'results/lean/n4lo_x40/vvvr30'


def input_graph(wd,w,extra):
    g=json.loads(gzip.decompress((ROOT/'vertex.json.gz').read_bytes()))[w]
    cfg=wd/'config'
    cfg.mkdir(exist_ok=True,parents=True)
    (cfg/'kinematics.yaml').write_text("""kinematics:
  incoming_momenta: [p1,p3,q]
  momentum_conservation: [q,-p1-p3]
  kinematic_invariants: [[s,2]]
  scalarproduct_rules:
    - [[p1,p1],0]
    - [[p3,p3],0]
    - [[p1+p3,p1+p3],s]
  symbol_to_replace_by_one: s
""")
    sector=sum(1<<j for j,n in enumerate(g['base']) if n)
    props=''.join(f'      - ["{vector(v)}",0]\n' for v in g['den'])
    (cfg/'integralfamilies.yaml').write_text(f"""integralfamilies:
  - name: "vp"
    loop_momenta: [k,l,m]
    top_level_sectors: [{sector}]
    propagators:
{props}""")
    targets=sorted(g['T'].keys()|g['W'].keys())
    (wd/'targets').write_text(''.join(f'vp[{t}]\n' for t in targets))
    tuples=[list(map(int,k.split(','))) for k in targets]
    dots=sum(max(i-1,0) for i in g['base'])+extra
    rank=max(sum(max(-i,0) for i in t) for t in tuples)+extra
    (wd/'jobs.yaml').write_text(f"""jobs:
  - reduce_sectors:
      reduce:
        - {{topologies: [vp], sectors: [{sector}], r: {sum(g['base'])+extra}, s: {rank}, d: {dots}}}
      select_integrals:
        select_mandatory_list:
          - [vp,targets]
      run_initiate: true
      run_triangular: true
      run_back_substitution: true
  - kira2math:
      target:
        - [vp,targets]
""")
    (wd/'graph.json').write_text(json.dumps(g))


def run(wd):
    programs=Path.home()/'programs'
    kira=shutil.which('kira') or str(programs/'kira-3.1/bin/kira')
    os.environ.setdefault('FERMATPATH',str(programs/'fermat/ferl64/fer64'))
    storage=Path(os.environ.get('VV_SCRATCH',wd.parent))
    def size():
        # Kira can remove an intermediate equation file between glob and stat.
        total=0
        for file in storage.rglob('*'):
            try:
                if file.is_file():
                    total+=file.stat().st_size
            except FileNotFoundError:
                pass
        return total
    with (wd/'reduce.log').open('w') as log:
        p=subprocess.Popen([kira,'--parallel=1','jobs.yaml'],cwd=wd,stdout=log,
                           stderr=subprocess.STDOUT,start_new_session=True)
        try:
            while p.poll() is None:
                try:
                    p.wait(3)
                except subprocess.TimeoutExpired:
                    if size()>390*2**20:
                        raise RuntimeError('390 MiB reduction limit')
        finally:
            if p.poll() is None:
                os.killpg(p.pid,signal.SIGTERM)
                p.wait()
    assert p.returncode==0,(p.returncode,wd)
    assert 'unreduced integrals: 0.' in (wd/'reduce.log').read_text()


if __name__=='__main__':
    wd=Path(sys.argv[1])
    input_graph(wd,sys.argv[2],int(sys.argv[3]))
    run(wd)
