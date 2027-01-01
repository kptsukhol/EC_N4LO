"""Close cross-topology residuals with independent, deeper single-family jobs."""
from ibp import *
import re
from collections import defaultdict
import hashlib

def masters(wd):
    leftover=set()
    for file in (wd/'results').glob('*/kira_*.m'):
        s=file.read_text()
        names=set(re.findall(r'v\d+\[[\-0-9,]+\]',s))
        lhs=set(re.findall(r'(v\d+\[[\-0-9,]+\]) ->',s))
        final=set(l.split()[0] for l in (file.parent/'masters.final').read_text().splitlines())
        leftover.update(names-final-lhs)
    by_family=defaultdict(set)
    for m in leftover:
        by_family[m.split('[')[0]].add(m)
    return by_family


def job(wd,dest,fam,required):
    g=json.loads((wd/'graphs.json').read_text())[fam][1]
    for file in dest.glob(f'*/results/{fam}/kira_close.m'):
        prev=file.parents[2]
        assert (prev/'graphs.sha256').read_text()==hashlib.sha256((wd/'graphs.json').read_bytes()).hexdigest()
        assert 'unreduced integrals: 0.' in (prev/'reduce.log').read_text()
        prior=set((prev/'close').read_text().splitlines())
        exported=set(re.findall(r'(v\d+\[[\-0-9,]+\]) ->',file.read_text()))
        final=set(l.split()[0] for l in (file.parent/'masters.final').read_text().splitlines())
        assert prior<=exported|final
        required=required-prior
    if not required:
        return
    selected=sorted(required)
    vectors=[list(map(int,k.split('[')[1][:-1].split(','))) for k in selected]
    seeds={}
    for row in vectors:
        t=sum(1<<i for i,k in enumerate(row) if k>0)
        r=sum(max(0,k) for k in row)
        s=sum(max(0,-k) for k in row)
        rr,ss=seeds.get(t,(0,0))
        seeds[t]=max(r+1,rr),max(s+1,ss)
    tops=sorted(t for t in seeds if not any(t!=u and t&u==t for u in seeds))
    props=''.join(f'      - ["{vector(v)}",0]\n' for v in g['den'])
    target=dest/fam
    if (target/'results'/fam/'kira_close.m').exists():
        target=dest/(fam+'-'+hashlib.sha256('\n'.join(selected).encode()).hexdigest()[:16])
    cfg=target/'config'
    cfg.mkdir(parents=True,exist_ok=True)
    (target/'graphs.sha256').write_text(hashlib.sha256((wd/'graphs.json').read_bytes()).hexdigest())
    shutil.copyfile(wd/'config/kinematics.yaml',cfg/'kinematics.yaml')
    (cfg/'integralfamilies.yaml').write_text(f"""integralfamilies:
  - name: "{fam}"
    loop_momenta: [k,l,m]
    top_level_sectors: {tops}
    propagators:
{props}""")
    (target/'close').write_text(''.join(t+'\n' for t in selected))
    head='jobs:\n  - reduce_sectors:\n      reduce:\n'
    for t,(r,s) in seeds.items():
        head+=f'        - {{topologies: [{fam}], sectors: [{t}], r: {r}, s: {s}, d: {r-t.bit_count()}}}\n'
    (target/'jobs.yaml').write_text(head+f"""      select_integrals:
        select_mandatory_list:
          - [{fam},close]
      run_initiate: true
      run_triangular: true
      run_back_substitution: true
  - kira2math:
      target:
        - [{fam},close]
""")
    print(fam,len(selected),seeds,flush=True)
    run(target)


if __name__=='__main__':
    wd=Path(sys.argv[1])
    for fam,targets in sorted(masters(wd).items()):
        job(wd,wd/'close',fam,targets)
