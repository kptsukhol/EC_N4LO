"""Kira 3 direct cut projects, using (q-p1)^2-1 = -x1 on the input cut."""
from pathlib import Path
import sys, json

X = [0]*5
KIN = """kinematics:
  incoming_momenta: [q]
  outgoing_momenta: [p]
  momentum_conservation: [p,q]
  kinematic_invariants:
    - [qs, 2]
  scalarproduct_rules:
    - [[q,q],qs]
  symbol_to_replace_by_one: qs
"""

def momentum(v,n):
    # p_n = q-k1-...-k_(n-1), and l=k4 for VRR.
    coeff=[v[n-1]]+[a-v[n-1] for a in v[:n-1]]+v[n:]
    assert len(coeff)==5
    return ''.join(('+' if a>0 else '-')+s for a,s in zip(coeff,['q','k1','k2','k3','k4'])
                   for _ in range(abs(a))).lstrip('+')


def write(out,n,group,windows,truncate,also=()):
    config=out/'config'
    config.mkdir(parents=True)
    ds=group['den']
    tag=X in ds
    cuts=[[int(i==j) for i in range(5)] for j in range(n)]
    props=cuts+ds+group['extra']
    assert len(props)==14
    top=(1<<(n+len(ds)))-1
    (config/'kinematics.yaml').write_text(KIN)
    (config/'integralfamilies.yaml').write_text(f"""integralfamilies:
  - name: ps
    loop_momenta: [k1,k2,k3,k4]
    top_level_sectors: [{top}]
    cut_propagators: {list(range(1,n+1))}
    propagators:
"""+''.join('      - [q-k1,qs]\n' if v==X else f'      - [{momentum(v,n)},0]\n' for v in props))
    targets=[]
    for g in [group,*also]:
        assert g['den']==ds and g['extra']==group['extra']
        for p,coef in g['terms']:
            nu=[1]*n+g['pow']+[-a for a in p]
            targets.append('ps['+','.join(map(str,nu))+']')
    assert len(set(targets))==len(targets)
    (out/'targets').write_text('\n'.join(targets)+'\n')
    (out/'group.json').write_text(json.dumps(dict(n=n,input_sign=-1 if tag else 1,
                                                   source=group,also=also,windows=windows,truncate=truncate))+'\n')
    red=''.join('        - {topologies: [ps], sectors: [%d], r: %d, s: %d, d: %d}\n'
                % (top,n+len(ds)+dots,rank,dots) for dots,rank in windows)
    (out/'jobs.yaml').write_text(f"""jobs:
  - reduce_sectors:
      reduce:
{red}      truncate_sp:
        - {{topologies: [ps], l: {truncate}}}
      select_integrals:
        select_mandatory_list:
          - [ps,targets]
      run_symmetries: true
      run_initiate: true
      run_firefly: true
  - kira2math:
      target:
        - [ps,targets]
""")


if __name__=='__main__':
    data=json.loads(Path(sys.argv[1]).read_text())
    group=data[int(sys.argv[2])]
    write(Path(sys.argv[3]),14-len(group['den'])-len(group['extra']),group,
          [list(map(int,w.split(':'))) for w in sys.argv[4].split(',')],int(sys.argv[5]))
