"""Massless one-mass box and all four-denominator numerator monomials."""
from itertools import product
from pathlib import Path
p=Path('config')
p.mkdir()
(p/'kinematics.yaml').write_text("""kinematics:
  incoming_momenta: [p1,p2,p3]
  outgoing_momenta: [q]
  momentum_conservation: [q,p1+p2+p3]
  kinematic_invariants:
    - [s, 2]
    - [t, 2]
    - [qq, 2]
  scalarproduct_rules:
    - [[p1,p1],0]
    - [[p2,p2],0]
    - [[p3,p3],0]
    - [[p1,p2],s/2]
    - [[p2,p3],t/2]
    - [[p1,p3],(qq-s-t)/2]
  symbol_to_replace_by_one: qq
""")
(p/'integralfamilies.yaml').write_text("""integralfamilies:
  - name: bx
    loop_momenta: [k]
    top_level_sectors: [15]
    propagators:
      - [k,0]
      - [k+p1,0]
      - [k+p1+p2,0]
      - [k+p1+p2+p3,0]
""")
Path('targets').write_text(''.join('bx['+','.join(str(1-i) for i in inds)+']\n'
    for inds in product(range(5),repeat=4) if sum(inds)<=4))
Path('jobs.yaml').write_text("""jobs:
  - reduce_sectors:
      reduce:
        - {topologies: [bx], sectors: [15], r: 5, s: 4, d: 1}
      select_integrals:
        select_mandatory_list:
          - [bx,targets]
      run_symmetries: true
      run_initiate: true
      run_triangular: true
      run_back_substitution: true
  - kira2math:
      target:
        - [bx,targets]
""")
