from itertools import permutations
from pathlib import Path
import json, sympy as s
families={
1:['e1','s12','s123','s124','s13'],2:['e1','s12','s123','s124','s23'],3:['e1','s12','s123','s13','s24'],4:['e1','s12','s123','s134','s14'],5:['e1','s12','s123','s23','s34'],6:['e1','s12','s13','s24','s34'],7:['e1','s123','s124','s23','s24'],8:['e1','s123','s134','s34','s13']}
indices={1:['00000','00110','10110'],2:['00000','00110','10011','10110'],3:['00000','10101'],4:['00000','00110','01111','10110'],5:['00000','10101'],6:['00000','01111'],7:['00000','01100','01111','10110','11001','11100'],8:['00000','01100','11010','11100']}
orbits={'B':[],'A':['s123','s124'],'C':['e1','s123','s24'],'E':['e1','s123','s124'],'X':['s12','s14','s123','s134'],'Z':['s12','s13','s24','s34']}
def apply(v,p):return v[0]+''.join(map(str,sorted(p[int(i)-1] for i in v[1:])))
def canonical(fam,idx):
 den=[v for v,n in zip(families[fam],idx) for _ in range(int(n))]
 for name,rep in orbits.items():
  for p in permutations([1,2,3,4]):
   if sorted(apply(v,p) for v in den)==sorted(rep):
    J=s.Matrix([[int(p[i]==j+1)-int(p[i]==4) for j in range(3)] for i in range(3)])
    assert abs(J.det())==1
    return {'family':f'RR{fam:02d}','indices':[1]*4+list(map(int,idx)),'denominators':den,'orbit':name,'permutation_old_to_new':list(p),'affine_loop_map_det':int(J.det())}
 raise ValueError((fam,idx,den))
records=[canonical(i,idx) for i in indices for idx in indices[i]]
assert len(records)==27
if __name__=='__main__':
 import argparse
 ap=argparse.ArgumentParser(description='Exact outgoing-particle orbit maps.');ap.add_argument('--out',type=Path,default=Path(__file__).resolve().parents[3]/'results/lean/nnlo_detector_rr_analytic/master_permutations.json');a=ap.parse_args()
 for r in records:print(r)
 a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(records,indent=2)+'\n')
