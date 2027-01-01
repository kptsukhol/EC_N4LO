"""Nonsinglet identical-fermion exchange source via a charged flavor current.
The mixed source is the real spin/color-stripped interference BEFORE its -2 flavor/statistics weight.
"""
from derive_qqgg import *

def pair(i,j,k,l,w,idx):
 P=add(vs[k],vs[l]);A=add(vs[i],P);B=add(vs[j],P)
 return [Term(1,(idx,A,w),(),tuple(sorted((denname(A),denname(P))))),Term(-1,(w,B,idx),(),tuple(sorted((denname(B),denname(P)))))]

def calculate_i(tag):
 w=vs[tag];A=pair(0,1,2,3,w,'a');B=pair(2,1,0,3,w,'b')
 out=defaultdict(lambda:R.zero)
 for left in A:
  for right in B:
   word=(p1,)+left.word+(p2,)+tuple(reversed(right.word))+(p3,'a',p4,'b')
   out[tuple(sorted(left.den+right.den))]+=left.coeff*right.coeff*trace(word)
 return {','.join(k):str(v.as_expr()) for k,v in out.items() if v}
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,required=True);args=ap.parse_args();args.out.mkdir(parents=True,exist_ok=True)
 for tag in range(4):
  res={'source':'charged flavor nonsinglet, exchange of the two identical quarks in q_A qbar_B q_A qbar_A','tag':tag+1,'convention':'Real spin interference A(12;34) A(32;14)*, with CF(CF-CA/2) stripped; no -2 combined flavor/statistics weight or Born normalization','polynomials':calculate_i(tag)}
  (args.out/('identical_tag%d.json'%(tag+1))).write_text(json.dumps(res,indent=2)+'\n');print(tag+1,len(res['polynomials']))
