"""Derive the bi-GPL integrand and exact inner/outer antiderivatives from frozen coefficients."""
import sympy as s,json,pickle,time,sys
from pathlib import Path
from hyper import *
x=s.symbols('x');ly,lz,lx,lr,lv=s.symbols('ly lz lx lr lv')
from config import OUT as base, SOURCE
D=json.load(open(SOURCE))
# represent logs and F2 in bi-GPL algebra
one={((),()):s.Integer(1)}
I=lambda *w:{(tuple(w),()):s.Integer(1)}
O=lambda *w:{((),tuple(w)):s.Integer(1)}
rep={ly:I(0),lx:O(1),lr:O(0),lv:I(1),lz:plus(O(0),I(2))}
# Li2(x=1-r)=Z2+G01(r)-G0(r)*G1(r)
Li2x=plus(scale(one,Z2),O(0,1),scale(mul(O(0),O(1)),-1))
# F2=-G01(y)+G0(y)G1(y)+log(r)G3(y)+G32(y)-log(r)G0(y)-G0(y)G2(y)-Li2x
F2=plus(scale(I(0,1),-1),mul(I(0),I(1)),mul(O(0),I(3)),I(3,2),scale(mul(O(0),I(0)),-1),scale(mul(I(0),I(2)),-1),scale(Li2x,-1))

def convert(ex):
 out={}
 for p,cf in s.Poly(s.expand(ex),ly,lz,lx,lr,lv).terms():
  sub=scale(one,cf.subs(x,1-r))
  for sym,power in zip((ly,lz,lx,lr,lv),p):
   if power:sub=mul(sub,powa(rep[sym],power))
  out=plus(out,sub)
 return simp(out)

def symcf(col,name,k):
 if str(k) not in D[col][name]:return s.Integer(0)
 q=s.sympify(D[col][name][str(k)])
 q=s.factor((q+q.subs(y,1-x-y))/2)
 q=s.apart(q,y).subs(x+y,1-y)
 return s.factor(q)

def build(col,k):
 ell=lx+ly+lz;raw=0
 for name in ('Bub1','BubX'):
  L=ell+(lx if name=='BubX' else 0)
  sf={-1:1,0:2-L,1:4-2*L+L**2/2,2:8-4*L+L**2-L**3/6}
  for i in range(-1,3):
   if k-i in sf:raw+=symcf(col,name,i)*sf[k-i]
 ans=convert(raw)
 q0=s.factor(symcf(col,'Box6YZ',0)/x)
 if k==0:ans=plus(ans,mul(convert(q0),F2))
 if k==1:
  q1=s.factor(symcf(col,'Box6YZ',1)/x)
  if col=='FF':
   P=4*x+4*(x-x*x/2)/(1-y)-2*(1-y)-4-2*lx+2*lv
  else:
   P=-4*x+(2*x*x-2*x)/(1-y)+2*(1-y)+2+lx-lv-2*lr+2*ly
  # Check the integration-by-parts certificate including its upper boundary.
  assert s.factor(s.diff(P,x)+s.diff(P,lx)/x-s.diff(P,lr)/(1-x)-q0)==0
  assert s.factor(P.subs(x,1-y).subs({lx:lv,lr:ly},simultaneous=True))==0
  # d_x F3 = (1/x+1/z) F2 -log(y)^2/(2z)-log(z)^2/[2(1-z)]
  A=q1+(2-ell)*q0-P*(1/x+1/(1-x-y))
  B=P*(ly**2/(2*(1-x-y))+lz**2/(2*(x+y)))
  ans=plus(ans,mul(convert(A),F2),convert(B))
 return simp(ans)

if __name__=='__main__':
 col=sys.argv[1];k=int(sys.argv[2]);start=time.time()
 expr=build(col,k)
 print('built',col,k,len(expr),'seconds',time.time()-start,flush=True)
 with open(base/f'{col}_{k}_integrand.pkl','wb') as f:pickle.dump(expr,f)
 prim=primitive_inner(expr)
 print('primitive built',len(prim),'seconds',time.time()-start,flush=True)
 with open(base/f'{col}_{k}_inner_primitive.pkl','wb') as f:pickle.dump(prim,f)
 hi=upper_inner(prim);lo=lower_inner(prim);outer=simp(plus(hi,scale(lo,-1)))
 print('inner integrated',len(outer),'seconds',time.time()-start,flush=True)
 with open(base/f'{col}_{k}_outer_integrand.pkl','wb') as f:pickle.dump(outer,f)
 po=primitive_outer(outer)
 print('outer integrated',len(po),'seconds',time.time()-start,flush=True)
 with open(base/f'{col}_{k}_outer_primitive.pkl','wb') as f:pickle.dump(po,f)
