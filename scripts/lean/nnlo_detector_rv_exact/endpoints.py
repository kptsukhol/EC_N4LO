"""Endpoint expansion and shuffle regularization; no divergent term is dropped before the complete sum."""
import sympy as s,pickle,json,sys
from pathlib import Path
from functools import lru_cache
from hyper import *
L=s.symbols('L');from config import OUT as base
@lru_cache(None)
def reg1(w):
 if not w:return {(0,()):s.Integer(1)}
 if w[0]==1:
  if all(a==1 for a in w):return {(len(w),()):1/s.factorial(len(w))}
  sh=dict(shuffle((1,),w[1:]));n=sh.pop(w);out={}
  for (dv,v),c in reg1(w[1:]).items():addto(out,(dv+1,v),c/n)
  for v,m in sh.items():
   for k,c in reg1(v).items():addto(out,k,-s.Rational(m,n)*c)
  return simp(out)
 if w[-1]==0:
  if all(a==0 for a in w):return {}
  sh=dict(shuffle((0,),w[:-1]));n=sh.pop(w);out={}
  for v,m in sh.items():
   for k,c in reg1(v).items():addto(out,k,-s.Rational(m,n)*c)
  return simp(out)
 return {(0,w):s.Integer(1)}

def int_power(n,cf):
 if n==-1:return s.integrate(cf,L)
 return s.expand(sum(a*r**(n+1)*sum((-1)**m*s.factorial(k)/s.factorial(k-m)*L**(k-m)/s.Integer(n+1)**(m+1) for m in range(k+1)) for (k,),a in s.Poly(cf,L).terms()))
@lru_cache(None)
def small(w,N):
 if not w:return s.Integer(1)
 if all(a==0 for a in w):return L**len(w)/s.factorial(len(w))
 kernel=1/r if w[0]==0 else -sum(r**j/s.Integer(w[0])**(j+1) for j in range(N))
 prod=s.expand(kernel*small(w[1:],N))
 out=0
 for term in s.Add.make_args(prod):
  n=term.as_powers_dict().get(r,0)
  if n<N:out+=int_power(n,s.cancel(term/r**n))
 return s.expand(out)

def value(w):
 if not w:return s.Integer(1)
 if 2 in w:return s.Symbol('G'+'_'.join(map(str,w)))
 return zerone_const(w)

def evaluate(prim):
 hi={};lo=0
 for w,q in prim.items():
  a=s.cancel(q.subs(r,1))
  if a.has(s.zoo,s.nan):raise ValueError(('upperpole',w,q))
  for (dv,v),c in reg1(w).items():addto(hi,(dv,v),a*c)
  # rational poles <= 2
  qq=s.series(q,r,0,1).removeO();gg=small(w,3)
  product=s.expand(qq*gg)
  for t in s.Add.make_args(product):
   n=t.as_powers_dict().get(r,0)
   if n<=0:lo+=t
 hi=simp(hi);lo=s.expand(lo)
 constants=s.expand(sum(cf*value(w)*s.Symbol('DIV')**dv for (dv,w),cf in hi.items()))
 print('HI formal',constants,flush=True);print('LO',lo,flush=True)
 if constants.has(s.Symbol('DIV')): print('divergence coefficient',s.collect(constants,s.Symbol('DIV')),flush=True)
 return s.expand(constants-lo)
if __name__=='__main__':
 c=sys.argv[1];k=int(sys.argv[2]);prim=pickle.load(open(base/f'{c}_{k}_outer_primitive.pkl','rb'))
 ans=evaluate(prim);print('RESULT',c,k,ans)
 (base/f'{c}_{k}_endpoint.txt').write_text(str(ans))
