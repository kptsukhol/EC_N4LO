"""Exact colored shuffle/stuffle/distribution relations through weight four. No numerical reconstruction."""
import sympy as s,itertools
from collections import Counter,defaultdict
from functools import lru_cache
from hyper import shuffle,addto
log2,Z2,Z3,Z4=s.symbols('log2 Z2 Z3 Z4')
@lru_cache(None)
def norm(w):
 if not w:return {():s.Integer(1)}
 if w[0]==1:
  if all(a==1 for a in w):return {}
  ss=dict(shuffle((1,),w[1:]));m=ss.pop(w);out={}
  # divergent G1 assigned zero under shuffle regularization
  for v,n in ss.items():
   for k,c in norm(v).items():addto(out,k,-s.Rational(n,m)*c)
  return {k:s.expand(v) for k,v in out.items() if v!=0}
 if w[-1]==0:
  if all(a==0 for a in w):return {}
  ss=dict(shuffle((0,),w[:-1]));m=ss.pop(w);out={}
  for v,n in ss.items():
   for k,c in norm(v).items():addto(out,k,-s.Rational(n,m)*c)
  return {k:s.expand(v) for k,v in out.items() if v!=0}
 return {w:s.Integer(1)}
def normsum(D):
 out={}
 for w,c in D.items():
  for v,n in norm(w).items():addto(out,v,c*n)
 return {k:s.expand(v) for k,v in out.items() if v!=0}
def indices(w):
 k=1;prev=1;out=[]
 for a in w:
  if a==0:k+=1
  else:out.append((k,prev*a));prev=a;k=1
 if k!=1:raise ValueError(w)
 return tuple(out)
def word(ind):
 a=1;out=[]
 for n,c in ind:a*=c;out.extend([0]*(n-1)+[a])
 return tuple(out)
@lru_cache(None)
def stuff(a,b):
 if not a:return {b:1}
 if not b:return {a:1}
 out=Counter()
 for w,c in stuff(a[1:],b).items():out[(a[0],)+w]+=c
 for w,c in stuff(a,b[1:]).items():out[(b[0],)+w]+=c
 for w,c in stuff(a[1:],b[1:]).items():out[((a[0][0]+b[0][0],a[0][1]*b[0][1]),)+w]+=c
 return out

def gstuffle(a,b):
 aa,bb=indices(a),indices(b)
 return {word(v):s.Integer((-1)**(len(aa)+len(bb)+len(v)))*n for v,n in stuff(aa,bb).items()}

def words(n):return [w for w in itertools.product((-1,0,1),repeat=n) if w[-1]!=0 and w[0]!=1]
def comps(n):
 if n==0:return [()]
 return [(k,)+t for k in range(1,n+1) for t in comps(n-k)]

def solve_weight(W,target=None):
 ww=words(W);idx={w:i for i,w in enumerate(ww)}
 eqs=[]
 def row(D,c=0):
  D=normsum(D);a=[s.Rational(0)]*(len(ww)+1)
  for w,n in D.items():a[idx[w]]+=n
  a[-1]=-s.expand(c).subs(Z2**2,s.Rational(5,2)*Z4);eqs.append(a)
 for aweight in range(1,W):
  for a in words(aweight)+([(1,)] if aweight==1 else []):
   for b in words(W-aweight):
    D=dict(shuffle(a,b))
    for w,n in gstuffle(a,b).items():addto(D,w,-n)
    row(D)
 # distribution from sums colors = 2^(depth-W) pure mzv
 from hyper import mzv
 for ns in comps(W):
  if ns[0]<2:continue
  D={}
  for cols in itertools.product((-1,1),repeat=len(ns)):
   w=word(tuple(zip(ns,cols)));addto(D,w,(-1)**len(ns))
  row(D,s.Rational(2)**(len(ns)-W)*mzv(ns))
 # known pure MZVs / single polylogs
 from hyper import zerone_const
 for w in ww:
  if -1 not in w:row({w:1},zerone_const(w))
 # products lower weights known ζ2² and log2*...? avoid unknown individual
 # G01=-z2,G0-1=z2/2; products fix weight4
 if W==4:
  for a,av in [((0,1),-Z2),((0,-1),Z2/2)]:
   for b,bv in [((0,1),-Z2),((0,-1),Z2/2)]:row(shuffle(a,b),av*bv)
 print('equations',len(eqs),'vars',len(ww),flush=True)
 M=s.Matrix(eqs);RR,piv=M.rref();print('rank',len(piv),flush=True)
 sol={}
 for i,j in enumerate(piv):
  if j==len(ww):raise ValueError('inconsistent')
  sol[ww[j]]=s.expand(-RR[i,-1]-sum(RR[i,k]*s.Symbol('E'+'_'.join(map(str,ww[k]))) for k in range(j+1,len(ww)) if RR[i,k]))
 def reduce(D):
  ans=0
  for w,c in normsum(D).items():ans+=c*sol.get(w,s.Symbol('E'+'_'.join(map(str,w))))
  return s.expand(ans).subs(Z2**2,s.Rational(5,2)*Z4)
 return reduce,sol
if __name__=='__main__':
 red,sol=solve_weight(4)
 T={(0,-1,1,1):1,(0,1,-1,1):1,(0,1,1,-1):1}
 U={(0,0,-1,1):1,(0,0,1,-1):1}
 V={(0,1,0,-1):1}
 print('T',red(T));print('U',red(U));print('V',red(V))
 Q={}
 for coef,di in [(-56,T),(44,U),(36,V)]:
  for w,n in di.items():addto(Q,w,coef*n)
 print('COMBO',red(Q))
 red3,_=solve_weight(3);print('S',red3({(0,-1,1):-1,(0,1,-1):-1}))
