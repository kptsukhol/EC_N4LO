"""Exact triangle IBP for massless two-loop five-line propagators.
D=(L^2,(L-P)^2,H^2,(H-P)^2,(L-H)^2), P^2=1.
No known source or observable values enter. Result is rational(eps)*Gamma monomials.
"""
from __future__ import annotations
from paths import workdir
from functools import lru_cache
from math import factorial,comb
from collections import defaultdict
from pathlib import Path
import sympy as s
from sympy.polys.fields import field
from sympy.polys.domains import QQ
import pickle,json,time
F,e=field('ep',QQ);ep=e.as_expr();D=4-2*e
ZERO=F.zero;ONE=F.one
# Laurent-independent Gamma basis, g[n]=Gamma(1+n epsilon).
A=((-2,-2),(-1,4),(1,2));B=((-3,-1),(-1,3),(2,1))

def gshift(x):
 """Gamma(integer+slope epsilon) as a rational times Gamma(1+slope epsilon)."""
 x=F(x);assert x.denom==F.ring.one
 m=int(x.numer.get((0,),0));a=int(x.numer.get((1,),0));assert x==m+a*e
 if a==0:
  if m<=0:raise ValueError(('integer Gamma pole',m))
  return F(factorial(m-1)),{}
 r=ONE
 if m>=1:
  for j in range(1,m):r*=j+a*e
 else:
  for j in range(m,1):r/=j+a*e
 return r,{a:1}
def gammas(nums, dens):
 out=ONE;pows=defaultdict(int)
 for sg,args in [(1,nums),(-1,dens)]:
  for arg in args:
   rr,gg=gshift(arg)
   out=out*rr if sg==1 else out/rr
   for n,v in gg.items():pows[n]+=sg*v
 return out,tuple(sorted((n,v) for n,v in pows.items() if v))
def bubbleargs(a,b):return ([a+b-D/2,D/2-a,D/2-b],[a,b,D-a-b])
def isbadint(x):
 x=F(x)
 return x.denom==F.ring.one and x.numer.degree()<=0 and x.numer.get((0,),0)<=0

def addmaps(out,new,c=ONE):
 for k,v in new.items():out[k]=out.get(k,ZERO)+c*v
 return {k:v for k,v in out.items() if v}

@lru_cache(None)
def boundary(q):
 a,b,c,dd,f=q
 if f<=0:
  if min(a,b,c,dd)<=0:return {}
  m=-f;out={}
  for j in range(m+1):
   pref=F(comb(m,j))
   for h in range(j):pref*=D/2+m-j+h
   N=m-j
   for x in range(N+1):
    for y in range(N-x+1):
     z=N-x-y;aa=a-x;bb=b-y
     if aa<=0 or bb<=0:continue
     coef=pref*F(factorial(N)//(factorial(x)*factorial(y)*factorial(z)))*(-1)**z
     nums=[c+dd-D/2-j,D/2+j-dd+x+z,D/2+j-c+y+z]
     dens=[c,dd,D+2*j-c-dd+N+z]
     bn,bd=bubbleargs(aa,bb);rat,key=gammas(nums+bn,dens+bd)
     out[key]=out.get(key,ZERO)+coef*rat
  return {k:v for k,v in out.items() if v}
 # obtain an equivalent routing with c<=0.
 perms=[q,(b,a,dd,c,f),(c,dd,a,b,f),(dd,c,b,a,f)]
 try:a,b,c,dd,f=next(v for v in perms if v[2]<=0)
 except StopIteration:raise ValueError(('not boundary',q))
 if dd<=0:return {} # H integral then has one positive propagator only
 m=-c;out={}
 for j in range(m+1):
  pref=F(comb(m,j))
  for h in range(j):pref*=D/2+m-j+h
  N=m-j
  for x in range(N+1):
   for y in range(N-x+1):
    z=N-x-y;aa=a-y;bb=b+dd+f-D/2-j-z
    if isbadint(aa) or isbadint(bb):continue
    coef=pref*F(factorial(N)//(factorial(x)*factorial(y)*factorial(z)))*(-1)**z
    nums=[dd+f-D/2-j,D/2+j-f+x+z,D/2+j-dd+y+z]
    dens=[dd,f,D+2*j-dd-f+N+z]
    bn,bd=bubbleargs(aa,bb);rat,key=gammas(nums+bn,dens+bd)
    out[key]=out.get(key,ZERO)+coef*rat
 return {k:v for k,v in out.items() if v}

@lru_cache(None)
def integ(q):
 if min(q)<=0:return boundary(q)
 # triangle IBP div_L (L-H); reduce c+d+f by one on each rhs.
 a,b,c,dd,f=q;den=D-a-b-2*f;out={}
 terms=[((a+1,b,c,dd,f-1),a),((a+1,b,c-1,dd,f),-a),
        ((a,b+1,c,dd,f-1),b),((a,b+1,c,dd-1,f),-b)]
 for qq,cc in terms:
  for k,v in integ(qq).items():out[k]=out.get(k,ZERO)+cc*v/den
 return {k:v for k,v in out.items() if v}

def tosym(m):
 out=0
 for key,rat in m.items():
  g=s.prod(s.gamma(1+n*ep)**v for n,v in key)
  out+=rat.as_expr()*g
 return out

def series(m,n=3):
 # expand only Gamma logs, keeping rational coefficients exact.
 out=0
 for key,r in m.items():
  rs=s.series(r.as_expr(),ep,0,n).removeO()
  mindeg=min(int(t.as_powers_dict().get(ep,0)) for t in s.Add.make_args(s.expand(rs)))
  depth=n-1-min(0,mindeg)
  logg=-s.EulerGamma*ep*sum(k*v for k,v in key)
  for j in range(2,depth+1):logg+=(-1)**j*s.zeta(j)*ep**j*sum(v*k**j for k,v in key)/j
  gs=s.series(s.exp(logg),ep,0,depth+1).removeO()
  out+=s.series(rs*gs,ep,0,n).removeO()
 return s.simplify(s.expand(out))

if __name__=='__main__':
 root=workdir()
 if not (root/'cache').exists():raise SystemExit('No source cache')
 for fn in sorted((root/'cache').glob('*.pkl')):
  outfn=root/'reduced'/fn.name;outfn.parent.mkdir(exist_ok=True)
  if outfn.exists():continue
  rows=pickle.loads(fn.read_bytes());result={};ti=time.time()
  for i,(q,coeff) in enumerate(rows.items()):
   cf=F.from_expr(coeff.subs(s.Symbol('d'),4-2*ep))
   for key,v in integ(q).items():result[key]=result.get(key,ZERO)+cf*v
  result={k:v for k,v in result.items() if v}
  print(fn.stem,'rows',len(rows),'bases',list(result),'seconds',time.time()-ti,flush=True)
  outfn.write_bytes(pickle.dumps({k:v.as_expr() for k,v in result.items()}))
  (outfn.with_suffix('.txt')).write_text(str({k:s.factor(v.as_expr()) for k,v in result.items()}))
