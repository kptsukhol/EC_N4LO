"""Exact GPL algebra. All GPL kernels use 1/(t-a), including a=1."""
import sympy as s
from functools import lru_cache
from collections import Counter,defaultdict
r,y=s.symbols('r y');Z2,Z3,Z4,Z5=s.symbols('Z2 Z3 Z4 Z5')
letters={0:s.Integer(0),1:s.Integer(1),2:r,3:r-1}
@lru_cache(None)
def shuffle(a,b):
 if not a:return {b:1}
 if not b:return {a:1}
 c=Counter()
 for w,n in shuffle(a[1:],b).items():c[(a[0],)+w]+=n
 for w,n in shuffle(a,b[1:]).items():c[(b[0],)+w]+=n
 return dict(c)
def addto(D,k,v):
 if v!=0:D[k]=D.get(k,0)+v

def simp(D):return {k:s.factor(v) for k,v in D.items() if v!=0 and s.cancel(v)!=0}

def mul(A,B):
 o={}
 for (wi,wo),ca in A.items():
  for (vi,vo),cb in B.items():
   for ii,ni in shuffle(wi,vi).items():
    for oo,no in shuffle(wo,vo).items():addto(o,(ii,oo),ca*cb*ni*no)
 return o

def plus(*args):
 o={}
 for A in args:
  for k,v in A.items():addto(o,k,v)
 return o

def scale(A,q):return {k:q*v for k,v in A.items()}

def powa(A,n):
 out={((),()):s.Integer(1)}
 for k in range(n):out=mul(out,A)
 return out

# regword output key(divergent_log_power,log_r_power,canonical innerword)
@lru_cache(None)
def regword(w):
 if not w:return {(0,0,()):s.Integer(1)}
 if w[0]==2:
  if all(a==2 for a in w):return {(len(w),0,()):1/s.factorial(len(w))}
  prod=dict(shuffle((2,),w[1:]));n=prod.pop(w);out={}
  for (a,b,v),c in regword(w[1:]).items():addto(out,(a+1,b,v),c/n)
  for word,m in prod.items():
   for k,c in regword(word).items():addto(out,k,-s.Rational(m,n)*c)
  return simp(out)
 if w[-1]==0:
  if all(a==0 for a in w):return {(0,len(w),()):1/s.factorial(len(w))}
  prod=dict(shuffle((0,),w[:-1]));n=prod.pop(w);out={}
  for (a,b,v),c in regword(w[:-1]).items():addto(out,(a,b+1,v),c/n)
  for word,m in prod.items():
   for k,c in regword(word).items():addto(out,k,-s.Rational(m,n)*c)
  return simp(out)
 return {(0,0,w):s.Integer(1)}

# convergent MZVs, weight <=5; (a1,...), sum n1>...>nk>0.
def mzv(ind):
 W=sum(ind)
 known={(2,):Z2,(3,):Z3,(4,):Z4,(5,):Z5,
 (2,1):Z3,(3,1):Z4/4,(2,2):3*Z4/4,(2,1,1):Z4,
 (4,1):2*Z5-Z2*Z3,(3,2):3*Z2*Z3-s.Rational(11,2)*Z5,(2,3):s.Rational(9,2)*Z5-2*Z2*Z3,
 (3,1,1):2*Z5-Z2*Z3,(2,2,1):3*Z2*Z3-s.Rational(11,2)*Z5,(2,1,2):s.Rational(9,2)*Z5-2*Z2*Z3,(2,1,1,1):Z5}
 if ind not in known:raise ValueError(('mzv',ind))
 return known[ind]

def zerone_const(w):
 if not w:return s.Integer(1)
 if w[0]!=0 or w[-1]!=1:raise ValueError(('not convergent',w))
 ind=[];k=1
 for a in w:
  if a==0:k+=1
  elif a==1:ind.append(k);k=1
  else:raise ValueError(w)
 return (-1)**len(ind)*mzv(tuple(ind))

@lru_cache(None)
def dlog(q):
 if q==0:return s.Integer(0)
 return s.cancel(s.diff(q,r)/q)

@lru_cache(None)
def regular_R(w):
 out={}
 for (div,lg,v),c in regword(w).items():
  for outer,cv in R(v).items():
   for nw,n in shuffle((0,)*lg,outer).items():addto(out,(div,nw),c*cv*n*s.factorial(lg))
 return simp(out)

@lru_cache(None)
def R(w):
 """G(letters(w); r), for first != r and last !=0, expressed GPL in r."""
 if not w:return {():s.Integer(1)}
 if w[0]==2 or w[-1]==0:raise ValueError(('noncanonical R',w))
 derivative={};a=[r]+[letters[v] for v in w]+[s.Integer(0)]
 for i in range(1,len(w)+1):
  cf=dlog(a[i-1]-a[i])-dlog(a[i+1]-a[i])
  if cf==0:continue
  v=w[:i-1]+w[i:]
  for key,c in regular_R(v).items():addto(derivative,key,cf*c)
 derivative=simp(derivative)
 if any(div!=0 for div,v in derivative):raise ValueError(('noncancelled moving endpoint logs',w,derivative))
 out={}
 for (div,v),cf in derivative.items():
  for pole in [0,1,2]:
   res=s.simplify(s.limit((r-pole)*cf,r,pole))
   if res!=0:
    addto(out,(pole,)+v,res);cf=s.cancel(cf-res/(r-pole))
  if cf!=0:raise ValueError(('new kernel',cf))
 if all(t in (0,2) for t in w):out[()]=zerone_const(tuple(1 if t==2 else 0 for t in w))
 out=simp(out)
 if any(ww and all(t==0 for t in ww) for ww in out):raise ValueError(('divergent small r for R',w,out))
 return out

@lru_cache(None)
def rational_primitive(q,var=y):
 q=s.cancel(q);num,den=s.fraction(q)
 pn=s.Poly(num,var);pd=s.Poly(den,var)
 poly,rem=pn.div(pd);Q=s.integrate(poly.as_expr(),var);res={}
 roots=list(letters.values()) if var==y else [s.Integer(0),s.Integer(1),s.Integer(2),s.Integer(-1)]
 for root in roots:
  fac=pd;order=0
  while fac.eval(root)==0:
   fac,rmd=fac.div(s.Poly(var-root,var));assert rmd.is_zero;order+=1
  if not order:continue
  # Laurent recursion directly from coefficients in shifted variable.
  numsh=s.Poly(num.subs(var,var+root).expand(),var)
  densh=s.Poly(fac.as_expr().subs(var,var+root).expand(),var)
  cs=[]
  for n in range(order):
   cs.append(s.cancel((numsh.nth(n)-sum(densh.nth(k)*cs[n-k] for k in range(1,n+1)))/densh.nth(0)))
  for n,c in enumerate(cs):
   power=n-order
   if power==-1:res[root]=c
   else:Q+=c*(var-root)**(power+1)/(power+1)
 check=s.cancel(q-s.diff(Q,var)-sum(c/(var-a) for a,c in res.items()))
 if check!=0:raise ValueError(('rational remainder',var,q,check))
 return s.factor(Q),res


def primitive_inner(expr):
 """bimodule (innerword,outerword): rational coefficient."""
 pending=dict(expr);out={};inv={v:k for k,v in letters.items()}
 for length in range(max(len(k[0]) for k in pending),-1,-1):
  keys=[key for key in pending if len(key[0])==length]
  print('inner length',length,'keys',len(keys),flush=True)
  for wi,wo in keys:
   q=s.factor(pending.pop((wi,wo)))
   if q==0:continue
   Q,res=rational_primitive(q,y)
   if Q!=0:addto(out,(wi,wo),Q)
   for root,c in res.items():addto(out,((inv[root],)+wi,wo),c)
   if wi and Q!=0:addto(pending,(wi[1:],wo),-Q/(y-letters[wi[0]]))
 return simp(out)


def upper_inner(expr):
 out={}
 for (wi,wo),q in expr.items():
  val=s.cancel(q.subs(y,r))
  if val.has(s.zoo,s.nan):raise ValueError(('endpoint rational pole',wi,q))
  if val==0:continue
  for (dv,ow),co in regular_R(wi).items():
   for nw,n in shuffle(wo,ow).items():addto(out,(dv,nw),val*co*n)
 out=simp(out)
 if any(dv!=0 for dv,v in out):raise ValueError(('upper logs',[(k,v) for k,v in out.items() if k[0]!=0]))
 return {w:v for (dv,w),v in out.items()}

def lower_inner(expr):
 out={}
 for (wi,wo),q in expr.items():
  if any(wi):continue
  val=s.cancel(q.subs(y,0))
  if val.has(s.zoo,s.nan):raise ValueError(('lower rational pole',wi,q))
  addto(out,(len(wi),wo),val/s.factorial(len(wi)))
 out=simp(out)
 if any(dv!=0 for dv,v in out):raise ValueError(('lower logs',out))
 return {w:v for (dv,w),v in out.items()}

def primitive_outer(expr):
 pending=dict(expr);out={}
 for length in range(max(map(len,pending)),-1,-1):
  keys=[key for key in pending if len(key)==length]
  print('outer length',length,'keys',len(keys),flush=True)
  for w in keys:
   q=s.factor(pending.pop(w))
   if q==0:continue
   Q,res=rational_primitive(q,r)
   if Q!=0:addto(out,w,Q)
   for root,c in res.items():addto(out,(int(root),)+w,c)
   if w and Q!=0:addto(pending,w[1:],-Q/(r-w[0]))
 return simp(out)
