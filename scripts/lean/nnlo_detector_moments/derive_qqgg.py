"""Literal generic-d qqgg tree longitudinal sources. No integrated value is input."""
from dataclasses import dataclass
from functools import lru_cache
from collections import defaultdict
from pathlib import Path
import json,time,argparse
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
R,d,*ss=ring('d,s12,s13,s14,s23,s24,s34',QQ)
S={(i,j):x for (i,j),x in zip([(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)],ss)}
vs=[tuple(int(i==j) for j in range(4)) for i in range(4)]
p1,p2,p3,p4=vs;q=(1,1,1,1)
def add(*vec):return tuple(sum(x) for x in zip(*vec))
def neg(v):return tuple(-a for a in v)
def times(n,v):return tuple(n*a for a in v)
@lru_cache(None)
def dot(a,b):
 return sum((QQ(a[i]*b[j]+a[j]*b[i],2)*v for (i,j),v in S.items()),R.zero)
@lru_cache(None)
def trace(word):
 if not word:return R(4)
 if len(word)%2:return R.zero
 inds=[x for x in word if isinstance(x,str)]
 if inds:
  mu=min(inds);i=word.index(mu);word=word[i:]+word[:i];j=word.index(mu,1)
  mid=word[1:j];tail=word[j+1:]
  out=(-1)**len(mid)*d*trace(mid+tail)
  for k in range(len(mid)):out+=2*(-1)**k*trace(mid[:k]+mid[k+1:]+(mid[k],)+tail)
  return out
 a=word[0];out=R.zero
 for j in range(1,len(word)):
  ab=dot(a,word[j])
  if ab:out+=(-1)**(j+1)*ab*trace(word[1:j]+word[j+1:])
 return out
@dataclass(frozen=True)
class Term:
 coeff:int
 word:tuple
 factors:tuple=()
 den:tuple=()
def denname(v):
 nz=[i+1 for i,c in enumerate(v) if c]
 if not nz or len(set(v[i-1] for i in nz))!=1:raise ValueError(v)
 return 's'+''.join(map(str,nz))
def seq(order,w):
 mom={'j':neg(q),'a':p3,'b':p4};gam={'j':w,'a':'a','b':'b'};out=[]
 for place in range(3):
  pos=list(order);pos.insert(place,'j');r1=add(p1,mom[pos[0]]);r2=add(r1,mom[pos[1]])
  out.append(Term(1,(gam[pos[0]],r1,gam[pos[1]],r2,gam[pos[2]]),(),tuple(sorted((denname(r1),denname(r2))))))
 return out
def cubic(w):
 out=[]
 for sign,vert,factors in [(-1,'a',(('b',add(times(2,p3),p4)),)),(1,add(p3,neg(p4)),(('a','b'),)),(1,'b',(('a',add(p3,times(2,p4))),))]:
  out.append(Term(sign,(vert,add(p1,p3,p4),w),factors,('s134','s34')))
  out.append(Term(-sign,(w,add(p2,p3,p4),vert),factors,('s234','s34')))
 return out
def ghost(w):
 return [Term(1,(p3,add(p1,p3,p4),w),(),('s134','s34')),Term(-1,(w,add(p2,p3,p4),p3),(),('s234','s34'))]
def signed(terms,a):return [Term(a*t.coeff,t.word,t.factors,t.den) for t in terms]
def contract_word(word,factors):
 word=list(word);fac=list(factors);coef=R.one
 while any(isinstance(b,str) for a,b in fac):
  i=next(i for i,(a,b) in enumerate(fac) if isinstance(b,str));a,b=fac.pop(i)
  if a==b:coef*=d
  else:
   word=[a if x==b else x for x in word]
   fac=[(a if x==b else x,a if y==b else y) for x,y in fac]
 while fac:
  a,v=fac.pop()
  if a in word:word[word.index(a)]=v
  else:
   inds=[i for i,(x,y) in enumerate(fac) if x==a]
   if len(inds)!=1:raise ValueError(('uncontracted',word,fac,a,v))
   _,w=fac.pop(inds[0]);coef*=dot(v,w)
 if any(word.count(x)!=2 for x in word if isinstance(x,str)):raise ValueError(word)
 return coef*trace(tuple(word))
def sew(A,B):
 return A.coeff*B.coeff*contract_word((p1,)+A.word+(p2,)+tuple(reversed(B.word)),A.factors+B.factors)
def calculate(tag):
 st=time.time();w=vs[tag];a=seq(('a','b'),w);b=seq(('b','a'),w);C=cubic(w);outputs={}
 for color,left,right,sgn in [('FF',a+b,a+b,1),('FA',a+signed(C,-1),b+C,-1),('ghost_sub',ghost(w),ghost(w),-2)]:
  out=defaultdict(lambda:R.zero);count=0
  for A in left:
   for B in right:out[tuple(sorted(A.den+B.den))]+=sgn*sew(A,B);count+=1
  outputs[color]=out
  print('tag',tag+1,color,'pairs',count,'groups',len(out),'monomials',sum(len(v) for v in out.values()),'elapsed',time.time()-st,'cache',trace.cache_info(),flush=True)
 for k,v in outputs['ghost_sub'].items():outputs['FA'][k]+=v
 return {c:{','.join(k):str(v.as_expr()) for k,v in o.items() if v} for c,o in outputs.items()}
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,required=True);ap.add_argument('--tag',type=int,choices=(1,3),required=True);args=ap.parse_args();args.out.mkdir(parents=True,exist_ok=True)
 result={'source':'J -> q(p1) qbar(p2) g(p3) g(p4)','tag':args.tag,'convention':'S_tag=p_tag^mu p_tag^nu H_munu/(g_s^4 N_c trQ^2), color stripped; no 1/2!, Born divisor or energy weight applied','polynomials':calculate(args.tag-1)}
 (args.out/('qqgg_tag%d.json'%args.tag)).write_text(json.dumps(result,indent=2)+'\n')
