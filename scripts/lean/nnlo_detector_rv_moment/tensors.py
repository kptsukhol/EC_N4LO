"""d-dimensional CDR contractions of the Garland et al. tensor basis.
hep-ph/0206067 equations 2.12--2.14. Current contraction w remains d-dimensional.
"""
from functools import lru_cache
from dataclasses import dataclass
from paths import RESULT
import sympy as s
D,x,y,z=s.symbols('d x y z')
p1=(1,0,0);p2=(0,1,0);p3=(0,0,1);q=(1,1,1);ps=[p1,p2,p3]
sij={(0,1):x,(0,2):y,(1,2):z}
def plus(a,b):return tuple(ai+bi for ai,bi in zip(a,b))
@lru_cache(None)
def dot(a,b):return sum((a[i]*b[j]+a[j]*b[i])*v/2 for (i,j),v in sij.items())
@lru_cache(None)
def trace(word):
 if not word:return s.Integer(4)
 if len(word)%2:return s.Integer(0)
 inds=[v for v in word if isinstance(v,str)]
 if inds:
  mu=min(inds);i=word.index(mu);ww=word[i:]+word[:i];j=ww.index(mu,1);mid=ww[1:j];tail=ww[j+1:]
  out=(-1)**len(mid)*D*trace(mid+tail)
  for k in range(len(mid)):out+=2*(-1)**k*trace(mid[:k]+mid[k+1:]+(mid[k],)+tail)
  return s.expand(out)
 return s.expand(sum((-1)**(j+1)*dot(word[0],word[j])*trace(word[1:j]+word[j+1:]) for j in range(1,len(word))))
@dataclass(frozen=True)
class Term:
 c:object
 word:tuple
 fac:object=None # gluon index in a vector dot rather than in a gamma matrix

def scale(ts,a):return [Term(s.sympify(a)*t.c,t.word,t.fac) for t in ts]
def tensor(w):
 tj={}
 for j,pj in enumerate(ps,1):
  wj=dot(w,pj);qj=2*dot(q,pj)
  tj[f'A1{j}']=[Term(wj,(p3,),p1),Term(-y*wj/2,('a',)),Term(qj/4,('a',p3,w))]
  tj[f'A2{j}']=[Term(wj,(p3,),p2),Term(-z*wj/2,('a',)),Term(qj/4,(w,p3,'a'))]
 tj['B']=[Term(z,(w,),p1),Term(z/2,('a',p3,w)),Term(-y,(w,),p2),Term(-y/2,(w,p3,'a'))]
 return tj

def sew(a,b):
 word=(p1,)+a.word+(p2,)+tuple(reversed(b.word));coef=a.c*b.c
 if a.fac is not None and b.fac is not None:coef*=dot(a.fac,b.fac)
 elif a.fac is not None or b.fac is not None:
  v=a.fac if a.fac is not None else b.fac
  word=tuple(v if t=='a' else t for t in word)
 return -coef*trace(word) # minus from physical gluon sum -g: each T obeys Ward

def bilinear(a,b):return s.factor(sum(sew(aa,bb) for aa in a for bb in b))
def weights():
 pertag={};result={key:0 for key in tensor(p1)}
 for tag,w in enumerate(ps,1):
  ts=tensor(w);t0=scale(ts['B'],2/(y*z));tree=[Term(1/y,('a',plus(p1,p3),w)),Term(-1/z,(w,plus(p2,p3),'a'))]
  assert s.factor(bilinear(t0,t0)-bilinear(tree,tree))==0
  ei=2*dot(q,w)
  pertag[tag]={'tree':bilinear(t0,t0)}
  for k,t in ts.items():
   v=s.factor(bilinear(t,t0)/((D-2)*ei));pertag[tag][k]=v;result[k]+=v
 result={k:s.factor(v) for k,v in result.items()}
 return result,pertag
if __name__=='__main__':
 import json
 from pathlib import Path
 w,t=weights();print('weights:',w);print('tag tree:',{k:v['tree'] for k,v in t.items()})
 (RESULT / 'tensor_weights.json').write_text(json.dumps({'weights':{k:str(v) for k,v in w.items()},'tags':{k:{a:str(b) for a,b in v.items()} for k,v in t.items()}},indent=2)+'\n')
