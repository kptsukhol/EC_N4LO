"""Derive the tree four-fermion longitudinal source and its decay-angle moments.
No integrated benchmark or CFT coefficient enters this generator.
The symbols u,v are massive three-body invariants; t=K^2; a=2p1.p3, b=2p2.p3.
Run once with --out RUN; integrate.py reuses the generated files.
"""
import sympy as s
from functools import lru_cache
from pathlib import Path
import argparse,json,hashlib
u,v,t,a,b,d=s.symbols('u v t a b d')
c=1+t-u-v
# basis p1,p2,K,w=tagged p3, w^2=0, K.w=t/2
G=s.Matrix([[0,c/2,(u-t)/2,a/2],[c/2,0,(v-t)/2,b/2],[(u-t)/2,(v-t)/2,t,t/2],[a/2,b/2,t/2,0]])
p1,p2,K,w=[tuple(int(i==j) for j in range(4)) for i in range(4)]
A=tuple(x+y for x,y in zip(p1,K));B=tuple(x+y for x,y in zip(p2,K))
@lru_cache(None)
def dot(x,y):return s.expand((s.Matrix(x).T*G*s.Matrix(y))[0])
@lru_cache(None)
def tr(word):
 if not word:return s.Integer(4)
 if len(word)%2:return s.Integer(0)
 if 'idx' in word:
  i=word.index('idx');word=word[i:]+word[:i];j=word.index('idx',1)
  mid=word[1:j];tail=word[j+1:]
  ans=(-1)**len(mid)*d*tr(mid+tail)
  for k in range(len(mid)):ans+=2*(-1)**k*tr(mid[:k]+mid[k+1:]+(mid[k],)+tail)
  return s.expand(ans)
 return s.expand(sum((-1)**(j+1)*dot(word[0],word[j])*tr(word[1:j]+word[j+1:]) for j in range(1,len(word))))
M=[(1/u,('idx',A,w)),(-1/v,(w,B,'idx'))]
T=sum(c1*c2*tr((p1,)+wa+(p2,)+tuple(reversed(wb))) for c1,wa in M for c2,wb in M)
Tw=s.expand(4*(dot(w,A)/u-dot(w,B)/v)**2*tr((p1,w,p2,w)))
S=s.factor(-2*t*T-8*Tw)


def generate(outdir):
    outdir.mkdir(parents=True,exist_ok=True)
    (outdir/"source_polynomial.txt").write_text(str(S))
    z,B=s.symbols('z B');h=(u+v)/2
    P=s.Poly(s.expand(S.subs(b,h-t-B*z-a)),a)
    mean=(u-t)/2-(h*(u-t)-t*(1-v))*z/(2*B)
    C2=t*c*(u*v-t)/(4*B**2)
    p=P.as_expr()
    # phi average for transverse sphere dimension d-2
    av=p.subs(a,mean)+C2*(1-z*z)/(2*(d-2))*s.diff(p,a,2).subs(a,mean)+C2**2*(1-z*z)**2/(8*(d-2)*d)*s.diff(p,a,4).subs(a,mean)
    print('expanding',flush=True)
    # F=2/(d-2)/t * integral angular numerator / x3
    vs=[s.expand(2/(d-2)/t*av).subs(d,4),s.diff(2/(d-2)/t*av,d).subs(d,4)*(-2)]
    out=[]
    for j,x in enumerate(vs):
     p=s.Poly(s.expand(x),z)
     co=[]
     for n in range(5):
      r=s.cancel(p.nth(n));num,den=s.fraction(r)
      # replace even powers B with ((u+v)^2/4-t), keep odd B
      def rd(ex):
       pp=s.Poly(s.expand(ex),B);return s.expand(sum(cf*B**(power[0]%2)*(h*h-t)**(power[0]//2) for power,cf in pp.terms()))
      r=s.factor(rd(num)/rd(den));co.append(r)
      print(j,n,'ops',s.count_ops(r),flush=True)
     out.append(co)
    (outdir/'angular_coeff.txt').write_text(repr([[str(r) for r in co] for co in out]))
    repl,expr=s.cse([v for co in out for v in co]);lines=['import numpy as np','def coeff(u,v,t,B):']
    for sym,ex in repl:lines.append('    '+str(sym)+' = '+s.pycode(ex))
    lines.append('    return ['+', '.join(s.pycode(ex) for ex in expr)+']')
    (outdir/'angular_coeff.py').write_text('\n'.join(lines)+'\n')
    h,B,Y,z=s.symbols('h B Y z');c0=(1-h)**2-B**2;t0=h*h-B*B;u0=h-B*Y;v0=h+B*Y
    N=s.cancel(S*u*u*v*v)
    p=s.Poly(s.expand(N.subs({b:h-t-B*z-a})),a).as_expr()
    mean=(h-t0-B*Y)/2-(B-(h-t0)*Y)*z/2
    C2=t0*c0*(1-Y*Y)/4
    p=s.expand(p.subs({u:u0,v:v0,t:t0}))
    av=p.subs(a,mean)+C2*(1-z*z)/(2*(d-2))*s.diff(p,a,2).subs(a,mean)+C2**2*(1-z*z)**2/(8*(d-2)*d)*s.diff(p,a,4).subs(a,mean)
    print('expanding',flush=True)
    vs=[s.expand(2/(d-2)*av).subs(d,4),s.diff(2/(d-2)*av,d).subs(d,4)*(-2)]
    out=[]
    for j,x in enumerate(vs):
     p=s.Poly(s.expand(x),z)
     co=[]
     for n in range(5):
      r=s.factor(p.nth(n)/t0/u0**2/v0**2);co.append(r)
      print(j,n,'ops',s.count_ops(r),flush=True)
     out.append(co)
    (outdir/'angular_h_coeff.txt').write_text(repr([[str(r) for r in co] for co in out]))
    repl,expr=s.cse([v for co in out for v in co]);lines=['import numpy as np','def coeff(h,B,Y):']
    for sym,ex in repl:lines.append('    '+str(sym)+' = '+s.pycode(ex))
    lines.append('    return ['+', '.join(s.pycode(ex) for ex in expr)+']')
    (outdir/'angular_h_coeff.py').write_text('\n'.join(lines)+'\n')
    manifest={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in outdir.iterdir() if p.is_file() and p.suffix in (".txt",".py")}
    (outdir/"source_manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args();generate(args.out.resolve())
