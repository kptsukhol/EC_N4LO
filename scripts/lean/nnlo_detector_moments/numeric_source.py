"""Direct Minkowski matrix amplitudes with physical transverse gluon polarizations.
These are used only to check the independently generated symbolic sources.
"""
import numpy as np
from itertools import permutations

def gammas(d):
 sx=np.array([[0,1],[1,0]],complex);sy=np.array([[0,-1j],[1j,0]],complex);sz=np.diag([1.,-1.]).astype(complex);one=np.eye(2)
 def tens(xs):
  r=np.ones((1,1),complex)
  for x in xs:r=np.kron(r,x)
  return r
 eu=[tens([sz]*i+[s]+[one]*(d//2-i-1)) for i in range(d//2) for s in (sx,sy)]
 return [eu[0]]+[1j*g for g in eu[1:]]
def dot(a,b):return a[0]*b[0]-a[1:]@b[1:]
def slash(a,gs):return a[0]*gs[0]-sum((a[i]*gs[i] for i in range(1,len(a))),np.zeros_like(gs[0]))
def dagger(g,gs):return gs[0]@g.conj().T@gs[0]
def momenta(d,seed=251):
 # Generic massless physical momenta in d dimensions, boosted to the q rest frame.
 rng=np.random.default_rng(seed); ps=[]
 for i in range(4):
  v=rng.normal(size=d-1);v=v/np.linalg.norm(v);E=rng.uniform(.3,1.3);ps.append(np.r_[E,E*v])
 ps=np.array(ps);tot=ps.sum(axis=0);beta=tot[1:]/tot[0];b2=beta@beta;ga=1/np.sqrt(1-b2)
 out=[]
 for k in ps:
  out.append(np.r_[ga*(k[0]-beta@k[1:]),k[1:]+((ga-1)*(beta@k[1:])/b2-ga*k[0])*beta])
 out=np.array(out);return out/out[:,0].sum()
def partial_seq(ps,w,e3,e4,order,gs):
 q=ps.sum(0);p1,p2,p3,p4=ps
 vv={'j':w,3:e3,4:e4};mom={'j':-q,3:p3,4:p4}
 amp=np.zeros_like(gs[0]);gseq=[list(order) for _ in range(3)]
 for j,pos in enumerate(gseq):
  pos.insert(j,'j');r1=p1+mom[pos[0]];r2=r1+mom[pos[1]]
  amp+=slash(vv[pos[0]],gs)@slash(r1,gs)@slash(vv[pos[1]],gs)@slash(r2,gs)@slash(vv[pos[2]],gs)/(dot(r1,r1)*dot(r2,r2))
 return amp
def cubic(ps,w,e3,e4,gs):
 p1,p2,p3,p4=ps;k=p3+p4
 V=-dot(2*p3+p4,e4)*e3+dot(e3,e4)*(p3-p4)+dot(p3+2*p4,e3)*e4
 return (slash(V,gs)@slash(p1+k,gs)@slash(w,gs)/dot(p1+k,p1+k)-slash(w,gs)@slash(p2+k,gs)@slash(V,gs)/dot(p2+k,p2+k))/dot(k,k)
def norm(A,ps,gs):return (np.trace(slash(ps[0],gs)@A@slash(ps[1],gs)@dagger(A,gs))*4/len(gs[0])).real

def transverse(k):
 # choose physical polarizations in q-rest frame
 _,_,vh=np.linalg.svd(k[1:].reshape(1,-1),full_matrices=True)
 return [np.r_[0,v] for v in vh[1:]]
def point(d=4,seed=251):
 ps=momenta(d,seed);gs=gammas(d);q=ps.sum(0)
 e3=transverse(ps[2])[0];e4=transverse(ps[3])[0]
 for w in (ps[0],ps[2],q):
  S=partial_seq(ps,w,ps[2],e4,(3,4),gs);C=cubic(ps,w,ps[2],e4,gs)
  print('w',np.where(np.all(w==ps,axis=1))[0] if not np.all(w==q) else 'q','norms ward3 S+-C',norm(S+C,ps,gs),norm(S-C,ps,gs))
  for sign in (-1,1):
   total=0
   for e3 in transverse(ps[2]):
    for e4 in transverse(ps[3]):
     total+=norm(partial_seq(ps,w,e3,e4,(3,4),gs)+sign*cubic(ps,w,e3,e4,gs),ps,gs)
   print('total',sign,total)
 return ps
if __name__=='__main__':point()
