"""Generic-d Clifford trace for the two-loop nonsinglet JJ calculation.
No fitted amplitudes, detector data, FeynCalc or external solver.
"""
import sympy as s
from functools import lru_cache
D=s.symbols('D1:6');d=s.Symbol('d'); l2,lp2,h2,hp2,lh2=D
@lru_cache(None)
def pairings(xs):
 if not xs:return [(1,())]
 out=[]
 for j in range(1,len(xs)):
  for sg,ps in pairings(xs[1:j]+xs[j+1:]):out.append(((-1)**(j-1)*sg,((xs[0],xs[j]),)+ps))
 return out
v={'l':s.Matrix([1,0,0]),'h':s.Matrix([0,1,0]),'p':s.Matrix([0,0,1]),'lp':s.Matrix([1,0,-1]),'hp':s.Matrix([0,1,-1])}
G=s.Matrix([[l2,(l2+h2-lh2)/2,(l2+1-lp2)/2],[(l2+h2-lh2)/2,h2,(h2+1-hp2)/2],[(l2+1-lp2)/2,(h2+1-hp2)/2,1]])
def trace(chain):
 val=0
 for sg,prs in pairings(tuple(range(len(chain)))):
  pa=list(range(len(chain)))
  def find(i):
   while i!=pa[i]:i=pa[i]
   return i
  def join(i,j):pa[find(i)]=find(j)
  for i,j in prs:join(i,j)
  for name in set(chain)-set(v):
   ids=[i for i,a in enumerate(chain) if a==name]
   assert len(ids)==2
   join(*ids)
  groups={}
  for i in range(len(chain)):groups.setdefault(find(i),[]).append(i)
  z=s.Integer(4*sg)
  for ids in groups.values():
   names=[chain[i]for i in ids if chain[i]in v]
   if len(names)==0:z*=d
   elif len(names)==2:z*=(v[names[0]].T*G*v[names[1]])[0]
   else:raise ValueError(names)
  val+=z
 return s.factor(val)

def numeric_trace_checks():
    """Independent explicit Clifford matrices at nonsingular Euclidean momenta."""
    import numpy as np
    X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]],complex)
    Z=np.diag([1,-1]).astype(complex);I=np.eye(2)
    errors={}
    for dim in (4,6,8):
        gs=[]
        for j in range(dim//2):
            for middle in (X,Y):
                mat=np.ones((1,1),complex)
                for k in range(dim//2):mat=np.kron(mat,Z if k<j else middle if k==j else I)
                gs.append(mat)
        rng=np.random.default_rng(730+dim)
        lv=rng.normal(size=dim);hv=rng.normal(size=dim);pv=np.zeros(dim);pv[-1]=1
        vals={'l':lv,'h':hv,'p':pv,'lp':lv-pv,'hp':hv-pv}
        sl={k:sum(x*g for x,g in zip(vec,gs)) for k,vec in vals.items()}
        ds=[lv@lv,(lv-pv)@(lv-pv),hv@hv,(hv-pv)@(hv-pv),(lv-hv)@(lv-hv)]
        for key,chain in [('vertex',('mu','l','alpha','h','mu','hp','alpha','lp')),
                          ('self',('mu','l','alpha','h','alpha','l','mu','lp'))]:
            num=0j
            for mu in range(dim):
                for alpha in range(dim):
                    mat=np.eye(gs[0].shape[0],dtype=complex)
                    for c in chain:mat=mat@(gs[mu] if c=='mu' else gs[alpha] if c=='alpha' else sl[c])
                    num+=np.trace(mat)*4/gs[0].shape[0]
            exact=complex(trace(chain).subs(dict(zip(D,ds))|{d:dim}))
            err=abs(num-exact)/max(1,abs(num),abs(exact))
            if err>1e-11:raise ArithmeticError((key,dim,num,exact))
            errors[f'{key}_d{dim}']=err
    return errors
