"""Exact truncated products of Gamma functions at integer plus epsilon arguments.
The common exp(L gamma_E epsilon) factor is cancelled algebraically.
"""
import sympy as s
from current_trace import trace,D,d
e=s.Symbol('e');z2,z3,z4,z5=s.symbols('z2 z3 z4 z5');zz={2:z2,3:z3,4:z4,5:z5}
def gamma_factor(arg):
 n=int(arg.subs(e,0));c=s.expand(arg).coeff(e);r=s.S.One
 if n>=1:
  for k in range(1,n):r*=k+c*e
 else:
  for k in range(n,1):r/=k+c*e
 return r,c

def normalized_gammas(args,loops,order):
 r=s.S.One;cs={}
 for arg,w in args:
  rr,c=gamma_factor(arg);r*=rr**w;cs[c]=cs.get(c,0)+w
 assert s.simplify(sum(c*w for c,w in cs.items())-loops)==0,(cs,loops)
 r=s.cancel(r);lead=r.as_leading_term(e).as_coeff_exponent(e)[1]
 need=int(order-lead)
 logs={k:s.expand((-1)**k*zz.get(k,s.zeta(k))*sum(w*c**k for c,w in cs.items())/k)for k in range(2,need+1)}
 E={0:s.S.One,1:s.S.Zero}
 for n in range(2,need+1):E[n]=s.expand(sum(k*logs.get(k,0)*E[n-k] for k in range(1,n+1))/n)
 rs=s.series(r,e,0,order+1).removeO().expand()
 return s.expand(sum(rs.coeff(e,i)*E.get(j,0)*e**(i+j)for i in range(int(lead),order+1)for j in range(need+1)if i+j<=order))
def Gargs(a,b):
 return [(a+b-2+e,1),(2-e-a,1),(2-e-b,1),(a,-1),(b,-1),(4-2*e-a-b,-1)]

def current_polarization():
    """Return raw Born and one-QCD-loop scalar Pi in units d_R/(16*pi^2).
    The order-a coefficient includes its one overall pole; a CF is stripped.
    Finite/linear terms equal the minimally subtracted Pi at L=0.
    """
    one=s.S.One
    A=normalized_gammas(Gargs(one,one)+Gargs(one,e),2,5)
    B=normalized_gammas(Gargs(one,one)+Gargs(one,one+e),2,2)
    C=normalized_gammas(Gargs(one,one)*2,2,5)
    # Exact master identity, Kotikov/Teber 1312.2430 eq (36), at d_e=d.
    M=s.series((2/(d-4)*((3-d)*C+(9*(d-2)+8/(d-4))*A))
               .subs(d,4-2*e),e,0,2).removeO().expand()
    assert s.expand(M-(6*z3+(12*z3+9*z4)*e))==0
    AA,BB,CC,MM=s.symbols('G11_G1e G11_G11e G11sq M11111')
    expected_vertex=-2*(d-2)*(2*(d-4)*AA-8*BB+(7-d)*CC+2*MM)
    # Integrate the actual trace polynomial by explicit missing-line bubbles.
    def reduced(indices):
        if indices==(1,1,1,1,1):return MM
        if indices[:4]==(1,1,1,1) and indices[4]==0:return CC
        if indices[:4]==(1,1,1,1) and indices[4]==-1:return -CC/2
        assert min(indices)>=0,indices
        if indices[4]==0:return 0  # one independent loop is scaleless here
        zeros={i for i,x in enumerate(indices[:4]) if x==0}
        if len(zeros)==1:return BB
        if zeros in ({0,3},{1,2}):return AA
        if len(zeros)==2:return 0
        raise ValueError(('unimplemented scalar term',indices))
    vt=trace(('mu','l','alpha','h','mu','hp','alpha','lp'))
    integ=sum(c*reduced(tuple(1-n for n in powers))
              for powers,c in s.Poly(vt,*D).terms())
    assert s.expand(integ-expected_vertex)==0
    se=trace(('mu','l','alpha','h','alpha','l','mu','lp'))
    l2,lp2,h2,hp2,lh2=D
    ldoth=(l2+h2-lh2)/2; ldotlp=(l2+lp2-1)/2
    hdotlp=(l2+h2-lh2-h2-1+hp2)/2
    assert s.expand(se-4*(d-2)**2*(2*ldoth*ldotlp-l2*hdotlp))==0
    # The two symmetric self-energy insertions, from the one-loop vector moment.
    self_total=2*(d-2)**2*(AA-BB)
    total=s.factor((integ+self_total)/(d-1))
    val=s.series(total.subs({AA:A,BB:B,CC:C,MM:M,d:4-2*e}),e,0,2).removeO().expand()
    born=(8*normalized_gammas([(e,1),(2-e,2),(4-2*e,-1)],1,1)).expand()
    # Gauge check: longitudinal exchange and self energies cancel generically.
    # Derive the bubble ratio before using the Ward-sandwich reductions.
    ratios=Gargs(s.Integer(2),one)+[(q,-w) for q,w in Gargs(one,one)]
    r=s.S.One;weights={}
    for arg,w in ratios:
        rr,c=gamma_factor(arg);r*=rr**w;weights[c]=weights.get(c,0)+w
    assert all(w==0 for w in weights.values())
    r=s.factor(r.subs(e,(4-d)/2))
    assert s.simplify(r+(d-3))==0
    cross_vector_moment=r*(d/2-1)/(d-3)*(AA-BB)/2
    longitudinal_vertex=-8*(2-d)*cross_vector_moment
    longitudinal_sigma=r*(d/2-2)/(d-3)-1
    longitudinal_self_pair=4*(2-d)*longitudinal_sigma*(AA-BB)
    assert s.simplify(longitudinal_vertex+longitudinal_self_pair)==0
    assert s.simplify(longitudinal_self_pair-self_total)==0
    return {'born':born,'pi1_bare':val,'vertex_trace':vt,'self_energy_trace':se,
            'vertex_reduced':integ,'self_energy_pair_reduced':self_total,
            'total_reduced':total,'master_series':M}
