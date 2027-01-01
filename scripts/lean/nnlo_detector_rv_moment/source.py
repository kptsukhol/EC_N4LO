"""Exact-d one-loop tensor coefficients, hep-ph/0206067 (2.21)--(2.24).
Bub and Box6 are kept abstract; no Laurent expansion or pole fitting.
Color names N and invN denote N and 1/N in the amplitude.
"""
from paths import RESULT
import sympy as s
from tensors import D,x,y,z,weights
from itertools import permutations
from pathlib import Path
import json
b0,bx,by,bz,hxy,hxz,hyz=s.symbols('Bub1 BubX BubY BubZ Box6XY Box6XZ Box6YZ')
masters=[b0,bx,by,bz,hxy,hxz,hyz]

def coeffs():
 N={};I={}
 N['A11']=-(D-4)/(2*(y+x)*y)*b0-(D-4)/(2*x*y)*(by-b0)-((D-2)*z*x+(D-4)*z*y+4*x*(x+y))/(2*x*y*(y+x)**2)*(bz-b0)-(D-4)*(4*x+(D-2)*z)/(4*x*y)*hyz
 I['A11']=(D-4)/(2*(y+x)*y)*b0+D/(2*y**2)*(bx-b0)+((x+y)*(D*z+4*y)+2*z*y)/(2*(y+x)**2*y**2)*(bz-b0)+(D-4)*(D-6)/(4*y)*hxy+(D-2)*(D*z+4*y)/(4*y**2)*hxz
 N['A12']=-(D-10)/(2*x*(z+x))*(by-b0)-((D-10)*y-4*x)/(2*x*y*(y+x))*(bz-b0)+(4*(D-4)*x-(D-2)*(D-10)*y)/(4*x*y)*hyz
 I['A12']=(D-2)/(2*z*y)*(bx-b0)+((D-2)*x+2*(D-6)*z)/(2*z*x*(z+x))*(by-b0)+(D-6)*(x+2*y)/(2*x*y*(y+x))*(bz-b0)+((D-2)**2*x*y+4*(D-4)*x*z+2*(D-4)*(D-6)*y*z)/(4*x*y*z)*hxy+(D-6)*((D-2)*x+2*(D-4)*y)/(4*x*y)*hxz
 N['A13']=(D-6)/(2*(y+x)*y)*(bz-b0)+(D-4)*(D-6)/(4*y)*hyz
 I['A13']=-(D-4)/(y*(z+y))*b0-(D-4)/(2*z*y)*(by-b0)+(4*x*y**2-D*x*(y+z)**2-2*(D-2)*y*z*(y+z))/(2*(z+y)**2*y**2*z)*(bx-b0)-(2*(D-3)*y+D*x)/(2*y**2*(y+x))*(bz-b0)-(D-4)*((D-2)*x+4*z)/(4*z*y)*hxy-(D-2)*(D*x+2*(D-4)*y)/(4*y**2)*hxz
 # B here is the unsymmetrized half of (2.24). Its y<->z image is added below.
 N['B']=(D**2-3*D+4)/(4*(D-4)*y*z)*b0+(4*(D-3)*x*(x+z)+(D-4)*(D-7)*z*y)/(2*x*z*(z+x)*y*(D-4))*(by-b0)+(4*(D-3)*x**2+(D-2)*(D-7)*y*z)/(8*x*y*z)*hyz
 I['B']=(7*D-16-D**2)/(4*(D-4)*y*z)*b0+(16-5*D)/(4*(D-4)*y*z)*(bx-b0)-(x+(D-6)*z)/(2*(z+x)*z*x)*(by-b0)-(4*(D-3)*z*x+(D-4)*(D-6)*y*z+(D-2)*x*y)/(4*x*y*z)*hxy
 return {'N':N,'invN':I}

def source():
 # The integrated antiquark-current-tensor pairs equal the three A1J terms.
 # B is symmetric under y<->z. Therefore the complete moment is exactly
 # 2 sum_J W1J A1J + 2 W_B B_half after integration, not pointwise.
 W,t=weights();out={}
 for c,fs in coeffs().items():
  out[c]={m:s.factor(sum(2*W[k]*s.expand(v).coeff(m) for k,v in fs.items())) for m in masters}
 return out

def canonicalize(out):
 result={}
 # Relabel positive-energy external momenta; the massless three-body measure
 # is symmetric under all permutations of its three pair invariants x,y,z.
 for color,ms in out.items():
  B0=ms[b0]
  BX=ms[bx]+ms[by].xreplace({x:y,y:x})+ms[bz].xreplace({x:z,z:x})
  H=ms[hyz]+ms[hxy].xreplace({x:z,z:x})+ms[hxz].xreplace({x:y,y:x})
  result[color]={k:s.factor(v.subs(z,1-x-y)) for k,v in {'Bub1':B0,'BubX':BX,'Box6YZ':H}.items()}
 # Color identity 1/N=CA-2CF. The Born CF sits outside.
 return {'FF':{k:-2*v for k,v in result['invN'].items()},'FA':{k:s.factor(result['N'][k]+result['invN'][k]) for k in result['N']}}

if __name__=='__main__':
 out=source();can=canonicalize(out)
 for c,ms in can.items():
  print(c)
  for m,f in ms.items():print(m,':',f)
 (RESULT / 'rv_scalar_coefficients.json').write_text(json.dumps({'source':'hep-ph/0206067 (2.21)--(2.24), d-dimensional longitudinal tensor contractions','invariants':'x=s12,y=s13,z=1-x-y=s23,q2=1','convention':'Amplitude coefficient in alpha_s/(2pi); no interference factor 4, coupling/phase-space prefactor, scalar integrals, or counterterm applied','coefficients':{c:{k:str(v) for k,v in ms.items()} for c,ms in can.items()}},indent=2)+'\n')
