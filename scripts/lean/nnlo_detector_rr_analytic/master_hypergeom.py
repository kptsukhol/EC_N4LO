import mpmath as m

def masters(eps, dps=30):
 m.mp.dps=dps
 e=m.mpf(eps)
 n=m.beta(1-e,1-e);ang=m.beta(m.mpf('.5'),1-e)
 btE=m.beta(1-4*e,1-e);btC=m.beta(2-4*e,-e)
 def common(x):
  h=m.hyp2f1(1,m.mpf('.5'),m.mpf('1.5')-e,x*x)
  return x**(2-2*e)*(1-x*x)**(-e)*(1+x)**(4*e)*h*h
 def fE(x):
  if x in (0,1):return m.mpf(0)
  r=(1-x)/(1+x)
  return common(x)/(1+x)*m.hyp2f1(e,1-4*e,2-5*e,r)
 def fC(x):
  if x in (0,1):return m.mpf(0)
  r=(1-x)/(1+x)
  return common(x)/(1+x)**2*m.hyp2f1(1+e,2-4*e,2-5*e,r)
 E=4*n*ang*btE*m.quad(fE,[0,.5,.9,1])
 C=4*n*ang*btC*m.quad(fC,[0,.5,.9,1])
 return E,C
if __name__=='__main__':
 import sys
 for ep in sys.argv[1:] or ['-.01','-.005']:
  E,C=masters(ep,30);e=m.mpf(ep)
  print(ep,'E=',m.nstr(E,28),'C=',m.nstr(C,28))
  print('E1 numerical secant',m.nstr((E-3*m.zeta(3))/e,20),'C finite-subtracted',m.nstr(C+2*m.zeta(3)/e,20))
 print('E1 exact',m.nstr(18*m.zeta(3)+m.mpf(51)/2*m.zeta(4),25),'C0 exact',m.nstr(-21*m.zeta(4),25))
