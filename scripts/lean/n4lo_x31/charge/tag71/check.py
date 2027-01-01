"""Independent quadrature of the exact hypergeometric integrand of tag 71."""
from pathlib import Path
from functools import cache
from math import comb
import mpmath as m
import json,os,sympy as s
m.mp.dps=100
@cache
def half(w):
    if not w:return m.mpf(1)
    assert w[-1]==1
    p=tuple(j for j,i in enumerate(w) if i)
    comp=[a-b for a,b in zip(p,(-1,)+p)]
    N=400
    z=[m.mpf(1)/i**comp[-1] for i in range(1,N+1)]
    for h in comp[-2::-1]:
        u=0
        for i in range(N):
            z[i],u=u/(i+1)**h,u+z[i]
    return m.fsum(a/2**i for i,a in enumerate(z,1))
def mz(q):
    w=sum(((0,)*(i-1)+(1,) for i in q),())
    return m.fsum(half(tuple(1-a for a in w[:j][::-1]))*half(w[j:]) for j in range(len(w)+1))
def quad(e):
    h=1-e
    B=m.beta
    pref=(B(3*h-2,h)/B(3*h,h)*B(4*h-3,h)/B(4*h,h)*B(2*h-1,2*h-1)/B(2*h,2*h)*B(2*h-1,h)/B(2*h,h)*B(h-1,h)/B(h,h)**2)
    def integrand(y):
        if not y or y==1:return m.mpf(0)
        return (y*(1-y))**(h-1)*m.hyp2f1(1,2*h-1,4*h-2,1-y)*m.hyp2f1(1,2*h-1,3*h-1,y)
    return pref*m.quadts(integrand,[0,m.mpf('0.5'),1])
def check():
    table=json.loads(Path('tag71.json').read_text())
    old=json.loads((Path(os.environ.get('EC_HOME',Path.home()/'EC_N4LO'))/'results/lean/n4lo_x31/rrr/tag71.json').read_text())
    assert {j:table[j] for j in old}==old
    env={'z'+str(n):m.zeta(n) for n in [2,3,5,7,9,11,13]}
    assert abs(mz((2,1))-env['z3'])<m.mpf('1e-92')
    for w in [(5,3),(7,3),(5,3,3),(9,3),(7,3,3),(5,5,3)]:
        env['mz'+''.join(map(str,w))]=mz(w)
    def evaluate(value):
        return s.lambdify(tuple(s.Symbol(k) for k in env),s.sympify(value),'mpmath')(*env.values())
    a={int(j):evaluate(v) for j,v in table.items()}
    pts=[-m.mpf(i)/10**6 for i in range(1,6)]
    values=[]
    for e in pts:
        y=quad(e)
        values.append(y)
        print(m.nstr(e,9),m.nstr(y,24),flush=True)
    out={}
    for order in [7,8,9]:
        n=len(pts)
        sample=[(y-m.fsum(a[k]*e**k for k in range(-1,order)))/e**order for e,y in zip(pts,values)]
        estimate=m.fsum((-1)**(i-1)*comb(n,i)*v for i,v in enumerate(sample,1))
        err=estimate-a[order]
        print(order,m.nstr(estimate,30),m.nstr(a[order],30),m.nstr(err,8),flush=True)
        assert abs(err)<m.mpf('1e-11')
        out[str(order)]={'quadrature':m.nstr(estimate,30),'analytic':m.nstr(a[order],30),'difference':m.nstr(err,8)}
    Path('check.json').write_text(json.dumps({'old_orders_matched':[-1,7],'epsilon':'-i/10^6 for i=1,...,5','values':out},indent=2)+'\n')
if __name__=='__main__':check()
