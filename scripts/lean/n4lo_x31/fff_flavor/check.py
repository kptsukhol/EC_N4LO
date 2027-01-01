"""Independent finite-epsilon phase integration and central slope checks."""
import json
import mpmath as m
import sympy as s
from compute import out,numeric,d

data=json.loads((out/'Fff.json').read_text())
weights={k:s.lambdify(d,s.sympify(v),'mpmath') for k,v in data['secondary_weights'].items()}


def integrals(e):
    # The E orbit in the earlier NNLO Euler chart gains [s^2 rho]^(-e).
    def f(x):
        if x in (0,1):return 0
        rho=(1-x)/(1+x)
        H=m.hyp2f1(1,m.mpf('.5'),m.mpf('1.5')-e,x*x)
        return (x**(2-2*e)*(1-x*x)**(-e)*(1+x)**(4*e-1)*rho**(-e)*H**2
                *m.hyp2f1(e,1-6*e,2-7*e,rho))
    E=4*m.beta(1-e,1-e)*m.beta(.5,1-e)*m.beta(1-6*e,1-e)*m.quad(f,[0,.5,.9,1])
    E*=m.exp(2*m.euler*e)/m.gamma(1-e)**2
    p=m.exp(2*m.euler*e)/m.gamma(2-2*e)
    V=p*m.beta(2-3*e,2-2*e)*m.beta(1-2*e,2-2*e)*m.beta(1-e,1-e)
    D=4-2*e
    sec=(weights['VRRR[4]'](D)*V+weights['tag[331]'](D)*E)/(D-2)
    # Keep the primary w integral numerical instead of using the Gauss quotient.
    W=m.quad(lambda w:w**(-e)*(1-w)**(1-e)*m.hyp2f1(1,3-2*e,4-5*e,w),[0,.5,1])
    pri=8*(D-2)/(D-1)*p*m.beta(-2*e,4-2*e)*m.beta(3-2*e,1-3*e)*W
    bubble=-16*m.exp(m.euler*e)*m.cospi(e)*m.gamma(e)*m.beta(2-e,2-e)
    return {'primary':pri*bubble,'secondary':sec*bubble}


if __name__=='__main__':
    m.mp.dps=72
    h=m.mpf('1e-12')
    a,b=integrals(h),integrals(-h)
    for k in a:
        coeff=data[k]
        slope=(a[k]-b[k])/(2*h)-numeric(coeff['-1'],75)/h**2
        residual=slope-numeric(coeff['1'],75)
        print(k,'slope',m.nstr(slope,22),'residual',m.nstr(residual,5))
        assert abs(residual)<m.mpf('1e-16')
