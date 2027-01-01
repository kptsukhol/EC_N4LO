"""Independent normalized phase-space integrals for the three higher charge orders."""
import mpmath as m
from tagged import table
from constants import numeric

def cuts(e,terms):
    B=m.beta
    t=B(2-2*e,2-2*e)
    u=B(2-2*e,1-e)
    z=B(1-e,1-e)
    ordinary=-(1-2*e)*B(1-3*e,2-2*e)/t*(B(1-2*e,1-2*e)-B(1-2*e,1-e))/(e*u)
    bubble=B(1-2*e,2-3*e)/t*B(1-3*e,1-e)/u*B(1-2*e,1-e)/z*(2-5*e)/(1-4*e)
    # F = 2F1(1,1-e;2-2e;u). Split the continued integral at 1/2.
    def J(b):
        # Left integrand stripped of u^(-1-2e).
        power=series=1
        # Right integrand contains B(1-2e,e) - B_(1-u)(e,1-2e).
        rhs=m.beta(1-2*e,e)
        step=1
        inc=total=0
        left=2**(2*e)
        right=(1-2*e)*2**(e-b)
        right2=right*2**(-e)
        value=0
        for j in range(terms):
            inc+=step/(e+j)
            total+=inc
            value+=(left*series/(j-2*e)+right*rhs*(j+1)/(j+b-e)-right2*total/(j+b))*m.mpf(2)**(-j)
            # u(1-u)F'=(1-2e)(1-F)+(1-e)uF.
            power*= (j+1-b)/(j+1)
            series=((1-2*e)*power+(j+2-e-b)*series)/(j+2-2*e)
            step*=(j+2*e)/(j+1)
        return value
    A,C,D=J(-2*e),J(1-2*e),J(1-e)
    triangle=-2*e*(1-2*e)*B(-3*e,2-2*e)/t*(1-5*e)/(-4*e)*((A-D)/(1+e)-(C-D)/e)/u
    return ordinary,triangle,bubble

if __name__=='__main__':
    assert __debug__
    m.mp.dps=70
    r=m.mpf(1)/64
    n=32
    pts=[r*m.expjpi(2*m.mpf(k)/n) for k in range(n)]
    data=list(zip(*(cuts(e,225) for e in pts)))
    for (i,name,lo,hi),ys in zip([(26,'dx',0,3),(27,'coeff',-3,3),(334,'coeff',0,5)],data):
        errors=[]
        for j in range(lo,hi+1):
            value=m.fsum(y/e**j for y,e in zip(ys,pts))/n
            target=numeric(table()[i][name].get(str(j),'0'),60)
            errors.append(abs(value-target))
            if errors[-1]>m.mpf('1e-29'):print(j,m.nstr(value,12),m.nstr(target,12))
        print(i,name,lo,hi,m.nstr(max(errors),6),flush=True)
        assert max(errors)<m.mpf('1e-29')
