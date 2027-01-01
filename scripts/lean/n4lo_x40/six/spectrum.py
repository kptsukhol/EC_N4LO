"""Independent angular trace for a massless square, normalized by phase volume."""
from math import comb
import mpmath as mp


def trace(a, shift=18, stop=460):
    # Sum moments at large Re(a), then continue meromorphically using telescoping.
    z = a + shift
    term = first = mp.mpf(1)
    second = 0
    for n in range(1, stop+1):
        term *= (n/(z+n-1))**3
        first += term
        second += n*term
    for i in reversed(range(shift)):
        z = a + i
        t = [first,second]
        for k in range(3):
            lower = sum(comb(k+3,j)*t[j] for j in range(k+2))
            t.append((lower+z**3*(int(k==0)-t[k])-3*z**2*t[k+1])/(3*z-k-3))
        first,second = [sum(comb(3,j)*t[r+j]/z**j for j in range(4)) for r in (0,1)]
    return first+2*second/a


def square(h, **settings):
    factor = mp.fprod((3*h-j)*(4*h-j) for j in range(1,5))/(16*(h-1)**8)
    return factor * trace(2*h-1, **settings)


if __name__ == '__main__':
    mp.mp.dps=100
    for h in [mp.mpf(7)/5,mp.mpf(10)/7,mp.mpf(3)/2]:
        print(h,mp.nstr(trace(2*h-1),53),mp.nstr(square(h),53))
    assert abs(trace(mp.mpf(2))-mp.zeta(2))<mp.mpf('1e-45')
