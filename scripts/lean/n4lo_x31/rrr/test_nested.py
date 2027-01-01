"""Check scalar moments and transverse tensors with exact phase-space identities."""
from fractions import Fraction
from itertools import combinations
from math import prod
import re
from nested import averages


def moment(a,b,k):
    if k<0:
        return 1/moment(a+k,b+k,-k)
    return prod(Fraction(a+j,b+j) for j in range(k))


def verify():
    try:
        averages([{'123':1,'134':1}])
    except ValueError:
        pass
    else:
        raise AssertionError('crossing denominators accepted')
    powers=range(-2,6)
    simple=[{s:-k} for s in ('x1','25','123') for k in powers]
    simple+=[{'12':1,'13':1},{'25':1,'35':1}]
    # Two tensor moments, each multiplied by sum_ij s_ij and sum_j s_1j/x1.
    tests=[{'12':1,'345':2,'13':-1,'25':-1,'x1':2},
           {'1234':1,'234':1,'34':1,'15':-1,'25':-1,'x1':-1}]
    rows=simple.copy()
    for test in tests:
        rows.append(test)
        for a,b in combinations('12345',2):
            rows.append(dict(test,**{a+b:test.get(a+b,0)-1}))
        for b in '2345':
            rows.append(dict(test,**{'1'+b:test.get('1'+b,0)-1,'x1':test['x1']+1}))
    formulas=averages(rows)
    for h in (7,9):
        def value(formula):
            assert re.fullmatch(r'[d0-9*/^+\-() ]+',formula)
            if 'd' not in formula:
                return Fraction(formula)
            return eval(formula.replace('^','**'),{'__builtins__':{}},{'d':Fraction(2*h+2)})
        values=list(map(value,formulas))
        expected=[moment(2*h,5*h,k) for k in powers]
        expected+=[moment((n-1)*h,4*h,k)*moment(n*h,5*h,k) for n in (2,3) for k in powers]
        # The three pair invariants divided by s123 are Dirichlet(h,h,h).
        expected+=[moment(2*h,4*h,-2)*moment(3*h,5*h,-2)*
                   Fraction((3*h-1)*(3*h-2),(h-1)**2)]*2
        assert values[:len(simple)]==expected
        for i in range(len(simple),len(values),15):
            assert values[i]==sum(values[i+1:i+11])==sum(values[i+11:i+15])
    print('Nested averages passed',len(rows),'requests in two dimensions')


if __name__=='__main__':
    verify()
