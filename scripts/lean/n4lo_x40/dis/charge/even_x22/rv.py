"""Extend the existing NNLO GPL integration to one additional order."""
import os, sys, json
from pathlib import Path
import sympy as s
tmp = Path.cwd()
os.environ['RV_EXACT_OUT'] = str(tmp)
sys.path.insert(0, str(Path(os.environ.get('RV_EXACT_REPO',Path.home()/'EC_N4LO'))/'scripts/lean/nnlo_detector_rv_exact'))
import hyper as h
from build import F2, I, O, one, rep, lz, x
from endpoints import reg1, evaluate


def boxes():
    # d log[-(1-r)/r] = d log(1-r) - d log(r), boundary at r=1.
    li = O(0)
    fn = {}
    out = {}
    for n in range(2,5):
        li = { ((), (a,)+w): c*sign for (i,w),c in li.items()
               for a,sign in [(1,1),(0,-1)] }
        const = -sum(c*m*h.zerone_const(v) for (i,w),c in li.items()
                     for (div,v),m in reg1(w).items() if not div)
        li = h.plus(li,h.scale(one,const))
        fn0 = h.plus(li,h.scale(O(*([0]*n)),(-1)**n))
        def attach(f,a,b):
            return h.plus(*[{((t,)+i,w):c*k for (i,w),c in f.items()}
                            for t,k in [(a,1),(b,-1)]])
        dy = h.scale(I(*([0]*(n-1))),(-1)**(n-1))
        dz = h.scale(h.powa(rep[lz],n-1), (-1)**(n-1)/s.factorial(n-1))
        fn = h.simp(h.plus(fn0,attach(dy,2,1),attach(dz,0,3),
                           {((i,)+v,w):-c for (v,w),c in fn.items() for i in (0,2)}))
        out[n] = fn
    assert out[2] == h.simp(F2)
    return out


def integrate(color, k):
    data = json.loads((tmp/'rv.json').read_text())[color]
    fs = boxes()
    ell = h.plus(O(1),I(0),rep[lz])
    expr = {}
    for name,coeffs in data.items():
        box = name=='Box6YZ'
        log = h.plus(ell,O(1)) if name=='BubX' else ell
        for j,c in enumerate(coeffs,0 if box else -2):
            q = s.sympify(c).subs(x,1-h.r)
            for b in range(k-j+1 if box else 1):
                m = k-j-b
                if not q or m<0: continue
                g = h.powa(log,m)
                if box: g = h.mul(g,fs[2+b])
                expr = h.plus(expr,h.scale(g,(-1)**m*q/s.factorial(m)))
    prim = h.primitive_inner(h.simp(expr))
    outer = h.simp(h.plus(h.upper_inner(prim), h.scale(h.lower_inner(prim),-1)))
    result = evaluate(h.primitive_outer(outer))
    (tmp/f'{color}{k}.txt').write_text(str(result))


if __name__ == '__main__':
    for k in (2,1,0,-1,-2):
        integrate(sys.argv[1],k)
