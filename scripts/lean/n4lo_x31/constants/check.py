"""Compare both GPL conventions to independent alternating sums and cut decimals."""
from pathlib import Path
import lzma
import re
import sys
import mpmath as mp

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import constants as c

def alternate(name):
    # Strict nested sums, alternating only in the outer index. Euler transformation.
    p = list(map(int,name[1:]))
    u = [mp.mpf(1)]*190
    for k in reversed(p[1:]):
        s = mp.mpf(0)
        for n,v in enumerate(u,1):
            u[n-1],s = s,s+v/n**k
    u = [v/n**p[0] for n,v in enumerate(u,1)]
    s = mp.mpf(0)
    for i in range(1,len(u)+1):
        s += u[0]/2**i
        u = [a-b for a,b in zip(u,u[1:])]
    return (-1)**(len(p)+1)*s


def compare(rows, text):
    digits = re.sub(r'\x60[0-9.]+','',text)
    ref = [mp.mpf(x) for x in re.findall(r'-?\d+(?:\.\d*)?',digits)]
    exact = [c.numeric(x) for row in rows for x in row.values()]
    assert len(ref)==len(exact)
    return max(abs(a-b) for a,b in zip(exact,ref))


if __name__=='__main__':
    mp.mp.dps=75
    with lzma.open(c.RESULTS/'tagged/moments.json.xz','rt') as f:
        words=set(re.findall(r'\b(?:h\d+|g[a-e]+)\b',f.read()))
    h={a for a in words if a.startswith('h')}
    err=max(abs(c.numeric(a)-alternate(a)) for a in h)
    print('h',len(h),mp.nstr(err,4))
    assert err<mp.mpf('1e-49')
    rules=max(abs(c.numeric('g'+w)-c.numeric(v)) for w,v in c._rules().items())
    print('endpoint identities',len(c._rules()),mp.nstr(rules,4))
    assert rules<mp.mpf('1e-60')
    g=words-h
    # The reflected letters swap -1 <-> 2 and 0 <-> 1.
    err=max(abs(c.numeric(a)-(-1)**(len(a)-1)*c.numeric(
        'g'+''.join(chr(199-ord(i)) for i in a[:0:-1]),30)) for a in g)
    print('mixed GPL reflection',len(g),mp.nstr(err,4))
    assert err<mp.mpf('1e-40')
    # Integrate the innermost two and outermost three kernels analytically.
    def mixed(x):
        return (mp.polylog(3,mp.mpf('0.5'))-mp.polylog(3,x/2)
                +mp.log(x)*mp.polylog(2,x/2)
                +mp.log(x)**2/2*mp.log(1-x/2))*mp.polylog(2,-x)/(x-1)
    with mp.workdps(55):
        err=abs(c.numeric('gccedcb')-mp.quad(mixed,[0,1]))
        print('gccedcb quadrature',mp.nstr(err,4))
        assert err<mp.mpf('1e-50')
    rows=[c.vvstar(k) for k in ('FFF','FFA','FAA')]
    err=compare(rows,(c.RESULTS/'vvstar/numeric.wl').read_text())
    print('VV*R',mp.nstr(err,4))
    assert err<mp.mpf('1e-43')
    for file in (c.RESULTS/'vvr_integration/numeric.wl',
                 *sorted(c.RESULTS.glob('vvr_color_integration/*/numeric.wl'))):
        color='FFF' if file.parent.name=='vvr_integration' else file.parent.name
        text=file.read_text().replace('\\\n','')
        ref,=re.findall(r'"VVR"\s*->\s*(\{[^{}]*\})',text)
        err=compare([c.vvr(color)],ref)
        print('VVR',color,mp.nstr(err,4))
        assert err<mp.mpf('1e-43')
