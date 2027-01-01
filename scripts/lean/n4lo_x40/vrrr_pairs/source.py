"""One-loop/tree q qbar q qbar g identical-quark interference at CF^4."""
from collections import Counter
from itertools import permutations,product
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'vrrr_gluon'))
from project import add,neg,p1,p2,p3,p4,p5,q,l,basis,line,chord


def orders(stem):
    return map(''.join,permutations(stem))


def diagrams(tag,loop):
    """Open words run from ubar(i) to v(j), with J on the first line."""
    i,k=(p1,p3) if loop else (p3,p1)
    bridge='b' if loop else 'h'
    for primary in (True,False):
        P=add(k,p4) if primary else add(k,p4,p5)
        m=dict(J=neg(q),a=p5,c=l,C=neg(l))
        u='J'+bridge+('a' if primary else '')
        v=bridge+('' if primary else 'a')
        def emit(U,V,edges):
            r=edges[0]
            first,dp=line(i,p2,U,{**m,bridge:r},tag)
            second,ds=line(k,p4,V,{**m,bridge:neg(r),'c':l if 'C' in V else neg(l)},tag)
            return U+'/'+V,first,second,dp+ds+edges
        if not loop:
            for U,V in product(orders(u),orders(v)):
                yield emit(U,V,(P,))
            continue
        for U,V in product(chord(u),orders(v)):
            yield emit(U,V,(P,l))
        for U,V in product(orders(u),chord(v)):
            yield emit(U,V,(P,l))
        # Two bridges, count the unordered pair just once.
        for U,V in product(orders(u+'c'),orders(v+'c')):
            if U.index('c')<U.index('b'):
                yield emit(U,V,(add(P,neg(l)),l))


def sources():
    counts=Counter()
    for tag,t in enumerate(basis[:5],1):
        left=list(diagrams(t,True))
        right=list(diagrams(t,False))
        assert len(right)==10 and len(left)==128
        for (u,A,S,dl),(v,B,T,dr) in product(left,right):
            word=(p1,)+A+(p2,)+B[::-1]+(p3,)+S+(p4,)+T[::-1]
            assert len(word)==20 and len(dl)==6 and len(dr)==3
            counts[tag]+=1
            yield f'E.{u}.{v}.{tag}',word,dl+dr,4
    assert counts=={i:1280 for i in range(1,6)}

if __name__=='__main__':
    from project import project
    assert __debug__
    project(Path(sys.argv[1]).resolve(),sources(),'exchange',workers=3)
