"""Nonsinglet fermion bubble and triangle, plus vector-singlet box."""
from spin import *

def flavor():
    for tag,t in enumerate(basis[:4],1):
        for seq in insert('r'):
            mom=dict(J=neg(q),r=pair)
            bubble=('r',l,'s',add(l,pair))
            triangle=('r',l,'a',add(l,p3),'b',add(l,pair))
            for right in tree():
                order=right[0].replace('J','')
                coeff={'ab':F(1,2),'ba':F(-1,2),'Vz':-1}[order]
                # Bubble trace times the g*gg tensor. Its opposite sign to the
                # quark triangle follows from the relative extra gluon propagator.
                yield make(('B'+seq,seq,mom,(pair,pair,l,add(l,pair)),
                            (('s','a','b',neg(pair),p3,p4),)),right,tag,bubble,dict(FAf=coeff))
                yield make(('T'+seq,seq,mom,(pair,l,add(l,p3),add(l,pair)),()),
                           right,tag,triangle,dict(FAf=-coeff))
            for right in tree(True):
                yield make(('H'+seq,seq,mom,(pair,pair,l,add(l,pair)),(('s',p3),)),
                           right,tag,bubble,dict(FAf=-2))
        # Pair reversed loop orientations by charge conjugation. The cut
        # gluon labels are symmetric in the color factor d^(abc).
        for seq in permutations('abr'):
            if seq.index('a')>seq.index('b'):continue
            P=add(p1,p2)
            v=l
            word=[t,l]
            ds=[P,l]
            for g in seq:
                v=add(v,dict(a=p3,b=p4,r=P)[g])
                word.extend([g,v])
                ds.append(v)
            assert v==add(l,q)
            for right in tree():
                if right[0].startswith('V'):continue
                yield make(('S'+''.join(seq),'r',dict(r=neg(P)),tuple(ds),()),
                           right,tag,tuple(word),dict(S=F(-1,8)))

if __name__=='__main__':
    rows=list(flavor())
    assert len(rows)==4*(2*(8*2+2)+3*6)
    project(rows,Path(sys.argv[1]).resolve(),'flavor')
