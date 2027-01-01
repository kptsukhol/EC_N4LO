"""Gluon- and ghost-only virtual corrections. See README for contractions."""
from graphs import *

def chords(word):
    # Count pairwise intersections in the Born-closed color trace.
    w=word.replace('J','')+'G'
    crossings=sum((w.index(a)<w.index(c)<w.rindex(a))!=(w.index(a)<w.rindex(c)<w.rindex(a))
                  for a,c in itertools.combinations('ABG',2))
    return {c:i for c,i in zip(('FFA','FAA'),[(0,0),(-4,0),(-8,2),(-12,4)][crossings]) if i}

def double_chord(path,ward=False):
    seen=set()
    for row in json.loads(path.read_text()):
        w,_,_=row['id'].split(':')
        colors=chords(w)
        if not colors:continue
        if not ward:
            row['colors']=colors
            yield row
        elif w not in seen:
            seen.add(w)
            mom=dict(A=k,B=l,C=neg(k),D=neg(l),J=J,G=r)
            s=list(w)
            s[w.rindex('A')]='C'
            s[w.rindex('B')]='D'
            graph=(w,colors,''.join(s),mom,[k,l],(),('metric','A','C'),('metric','B','D'))
            with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
                yield from process(graph,Path(tmp),True)

def orders(letters):
    for w in map(''.join,itertools.permutations(letters)):
        if ''.join(c for c in w if c in 'ABC')==''.join(c for c in letters if c in 'ABC'):
            yield w

def gluons():
    # Three-gluon vertex either purely internal (ABC) or at emission (ABG).
    h=sub(r,k)
    m=neg(add(k,l))
    for w in orders('ABCGJ'):
        colors={'FFA':4}
        if w.index('A')<w.index('G')<w.index('C'):colors['FAA']=-2
        yield 'u'+w,colors,w,dict(A=k,B=l,C=m,G=r,J=J),[k,l,m],(),('A','B','C',neg(k),neg(l),neg(m))
    for w in map(''.join,itertools.permutations('ABCDJ')):
        if w.index('A')>w.index('B') or w.index('C')>w.index('D'):continue
        colors={'FFA':4}
        if w.index('C')<w.index('A')<w.index('D') or w.index('C')<w.index('B')<w.index('D'):
            colors['FAA']=-2
        yield 'v'+w,colors,w,dict(A=k,B=h,C=l,D=neg(l),J=J),[k,h,l],(),('A','B','G',neg(k),neg(h),r),('metric','C','D')

    # Dressed propagators in the four-point and three-point open currents.
    for w in orders('ABGJ'):
        t=w.index('A')<w.index('G')<w.index('B')
        for typ,s,vert in polarization(k,'A','B'):
            colors={'FFA':s}
            if t:colors['FAA']=-s//2
            yield typ+'P'+w,colors,w,dict(A=k,B=neg(k),J=J,G=r),[k,k,l,sub(l,k)],(),*vert
    for w in orders('ABJ'):
        for i,u in zip('AB',[k,h]):
            V=('C' if i=='A' else 'A','C' if i=='B' else 'B','G',neg(k),neg(h),r)
            for typ,s,vert in polarization(u,i,'C'):
                yield typ+i+w,{'FAA':s//2},w,dict(A=k,B=h,J=J),[k,h,u,l,sub(l,u)],(),V,*vert

    # The tree with four gluon legs on three quark-line attachments.
    m=sub(h,l)
    for w in orders('ABCJ'):
        mom=dict(A=k,B=l,C=m,J=J)
        for a,c,t,s in [('A','B','C',2),('B','C','A',-2)]:
            u=add(mom[a],mom[c])
            yield 'e'+a+w,{'FAA':s},w,mom,[k,l,m,u],(),(a,c,'D',neg(mom[a]),neg(mom[c]),u),('D',t,'G',neg(u),neg(mom[t]),r)
        yield 'eQ'+w,{'FAA':2},w,mom,[k,l,m],(),('quartic','ABCG',(1,0,-1))

    # Proper one-loop real-emission vertices.
    for w in orders('ABJ'):
        mom=dict(A=k,B=h,J=J)
        props=[k,h,l,sub(l,k),sub(l,r)]
        U=('A','C','D',neg(k),l,sub(k,l))
        V=('B','D','E',neg(h),sub(l,k),sub(r,l))
        W=('G','E','C',r,sub(l,r),neg(l))
        yield 'tg'+w,{'FAA':-2},w,mom,props,(),U,V,W
        for n,(s,j) in enumerate(((2,4),(-2,5))):
            yield 'th'+str(n)+w,{'FAA':s},w,mom,props,(),*(('dot',v[0],v[j]) for v in (U,V,W))
        for a,c,t in [('A','B','G'),('B','G','A')]:
            u=mom[a]
            yield 'sq'+a+w,{'FAA':-1},w,mom,[k,h,l,sub(l,u)],(),(a,'C','D',neg(u),l,sub(u,l)),('quartic',c+t+'CD',(2,1,-1))

def polarization(u,a,c):
    yield 'g',-4,[(a,'E','F',neg(u),l,sub(u,l)),(c,'E','F',u,neg(l),sub(l,u))]
    yield 'h',-8,[('dot',a,l),('dot',c,sub(l,u))]

if __name__=='__main__':
    path,cf=map(Path,sys.argv[1:3])
    ward='ward' in sys.argv
    rows=list(double_chord(cf,ward))
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        for graph in gluons():
            rows.extend(process(graph,Path(tmp),ward))
    graphs=len({i['id'].split(':')[0] for i in rows})
    assert graphs==143 and len(rows)==(143 if ward else 486)
    print(graphs,len(rows),Counter(c for row in rows for c in row['colors']))
    print(Counter(row['id'][0] for row in rows))
    path.write_text(json.dumps(rows,separators=(',',':'))+'\n')
