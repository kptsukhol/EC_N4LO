"""FAA connected four-attachment trees and cubic vertex corrections."""
from openline import *

def quartic_order(letters):
    i,j,k,l=letters
    return [(i,j,k,l),(i,k,j,l),(i,l,j,k)]
def atom(vertex,tok):
    metric=lambda i,j:'d_('+tok(i)+','+tok(j)+')'
    if vertex[0]=='dot':
        return metric(vertex[1],vertex[2])
    if vertex[0]=='quartic':
        _,legs,weights=vertex
        return '('+'+'.join(f'({w})*({metric(i,k)}*{metric(j,l)}-{metric(i,l)}*{metric(j,k)})'
            for w,(i,j,k,l) in zip(weights,quartic_order(legs)) if w)+')'
    a,b,c,x,y,z=vertex
    assert not any(add(x,y,z))
    return '('+'+'.join(f'{metric(i,j)}*({metric(t,u)}-{metric(t,v)})' for i,j,t,u,v in
                        [(a,b,c,x,y),(b,c,a,y,z),(c,a,b,z,x)])+')'
def tensor(vert,tok):
    return '('+'+'.join('('+str(weight)+')*'+'*'.join(atom(x,tok) for x in terms)
                      for weight,terms in vert[1])+')'
def four(w):
    t=neg(add(k,l,m))
    mom=dict(A=k,B=l,C=m,D=t,J=J)
    ps=lines(w,mom)
    # Color with open ordering ABCD. (AB)(CD), (AC)(BD), (AD)(BC)
    # have coefficients +1/4, 0, -1/4 respectively.
    for a,c,z,weight in [('A','B','C',1),('B','C','A',-1)]:
        u=add(mom[a],mom[c])
        vert=('glue',[(1,[(a,c,'E',neg(mom[a]),neg(mom[c]),u),
                          ('E',z,'D',neg(u),neg(mom[z]),neg(t))])])
        yield 'four'+a+'_'+w,w,ps,[k,l,m,t,u],(),vert,{'FAA':fmt(sy.Rational(weight,4))}
    vert=('glue',[(1,[('quartic','ABCD',(1,0,-1))])])
    yield 'fourQ_'+w,w,ps,[k,l,m,t],(),vert,{'FAA':'1/4'}

def three(w):
    h=neg(add(k,l))
    mom=dict(A=k,B=l,C=h,J=J)
    ps=lines(w,mom)
    # Effective three-gluon triangle with the two oriented ghost loops.
    U=('A','D','E',neg(k),m,sub(k,m))
    V=('B','E','F',neg(l),sub(m,k),sub(add(k,l),m))
    W=('C','F','D',neg(h),add(m,h),neg(m))
    vert=('glue',[(-1,[U,V,W])]+[(s,[('dot',v[0],v[j]) for v in (U,V,W)])
                                  for s,j in ((1,4),(-1,5))])
    yield 'vtriangle_'+w,w,ps,[k,l,h,m,sub(m,k),add(m,h)],(),vert,{'FAA':'1/4'}
    for a,c,t in [('A','B','C'),('B','C','A'),('C','A','B')]:
        u=mom[a]
        vert=('glue',[(1,[(a,'D','E',neg(u),m,sub(u,m)),('quartic',c+t+'DE',(2,1,-1))])])
        yield 'quartic'+a+'_'+w,w,ps,[k,l,h,m,sub(m,u)],(),vert,{'FAA':'-1/8'}
def newgraphs():
    # Keep both orientations explicit to check the reflection in d.
    for w in ('AJBCD','ABJCD','ABCJD'):yield from four(w)
    for w in ('AJBC','ABJC'):yield from three(w)
def run_gluons(out):
    data={}
    for idx,g in enumerate(newgraphs(),68):
        row=compute(g,out)
        data[f'v{idx:03d}']=row
        print(idx,g[0],sum(t>0 for t in row[1]['base']),len(row[1]['D']),len(row[1]['V']),flush=True)
        tmp=out/'gluons.part'
        tmp.write_text(json.dumps(data,separators=(',',':'))+'\n')
        tmp.replace(out/'gluons.json')
def work_gluons(task):
    try:run_gluons(task[0]);return True
    except Exception:traceback.print_exc();return False
if __name__=='__main__':
    memory_guard.WORKER=1450<<20
    raise SystemExit(0 if memory_guard._run(work_gluons,[(Path.cwd(),)],1) else 1)
