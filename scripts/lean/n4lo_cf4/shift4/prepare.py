"""Fixed-dot syzygies for sectors with one epsilon-shifted propagator."""
from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
import sys

def kernel(fields,A,mode,p,depth=2):
    # X=A-1 and Y=A encode positive and negative powers of the same line.
    # Positive seeds have X>0. Remaining seeds have no X, and can carry Y.
    X,Y=A-1,A
    piv={}
    for degree in range(depth+1):
        for mon in combinations_with_replacement(range(A+(mode==1),15),degree):
            for f,(_,terms) in enumerate(fields):
                row={}
                for i,j,v in terms:
                    if i>=A or j<A:continue
                    if i==X and (mode==2 or Y in mon):continue
                    if j==Y and (mode==1 or i==X):continue
                    key=(i,tuple(sorted(mon+(j,))) if j<15 else mon)
                    row[key]=(row.get(key,0)+v)%p
                    if not row[key]:del row[key]
                weights={(f,mon):1}
                while row:
                    k=max(row)
                    if k not in piv:
                        r=pow(row[k],-1,p)
                        piv[k]=({h:v*r%p for h,v in row.items()},{h:v*r%p for h,v in weights.items()})
                        break
                    c=row[k]
                    for v,b in zip((row,weights),piv[k]):
                        for j,t in b.items():
                            v[j]=(v.get(j,0)-c*t)%p
                            if not v[j]:del v[j]
                else:
                    yield degree,weights


def write(plan,p,out):
    lines=iter(plan.splitlines())
    delta,mask,m=map(int,next(lines).split())
    fixed=[i for i in range(14) if mask>>i&1 and i!=delta]
    isp=[i for i in range(14) if not mask>>i&1]
    A=len(fixed)+1  # reserve a dummy X slot for an unshifted plan
    order=fixed+([delta,delta] if delta>=0 else [14])+isp+[14]
    assert len(order)==16
    assert delta==-1 or 0<=delta<11 and mask>>delta&1
    masters=[list(map(int,next(lines).split())) for _ in range(m)]
    assert all(len(row)==14 for row in masters)
    print(A,*order[:15],p,m,file=out)
    for row in masters:print(*row,file=out)
    fields=[]
    for _ in range(20):
        div,n,*raw=map(int,next(lines).split())
        assert len(raw)==3*n
        terms=[(order.index(i),15 if j==14 else A if j==delta else order.index(j),c) for i,j,c in zip(raw[::3],raw[1::3],raw[2::3])]
        fields.append((div,terms))
        print(div,n,*(x for t in terms for x in t),file=out)
    rows=[]
    for mode in ((0,1,2) if delta>=0 else (0,)):
        for degree,weights in kernel(fields,A,mode,p):
            rows.append((degree,len(weights),mode,weights))
    print(len(rows),file=out)
    for k,n,mode,weights in sorted(rows,key=lambda r:r[:3]):
        print(k,n,mode,*(z for (f,mon),c in weights.items() for z in (f,c,len(mon),*mon)),file=out)
    print(A,Counter((mode,k) for k,n,mode,w in rows),file=sys.stderr)


if __name__=='__main__':
    write(Path(sys.argv[1]).read_text(),int(sys.argv[2]),sys.stdout)
