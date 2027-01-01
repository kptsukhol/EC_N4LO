"""Forward current amplitudes in quenched QED. Keep only the spin-two Taylor term."""
from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
import json
import subprocess
import sys

form=Path.home()/'programs/form/bin/form'


def words(n,opened=(),j=1,current=2):
    if not (opened or n or current):
        yield ()
    if current:
        for w in words(n,opened,j,current-1):
            yield (('mu' if current==2 else 'nu'),)+w
    if n:
        for w in words(n-1,opened+(j,),j+1,current):
            yield (j,)+w
    for i in opened:
        for w in words(n,tuple(k for k in opened if k!=i),j,current):
            yield (i,)+w


def base(n,target):
    # Order the currents along an open fermion line or anchor mu in a closed one.
    loop=target=='g'
    for j,w in enumerate(words(n-int(loop),j=1+int(loop),current=2-int(loop))):
        seq=('mu',)+w if loop else w
        mom=[0]*(n+1)
        if loop:
            mom[1]=1
        lines=[]
        for v in seq:
            k=0 if v in ('mu','nu') else v
            mom[k]=1-mom[k]
            lines.append(tuple(mom))
        if not loop:
            assert not any(lines.pop())
        if (0,)*(n+1) in lines:
            continue
        # All k_i and Q belong to the set of denominators or the external basis.
        active={0}
        for _ in range(n):
            for line in lines:
                if any(line[k] for k in active):
                    active.update(i for i,t in enumerate(line) if t)
        if len(active)!=n+1:
            continue
        photons=[tuple(int(i==k) for i in range(n+1)) for k in range(1+int(loop),n+1)]
        yield j,seq,lines,photons


def diagrams(seq,lines,closed):
    verts=[f'b{v}' if isinstance(v,int) else v for v in seq]
    if not closed:
        yield ['al',*sum(([v,r] for v,r in zip(verts,lines)),[]),verts[-1]],set(range(2,2*len(lines)+1,2))
        return
    # Both orientations of the external gluons give the same even Taylor term.
    for i,j in combinations_with_replacement(range(len(lines)),2):
        spin=[]
        for k,(v,r) in enumerate(zip(verts,lines)):
            spin.extend([v,r])
            if k==i:
                spin.extend(['ext',r])
            if k==j:
                spin.extend(['ext',r])
        l=spin.index('ext')
        h=len(spin)-1-spin[::-1].index('ext')
        shifts=set(range(l+1,h,2))
        complement=set(range(1,len(spin),2))-shifts
        yield spin,shifts if len(shifts)<=len(complement) else complement


def terms_of_shift(spin,shifts,ids,closed):
    # S(v+p)=S(v)+slash(p)/v²-2 v.p S(v)/v² + O(p²).
    # Terms with a direct p² vanish under both traceless target projectors.
    def terms(last,slots,word,powers,fac):
        if not slots:
            yield word,powers,fac
            return
        index=slots[0]
        for k in sorted(shifts):
            if k<last:
                continue
            i=ids[spin[k]]
            if k!=last:
                yield from terms(k,slots[1:],word[:k]+[index]+word[k+1:],powers,fac)
            yield from terms(k,slots[1:],word,powers+Counter([i]),fac+[(i,index)])
    # A double insertion on one line counts the mixed and denominator squares once.
    pos=Counter(ids[r] for r in spin if not isinstance(r,str))
    yield from terms(-1,['al','be'] if closed else ['be'],spin,pos,[])


def taylor(spin,shifts,ids,closed):
    for word,powers,contractions in terms_of_shift(spin,shifts,ids,closed):
        gs=','.join(g if isinstance(g,str) else 'v'+str(ids[g]) for g in word)
        extras=''.join(f'*z{i}^{power}' for i,power in sorted(powers.items()))
        fac='+1'+''.join(f'*(-2)*v{i}({index})' for i,index in contractions)
        yield fac+'*g_(1,'+gs+')'+extras


def numerator(records,target,work):
    closed=target=='g'
    projs={'L':'d_(mu,al)*d_(nu,be)+d_(mu,be)*d_(nu,al)+d_(mu,nu)*(d_(al,be)-(d+2)*Q(al)*Q(be))',
           'A':'d_(mu,nu)*(d*Q(al)*Q(be)-d_(al,be))'}
    lines=['Off Statistics;','Format 255;','Symbols d,lab,z1,...,z12;',
           'Dimension d;','Indices mu,nu,al,be,ext,b1,...,b4;','Vectors Q,v1,...,v12;']
    names={}
    for j,seq,edges,photons in records:
        ids={r:i for i,r in enumerate(dict.fromkeys(edges),1)}
        terms=[t for spin,sh in diagrams(seq,edges,closed) for t in taylor(spin,sh,ids,closed)]
        name=f'F{j}'
        lines.append(f'L {name}=('+'\n'.join(terms)+')*('+projs['L']+'+lab*('+projs['A']+'));')
        names[name]=list(ids)+photons
    lines+=['contract;','tracen,1;','contract;','id Q.Q=1;','repeat;']
    for i in range(1,13):
        lines.append(f'id v{i}.v{i}*z{i}=1;')
    lines+=['endrepeat;','.sort']
    for name in names:
        lines.append('#write <traces.txt> "%E;",'+name)
    lines+=['.end']
    (work/'traces.frm').write_text('\n'.join(lines)+'\n')
    subprocess.run([form,'-q','traces.frm'],cwd=work,check=True)
    out=(work/'traces.txt').read_text().replace('\\','').replace('\n','').replace(' ','').strip().split(';')
    assert len(out)==1+len(names) and not out.pop()
    return {name:dict(vectors=vec,trace=t) for (name,vec),t in zip(names.items(),out,strict=True)}


if __name__=='__main__':
    assert __debug__
    n,target,work=sys.argv[1:4]
    rows=list(base(int(n),target))
    print(n,target,len(rows),flush=True)
    if len(sys.argv)>4:
        rows=rows[:int(sys.argv[4])]
    path=Path(work)
    path.mkdir()
    table=numerator(rows,target,path)
    (path/'source.json').write_text(json.dumps(table)+'\n')
