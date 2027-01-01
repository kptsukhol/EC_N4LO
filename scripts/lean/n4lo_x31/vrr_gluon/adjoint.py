"""One-loop qqgg source graphs with all adjoint vertices and ghost cuts."""
from spin import *
from project import chord
from collections import Counter
from itertools import product

def quartics(i,j,k,h):
    for a,b,c in ((j,k,h),(k,h,j),(h,j,k)):
        yield (i+a+'w',b+c+'w'),((i,b),(a,c)),1
        yield (i+a+'w',b+c+'w'),((i,c),(a,b)),-1

def gluon(idx,mom):
    return (*idx,*mom)

def loopblocks(ghost):
    """Return open quark-line word, adjoint color F=if, and tensor factors."""
    J=dict(J=neg(q))
    P=pair
    A=l
    B=add(P,neg(l))
    def bottom(i):
        if ghost:return ('a'+i+'b',),((i,p3),)
        return (i+'ab',),(gluon(i+'ab',(neg(P),p3,p4)),)
    if not ghost:
        # One virtual chord and two directly emitted gluons.
        for seq in chord('aJb'):
            yield 'G'+seq,seq,dict(J,a=p3,b=p4,c=l,C=neg(l)),(l,),(),(),1
        # A single emitted gluon attaches to the loop.
        for x,y,px,py in [('a','b',p3,p4),('b','a',p4,p3)]:
            for order in permutations('ce'+y+'J'):
                seq=''.join(order)
                if seq.index('c')>seq.index('e'):continue
                R=add(px,neg(l))
                yield 'R'+seq,seq,dict(J,c=l,e=R,**{y:py}),(l,R),('ce'+x,),(
                    gluon('ce'+x,(neg(l),neg(R),px)),),-1
    # Virtual correction on either side of an off-shell splitting.
    f,t=bottom('r')
    for seq in chord('rJ'):
        yield 'C'+seq,seq,dict(J,c=l,C=neg(l),r=P),(l,P),f,t,-1
    for seq in insert('ce'):
        mom=dict(J,c=A,e=B)
        yield 'V'+seq,seq,mom,(A,B,P),('cer',)+f,(
            gluon('cer',(neg(A),neg(B),P)),)+t,1
        for x,y,px,py in [('a','b',p3,p4),('b','a',p4,p3)]:
            R=add(l,neg(px))
            if ghost:
                fc,vc=("ach","heb"),(("c",p3),("e",neg(R)))
                if x=='b':fc,vc=('hcb','aeh'),(('c',R),('e',p3))
                sign=-1
            else:
                fc=('c'+x+'h','e'+y+'h')
                vc=(gluon(fc[0],(neg(A),px,R)),gluon(fc[1],(neg(B),py,neg(R))))
                sign=1
            yield 'D'+x+seq,seq,mom,(A,B,R),fc,vc,sign
        if not ghost:
            for j,(fc,vc,sign) in enumerate(quartics('c','e','a','b')):
                yield f'Q{j}'+seq,seq,mom,(A,B),fc,vc,sign
    for seq in insert('r'):
        mom=dict(J,r=P)
        # Gluon and ghost bubbles on the splitting gluon.
        f,t=bottom('s')
        base=(P,P,A,B)
        top=gluon('rce',(neg(P),A,B))
        yield 'Bg'+seq,seq,mom,base,('rce','sce')+f,(top,gluon('sce',(P,neg(A),neg(B))))+t,F(-1,2)
        yield 'Bh'+seq,seq,mom,base,('cre','esc')+f,(('r',A),('s',neg(B)))+t,1
        R=add(l,neg(p3))
        base=(P,A,B,R)
        if ghost:
            # Two ghost-gluon vertices connected by ghost h, or two internal ghost lines c,e.
            yield 'Ha'+seq,seq,mom,base,('rce','ach','heb'),(top,('c',p3),('e',neg(R))),1
            yield 'Hb'+seq,seq,mom,base,('cre','ahc','ehb'),(('r',A),('h',p3),('h',neg(B))),-1
        else:
            yield 'Tg'+seq,seq,mom,base,('rce','cah','ebh'),(
                top,gluon('cah',(neg(A),p3,R)),gluon('ebh',(neg(B),p4,neg(R)))),-1
            # Two orientations of the closed ghost triangle.
            yield 'Th'+seq,seq,mom,base,('cre','hac','ebh'),(('r',A),('a',R),('b',neg(B))),-1
            yield 'Ti'+seq,seq,mom,base,('erc','cah','hbe'),(('r',B),('a',neg(A)),('b',neg(R))),-1
            for j,(fc,vc,sign) in enumerate(quartics('c','e','a','b')):
                yield f'W{j}'+seq,seq,mom,(P,A,B),('rce',)+fc,(top,)+vc,F(-sign,2)

def blocks():
    for ghost in (False,True):
        for (ident,seq,mom,ds,fc,vt,sign),right in product(loopblocks(ghost),tree(ghost)):
            right_id,rseq,_,_,_=right
            # Independent i-count after all cubic colors have been written as i f.
            m=len(seq)-1
            quartic=ident[0] in 'QW'
            ng=sum(len(t)==2 and isinstance(t[1],tuple) for t in vt)-int(ghost)
            closed=ident[:2] in ('Th','Ti','Bh')
            phase=(-1)**(m+closed)*(-1j)**(len(ds)-ng)*1j**(ng+len(fc)-quartic+1)
            if ident.startswith(('Bg','W')):phase/=2
            if quartic:phase*=(-1)**int(ident[1])
            assert phase==sign and m+len(fc)==4
            # Complex conjugation reverses open generators and changes sign of every i f.
            ff=fc
            if right_id[0]=='V':ff+=('zab',)
            if right_id[0]=='H':ff+=('bza',)
            trace=(seq+rseq[::-1]).lower().replace('j','')
            assert set(Counter(trace+''.join(ff)).values())=={2}
            wt=sign*(-2 if ghost else 1)
            yield (('H:' if ghost else 'G:')+ident+':'+seq,seq,mom,ds,vt),right,trace,ff,wt

def colors(out,items):
    keys=list(dict.fromkeys((t,f) for _,_,t,f,_ in items))
    code=['Off Statistics;','S a,b,c,e,h,r,s,w,z,n,i,j,k,cf,ca,tmp;',
          'CF T,B;','Set ids:a,b,c,e,h,r,s,w,z;']
    for i,(t,f) in enumerate(keys):
        code.append(f'L F{i}=T('+','.join(t)+')/n'+''.join('*B('+','.join(x)+')' for x in f)+';')
    code.extend(['repeat;'])
    for i in range(3):
        seq=['i?ids','j?ids','k?ids']
        code.append('id once T(?u,i?ids,?v)*B('+','.join(seq[i:]+seq[:i])+')=T(?u,j,k,?v)-T(?u,k,j,?v);')
    code+=['endrepeat;','repeat;',
          'id once T(?u,i?ids,?v,i?ids,?x)=T(?v)*T(?u,?x)/2-T(?u,?v,?x)/(2*n);',
          'id once T(?u,i?ids,?v)*T(?x,i?ids,?y)=T(?v,?u,?y,?x)/2-T(?u,?v)*T(?x,?y)/(2*n);',
          'endrepeat;','id T()=n;','id T(i?ids)=0;','.sort',
          'id n^-3=n^3-3*n+3/n-8*cf^3;','.sort','id n^-1=4*cf^2*ca-n^3+2*n;','.sort',
          'id n^3=tmp;','id n=tmp-2*cf*ca^2;','.sort','Format Mathematica;']
    code+=[f'#write <color.txt> "@%E", F{i}' for i in range(len(keys))]
    (out/'color.frm').write_text('\n'.join(code+['.end','']))
    subprocess.run([form,'-q','color.frm'],cwd=out,check=True)
    import re
    color=re.sub(r'[\s\\]+','',(out/'color.txt').read_text()).split('@')[1:]
    assert len(keys)==len(color)
    result={}
    for key,C in zip(keys,color):
        row={}
        if C!='0':
            for mon in re.findall(r'[+-]?[^+-]+',C):
                fac=mon.lstrip('+-').split('*')
                c=-1 if mon.startswith('-') else 1
                if fac[0][0].isdigit(): c*=F(fac.pop(0))
                name={('cf^3',):'FFF',('ca','cf^2'):'FFA',('ca^2','cf'):'FAA'}[tuple(sorted(fac))]
                row[name]=c
        result[key]=row
    return result

def main(folder):
    folder.mkdir(parents=True,exist_ok=True)
    items=list(blocks())
    count=Counter(x[0][0][0] for x in items)
    assert count=={'G':129*8,'H':25*2}
    print('rows per tag',len(items),count,flush=True)
    values=colors(folder,items)
    rows=[]
    for left,right,t,f,w in items:
        weight={k:v*w for k,v in values[t,f].items()}
        if left[0].startswith('G:G') and right[0][0]!='V':
            assert weight['FFF']==1
        else:assert 'FFF' not in weight
        if not weight:continue
        for tag in range(1,5):
            rows.append(make(left,right,tag,(),weight))
    assert len(rows)==4048
    print('tagged spin rows',len(rows),flush=True)
    project(rows,folder,'adjoint')

if __name__=='__main__':main(Path(sys.argv[1]).resolve())
