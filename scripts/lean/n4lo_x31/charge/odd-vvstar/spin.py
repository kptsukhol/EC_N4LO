"""One-loop axial q qbar g amplitude against seven vector tensors. Generic d."""
from itertools import permutations
from pathlib import Path
import json,os,sys,subprocess,re,shutil
form=shutil.which('form') or str(Path.home()/'programs/form/bin/form')
p1,p2,p3,l=[tuple(int(i==k) for i in range(4)) for k in range(4)]
q=(1,1,1,0)
def add(*vs):return tuple(map(sum,zip(*vs)))
def neg(v):return tuple(-x for x in v)
def line(seq,flux,vertices):
    r=p1;word=[];den=[]
    for j,c in enumerate(seq):
        word.append(vertices[c]);r=add(r,flux[c])
        if j+1<len(seq):word.append(r);den.append(r)
    assert r==neg(p2)
    return word,den

def loops():
    # The eight non-scaleless virtual chords and three cubic diagrams.
    flux=dict(J=neg(q),G=p3,A=l,B=neg(l))
    for order in permutations('JGAB'):
        seq=''.join(order)
        if seq.index('A')>seq.index('B') or seq.startswith('AB') or seq.endswith('AB'):continue
        w,ds=line(seq,flux,dict(J='K',G='g',A='a',B='a'))
        yield seq,ds+[l],[2,-int(seq.index('A')<seq.index('G')<seq.index('B'))],[(1,w,None)]
    flux=dict(J=neg(q),A=l,B=add(p3,neg(l)))
    # Three Lorentz terms of the cubic vertex. First two have -CA/2,
    # third has +CA/2 when the vector in its gamma slot is p3+l.
    for seq in ['JAB','AJB','ABJ']:
        terms=[]
        for a,b,extra,sign in [('a','a',add(l,l,neg(p3)),1),
                    (add(p3,p3,neg(l)),'g',None,1),('g',add(p3,l),None,-1)]:
            w,ds=line(seq,flux,dict(J='K',A=a,B=b))
            terms.append((sign,w,extra))
        yield seq,ds+[l,add(l,neg(p3))],[0,-1],terms

    # Extra tree amplitudes for the independent singularity checks.
    for seq in ['GJ','JG']:
        w,ds=line(seq,dict(J=neg(q),G=p3),dict(J='K',G='g'))
        yield seq,ds,[0,0],[(1,w,None)]

def basis():
    # Each row is (coefficient, gamma word, current vector, gluon vector).
    # None denotes the free Lorentz index m or g in a gamma slot.
    for i,j in [(1,1),(1,2),(1,3),(2,2),(2,1),(2,3)]:
        pi=[p1,p2][i-1];pj=[p1,p2,p3][j-1]
        h=['y','z'][i-1]; Q=['x+y','x+z','y+z'][j-1]
        seq=['g',p3,'J'] if i==1 else ['J',p3,'g']
        yield [('1',[p3],pj,pi),('-'+h+'/2',['g'],pj,None),('('+Q+')/4',seq,None,None)]
    yield [('z',['J'],None,p1),('z/2',['g',p3,'J'],None,None),
           ('-y',['J'],None,p2),('-y/2',['J',p3,'g'],None,None)]

def write(out):
    out.mkdir(parents=True,exist_ok=True)
    if (out/'traces.out').exists():raise ValueError('need fresh spin directory')
    vecs={p1:'p1',p2:'p2',p3:'p3',l:'l',q:'Q'}
    def label(v):
        if isinstance(v,str):return v
        if v not in vecs:vecs[v]='t'+str(len(vecs))
        return vecs[v]
    def tr(seq,a,b):
        return 'g_(1,'+','.join(a if v=='J' else b if v=='K' else label(v) for v in seq)+')'
    def part(typ,vec,loop):
        c,v,current,gg=vec
        sgn,w,gl=loop
        seq=[p1,*v,p2,*reversed(w)]
        coeff=f'({sgn})*({c})'
        if gg is not None and gl is not None:coeff+='*'+label(gg)+'.'+label(gl)
        elif gg is not None or gl is not None:
            seq=[(gg or gl) if v=='g' else v for v in seq]
        if typ=='vector':
            if current is not None:coeff+='*p1.'+label(current)
            # Two vector currents contracted with p1 and the -g gluon sum.
            return '-'+coeff+'*'+tr(seq,'p1','p1')
        # Vector tree tensor on the left, axial vertex on the reversed loop.
        # The signs of -g and bar(Gamma3) cancel.
        m=label(current) if current else 'mu'
        if current is None:return coeff+'*('+tr(seq,m,'Q,'+m+',p1')+'-'+tr(seq,'Q','p1')+'+Q.p1*'+tr(seq,m,m)+'-'+tr(seq,'p1','Q')+')'
        return (
            coeff+'*('+tr(seq,m,'Q,'+m+',p1')+'-'+tr(seq,m,'p1')+'*Q.'+m+
             '+Q.p1*'+tr(seq,m,m)+'-'+tr(seq,m,'Q')+'*p1.'+m+')')
    header=['Off Statistics;','S d,x,y,z,u,h1,h2,h3;','Dimension d;','I mu,g,a;']
    lines=[];rows=[]
    for seq,den,colors,terms in loops():
        ds=[neg(v) if v[3]<0 else v for v in den]
        rows.append(dict(id=seq,den=ds,twice=colors))
        for typ in ['odd','vector']:
            for tensor in basis():
                pieces=[part(typ,vec,t) for vec in tensor for t in terms]
                lines.append(f'L R{len(lines)}='+'+'.join(pieces)+';')
    assert len(lines)==182
    header.append('V '+','.join(vecs.values())+';')
    tail=['tracen,1;','.sort']
    for v,name in reversed(list(vecs.items())[4:]):
        text=''.join(('+' if a>0 else '-')+t for a,t in zip(v,['p1','p2','p3','l']) for _ in range(abs(a))).lstrip('+')
        tail+=['id '+name+'='+text+';']
    tail+=['id p1.p1=0; id p2.p2=0; id p3.p3=0;', 'id p1.p2=x/2; id p1.p3=y/2; id p2.p3=z/2;',
           'id l.l=u; id l.p1=h1; id l.p2=h2; id l.p3=h3;', '.sort','Format 255;']
    tail.extend(f'#write <traces.out> "@%E", R{j}' for j in range(len(lines)))
    (out/'spin.frm').write_text('\n'.join(header+lines+tail+['.end','']))
    (out/'form.set').write_text('ScratchSize 80M\nLargeSize 150M\nSmallSize 18M\nSmallExtension 32M\nSortIOSize 1M\nWorkspace 10M\n')
    subprocess.run([form,'-q','spin.frm'],cwd=out,check=True)
    raw=re.sub(r'[\s\\]+','',(out/'traces.out').read_text()).split('@')[1:]
    assert len(raw)==182 and all(re.fullmatch(r'(?:[0-9dxyzu+*/^()-]|h[123])+',s) for s in raw)
    for i,row in enumerate(rows):
        row.update(odd=raw[14*i:14*i+7],vector=raw[14*i+7:14*i+14])
    (out/'spin.json').write_text(json.dumps(rows,indent=1)+'\n')
if __name__=='__main__':write(Path(sys.argv[1]))
