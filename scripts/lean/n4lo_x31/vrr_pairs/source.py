"""Four-quark VRR. Runs from repo root with scripts/run_py312.sh -B."""
from collections import Counter,defaultdict
from pathlib import Path
from fractions import Fraction
import json,lzma,subprocess,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'vrr'))
from project import p1,p2,p3,p4,l,q,pair,basis,chord,line,add,neg,name,square,canonical,transform,form,read

# Colors are relative to the one-bridge interferences CF*f, CF*(CF-CA/2).
# Each entry includes 2 Re and, for E, the two identical-particle cases.
colors={
 'plain':({'FFf':2},{'FFF':-4,'FFA':2}),
 'wrapped':({'FFf':2,'FAf':-1},{'FFF':-4,'FFA':4,'FAA':-1}),
 'parallel':({'FFf':4,'FAf':-2},{'FFF':-4,'FFA':6,'FAA':-2}),
 'cross':({'FFf':4,'FAf':-1},{'FFF':-4,'FFA':4,'FAA':-1}),
 'cubic':({'FAf':-1},{'FFA':2,'FAA':-1}),
 'glue':({'FAf':2},{'FFA':-4,'FAA':2}),
 'fermion':({'Fff':2},{'FFf':-4,'FAf':2}),
}

def wrapped(word):
    return 'wrapped' if word.index('c')<word.index('a')<word.index('C') else 'plain'

def graphs():
    # Momenta outgoing from each open line. c,C are ordered ends on the same line.
    base=dict(J=neg(q),a=pair,c=l,C=neg(l))
    sec=dict(base,a=neg(pair))
    for u in chord('Ja'):
        yield u,'a',base,sec,(l,pair),wrapped(u)
    for u in ('Ja','aJ'):
        for v in chord('a'):
            yield u,v,base,sec,(l,pair),wrapped(v)
    two=dict(base,a=add(pair,neg(l)))
    for u in ('Jca','cJa','caJ'):
        for v in ('ca','ac'):
            yield u,v,two,dict(sec,c=neg(l),a=neg(two['a'])),(l,two['a']),('parallel' if v=='ca' else 'cross')
        yield u,'z',two,dict(z=neg(pair)),(l,two['a'],pair),'cubic'
    for u in ('Jz','zJ'):
        split=dict(c=l,a=neg(add(pair,l)))
        yield u,'ca',dict(base,z=pair),split,(l,split['a'],pair),'cubic'
        for typ in ('glue','fermion'):
            yield u,'a',dict(base,z=pair),sec,(l,two['a'],pair,pair),typ

def replace(words,subs):
    return tuple(tuple(subs.get(v,v) for v in w) for w in words)

def factors(words,kind,u,first,second):
    if kind=='cubic':
        # Incoming to the cubic vertex. Lorentz indices c,a,z in that order.
        both,other=(first,second) if 'c' in u else (second,first)
        p=[both['c'],both['a'],other['z']]
        assert add(*p)==(0,)*5
        for i in range(3):
            j,k=(i+1)%3,(i+2)%3
            yield '1',None,replace(words,{'caz'[j]:'caz'[i],'caz'[k]:add(p[i],neg(p[j]))})
    elif kind in ('glue','fermion'):
        # Project away longitudinal terms by the Ward identities only after summing
        # both J placements. Terms pinching a massless tadpole vanish.
        yield ('2' if kind=='glue' else '-2'),pair,replace(words,{'z':'a'})
        yield ('(2*d-4)' if kind=='glue' else '-8'),None,replace(words,{'z':l,'a':l})
    else:
        yield '1',None,words

def sources():
    for tag,t in enumerate(basis[:4],1):
        for right in ('Jb','bJ'):
            for u,v,first,second,gl,kind in graphs():
                A,da=line(p1,p2,u,first,t)
                S,ds=line(p3,p4,v,second,t)
                for ch in ('D','E','S'):
                    if ch=='S' and kind not in ('parallel','cross'):continue
                    i,j,P={'D':(p1,p2,pair),'E':(p3,p2,add(p1,p4)),'S':(p3,p4,add(p1,p2))}[ch]
                    B,db=line(i,j,right,dict(J=neg(q),b=P),t)
                    primary=(p1,)+A+(p2,)
                    split=(p3,)+S+(p4,)
                    if ch=='D': words=primary+B[::-1],split+('b',)
                    if ch=='E': words=(primary+B[::-1]+split+('b',),)
                    if ch=='S': words=primary+('b',),split+B[::-1]
                    coef={'S':Fraction(1,8)} if ch=='S' else colors[kind][ch=='E']
                    ident=f'{ch}.{kind}.{u}-{v}.{right}.{tag}'
                    yield ident,list(factors(words,kind,u,first,second)),da+db+ds+gl+(P,),coef

def route(row):
    ident,terms,den,coef=row
    assert len(den)==7
    ds,order,sgn,shift=canonical(tuple(sorted(map(square,den))),int(ident[-1])-1)
    def tr(v):
        return transform(v,order,sgn,shift) if type(v)==tuple else v
    new=[(c,tr(sq),tuple(tuple(map(tr,w)) for w in words)) for c,sq,words in terms]
    return ident,new,ds,coef,dict(id=ident,order=[k+1 for k in order],loop=[*shift[:4],sgn],
                                  coefficients={k:str(v) for k,v in coef.items()})

header=['Off Statistics;','S d,s12,s13,s14,s23,s24,s34,t1,t2,t3,t4,u;']
def run(lines,n,out,stem):
    lines.extend(['.sort','Format Mathematica;','Format 255;'])
    lines.extend(f'#write <{stem}.txt> "@%E", F{i}' for i in range(n))
    (out/f'{stem}.frm').write_text('\n'.join(lines+['.end','']))
    subprocess.run([form,'-q',f'{stem}.frm'],cwd=out,check=True)
    values=read(out/f'{stem}.txt')
    assert len(values)==n
    return values

def spin(rows,out):
    vec=set()
    for _,terms,*_ in rows:
        for _,sq,words in terms:
            if sq: vec.add(sq)
            for w in words: vec.update(v for v in w if type(v)==tuple)
    labels={v:f'v{i}' for i,v in enumerate(sorted(vec))}
    lines=header+['Dimension d;','I a,b,c,z;','V p1,p2,p3,p4,l,'+','.join(labels.values())+';']
    for i,(_,terms,*_) in enumerate(rows):
        parts=[]
        for c,sq,words in terms:
            factors=[f'({c})']
            if sq: factors.append(f'{labels[sq]}.{labels[sq]}')
            for j,w in enumerate(words,1):
                factors.append(f'g_({j},'+','.join(labels.get(v,v) for v in w)+')')
            parts.append('*'.join(factors))
        lines.append(f'L F{i} = '+'+'.join(parts)+';')
    lines+=['tracen,1;','tracen,2;','.sort']
    for v,alias in labels.items():
        lines.append(f'id {alias}={name(v)};')
    for i in range(1,5):
        lines+=[f'id p{i}.p{i}=0;',f'id l.p{i}=t{i}/2;']
        lines.extend(f'id p{i}.p{j}=s{i}{j}/2;' for j in range(i+1,5))
    lines.append('id l.l=u;')
    return run(lines,len(rows),out,'spin')

def save(out,stem,data):
    b=(json.dumps(data,separators=(',',':'))+'\n').encode()
    (out/f'{stem}.json').write_bytes(b)
    (out/f'{stem}.json.xz').write_bytes(lzma.compress(b))

def collect(rows,values,out):
    groups=defaultdict(list)
    for i,((ident,_,den,coef,meta),s) in enumerate(zip(rows,values,strict=True)):
        meta['zero']=s=='0'
        if s!='0':
            for col,k in coef.items(): groups[col,den].append((i,k))
            if ident.startswith('S.'):
                groups['antisymmetric',den].append((i,1 if 'parallel' in ident else -1))
    lines=header.copy()
    for j,terms in enumerate(groups.values()):
        lines.append(f'L F{j} = '+'\n+'.join(f'({k})*({values[i]})' for i,k in terms)+';')
    sums=run(lines,len(groups),out,'sum')
    files=defaultdict(list)
    for ((col,den),idx),num in zip(groups.items(),sums,strict=True):
        if col=='antisymmetric':
            assert num=='0'
            continue
        for i,_ in idx:
            rows[i][-1].setdefault('groups',{})[col]=len(files[col])
        files[col].append(dict(den=den,tag=1,num=num))
    return files

def project(out):
    out.mkdir(exist_ok=True,parents=True)
    rows=list(map(route,sources()))
    assert len({row[0] for row in rows})==448
    assert Counter(row[0][0] for row in rows)=={'D':200,'E':200,'S':48}
    values=spin(rows,out)
    files=collect(rows,values,out)
    old=Path(__file__).resolve().parents[4]/'results/lean/n4lo_x31/vrr/projected.json.xz'
    control=[(tuple(map(tuple,g['den'])),g['num']) for g in json.loads(lzma.decompress(old.read_bytes())) if g['channel']=='exchange']
    assert [(g['den'],g['num']) for g in files['FFF']]==control
    print('CF^3 checked',len(control),'exchange groups')
    for col,groups in files.items():
        save(out,col,groups)
        print(col,len(groups),'zero',sum(g['num']=='0' for g in groups))
    save(out,'mapping',[row[-1] for row in rows])

if __name__=='__main__': project(Path(sys.argv[1]).resolve())
