"""Shared four-particle cut routing, Lorentz contractions and FORM reduction."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import permutations
from pathlib import Path
from fractions import Fraction as F
import sys,json,lzma,subprocess
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'vrr'))
from project import (add,neg,p1,p2,p3,p4,l,q,pair,basis,canonical,transform,square,
                     line,form,read,name)

def insert(seq):
    for i in range(len(seq)+1):
        yield seq[:i]+'J'+seq[i:]

def tree(ghost=False):
    if not ghost:
        for seq in permutations('abJ'):
            seq=''.join(seq)
            yield seq,seq,dict(J=neg(q),a=p3,b=p4),(),()
    for seq in insert('z'):
        # Reverse the ghost orientation across the cut. The outgoing antighost is p4.
        vert=('z',p4) if ghost else ('z','a','b',neg(pair),p3,p4)
        yield ('H' if ghost else 'V')+seq,seq,dict(J=neg(q),z=pair),(pair,),(vert,)

def make(left,right,tag,loop,weight):
    ident,seq,mom,ds,verts=left
    rid,rseq,rmom,rd,rverts=right
    t=basis[tag-1]
    A,da=line(p1,p2,seq,mom,t)
    B,db=line(p1,p2,rseq,rmom,t)
    word=(p1,)+A+(p2,)+B[::-1]
    return f'{ident}.{rid}.{tag}',word,loop,ds+da+rd+db,verts+rverts,weight

def route(row):
    ident,word,loop,den,verts,weight=row
    tag=int(ident[-1])-1
    ds,order,sgn,shift=canonical(tuple(sorted(map(square,den))),tag)
    def mv(v):
        return transform(v,order,sgn,shift) if isinstance(v,tuple) else v
    assert mv(basis[tag])==p1
    assert ds==tuple(sorted(map(square,map(mv,den))))
    return (ident,tuple(map(mv,word)),tuple(map(mv,loop)),ds,
            tuple(tuple(map(mv,v)) for v in verts),weight,(order,sgn,shift))

def delta(i,j):
    return f'd_({i},{j})'

def contract(rows,out):
    labels={}
    def token(v):
        if type(v)==str:return v
        if not any(v):return 'zero'
        return labels.setdefault(v,'v'+str(len(labels)))
    def vec(i,v):
        return '0' if not any(v) else f'{token(v)}({i})'
    def vertex(x):
        if len(x)==2:return delta(*x) if isinstance(x[1],str) else vec(*x)
        assert len(x)==6
        a,b,c,u,v,w=x
        assert not any(add(u,v,w))
        return '('+'+'.join(delta(i,j)+'*'+vec(k,add(r,neg(s))) for i,j,k,r,s in
                  [(a,b,c,u,v),(b,c,a,v,w),(c,a,b,w,u)])+')'
    bodies=[]
    for i,(_,word,loop,ds,vertices,*_) in enumerate(rows):
        parts=['g_(1,'+','.join(map(token,word))+')']
        if loop:parts.append('g_(2,'+','.join(map(token,loop))+')')
        parts.extend(map(vertex,vertices))
        bodies.append(f'L F{i} = '+'*'.join(parts)+';')
    header=['Off Statistics;','S d,s12,s13,s14,s23,s24,s34,t1,t2,t3,t4,u;']
    lines=header+['Dimension d;','I a,b,c,e,h,r,s,w,z;','V p1,p2,p3,p4,l,'+','.join(labels.values())+';']+bodies
    lines+=['contract;','tracen,1;']
    if any(r[2] for r in rows):lines.append('tracen,2;')
    lines+=['.sort']
    scalar=[]
    for i in range(1,5):
        scalar+=[f'id p{i}.p{i}=0;',f'id l.p{i}=t{i}/2;']
        for j in range(i+1,5):scalar.append(f'id p{i}.p{j}=s{i}{j}/2;')
    scalar+=['id l.l=u;']
    # Sort after each momentum length to exploit on-shell zeros before expanding longer sums.
    size=lambda v:sum(map(abs,v))
    for k in sorted(set(map(size,labels))):
        lines+=[f'id {alias}={name(v)};' for v,alias in labels.items() if size(v)==k]+scalar+['.sort']
    def run(lines,n,file,count=1):
        def shard(j):
            ids=range(j,n,count)
            base=f'{file}{j}'
            local=[s for s in lines if not s.startswith('L F') or int(s.split()[1][1:])%count==j]
            local+=['.sort','Format Mathematica;','Format 255;']
            local+=[f'#write <{base}.txt> "@%E", F{i}' for i in ids]
            (out/f'{base}.frm').write_text('\n'.join(local+['.end','']))
            subprocess.run([form,'-q',base+'.frm'],cwd=out,check=True)
            return read(out/f'{base}.txt')
        vals=[None]*n
        with ThreadPoolExecutor(count) as pool:
            for j,part in enumerate(pool.map(shard,range(count))):vals[j::count]=part
        assert all(vals)
        (out/f'{file}.txt').write_text(''.join('@'+v+'\n' for v in vals))
        return vals
    vals=run(lines,len(rows),'spin',4 if len(rows)>3000 else 1)
    groups=defaultdict(list)
    routing=[]
    for i,((ident,_,_,ds,_,weight,(order,sgn,shift)),poly) in enumerate(zip(rows,vals,strict=True)):
        dest={}
        for color,co in weight.items():
            if co and poly!='0':groups[color,ds].append((i,co))
        routing.append(dict(id=ident,order=[j+1 for j in order],loop=[*shift[:4],sgn],
                            weight={c:str(x) for c,x in weight.items()},zero=poly=='0',group=dest))
    sums=defaultdict(list)
    lines=header.copy()
    for j,((color,ds),pairs) in enumerate(groups.items()):
        for i,_ in pairs:routing[i]['group'][color]=len(sums[color])
        sums[color].append(dict(tag=1,den=ds))
        lines.append(f'L F{j} = '+'\n+'.join(f'({co})*({vals[i]})' for i,co in pairs)+';')
    polys=run(lines,len(groups),'sum')
    counts=defaultdict(int)
    for (color,_),poly in zip(groups,polys,strict=True):
        sums[color][counts[color]]['num']=poly
        counts[color]+=1
    return sums,routing

def project(rows,folder,stem):
    out=folder/stem
    out.mkdir(parents=True,exist_ok=True)
    assert len({r[0] for r in rows})==len(rows)
    data,routing=contract(list(map(route,rows)),out)
    data[stem+'_routing']=routing
    for label,groups in data.items():
        path=folder/(label+'.json')
        text=json.dumps(groups,separators=(',',':'))+'\n'
        path.write_text(text)
        path.with_suffix('.json.xz').write_bytes(lzma.compress(text.encode()))
        print(label,len(groups))
