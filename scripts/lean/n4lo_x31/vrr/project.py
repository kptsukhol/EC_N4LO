"""C_F^3 VRR longitudinal spin traces. Run with scripts/run_py312.sh."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import permutations
from pathlib import Path
import json, re, subprocess, sys

form = '/home/anjie/programs/form/bin/form'
p1,p2,p3,p4,l = basis = tuple(tuple(int(i==j) for j in range(5)) for i in range(5))
def add(*v): return tuple(map(sum, zip(*v)))
def neg(v): return tuple(-i for i in v)
q = add(*basis[:4])
pair = add(p3,p4)

def chord(vertices):
    """Unordered virtual ends c,C. Adjacent ends at either boundary are LSZ bubbles."""
    for seq in permutations(vertices+'cC'):
        seq = ''.join(seq)
        if seq.index('c') < seq.index('C') and not seq.startswith('cC') and not seq.endswith('cC'):
            yield seq

def line(i,j,seq,mom,tag):
    r, word, den = i, [], []
    for pos,v in enumerate(seq):
        word.append(tag if v=='J' else v.lower())
        r = add(r,mom[v])
        if pos+1<len(seq):
            word.append(r)
            den.append(r)
    assert r==neg(j)
    return tuple(word),tuple(den)

def sources():
    common = dict(J=neg(q),c=l,C=neg(l))
    for tag,t in enumerate(basis[:4],1):
        gg = dict(common,a=p3,b=p4)
        for left in chord('aJb'):
            A,da = line(p1,p2,left,gg,t)
            for order in permutations('aJb'):
                right = ''.join(order)
                B,db = line(p1,p2,right,gg,t)
                word = (p1,)+A+(p2,)+B[::-1]
                # The middle-current quark-tag subset evaluated separately.
                diagonal = (tag<=2 and right[1]=='J' and
                            left in (right[0]+'cC'+right[1:],right[:2]+'cC'+right[2]))
                yield f'G.{left}.{right}.{tag}',word,da+db+(l,),1,diagonal
        # Interfere each loop word with both placements of the crossed tree current.
        for right in ('Jb','bJ'):
            B,db = line(p3,p2,right,dict(common,b=add(p1,p4)),t)
            base = dict(common,a=pair)
            loops = [(u,'a',base,base,(l,pair)) for u in chord('Ja')]
            loops += [(u,v,base,base,(l,pair)) for u in ('Ja','aJ') for v in chord('a')]
            # Two exchanges. Fix the order c before a on line 12 exactly once.
            two = dict(common,a=add(pair,neg(l)))
            loops += [(u,v,two,two,(l,two['a'])) for u in ('Jca','cJa','caJ') for v in ('ca','ac')]
            for u,v,first,second,gl in loops:
                A,da = line(p1,p2,u,first,t)
                # cC on a single line carries its own loop orientation.
                S,ds = line(p3,p4,v,dict(second,a=neg(second['a']),c=l if 'C' in v else neg(l)),t)
                word = (p1,)+A+(p2,)+B[::-1]+(p3,)+S+(p4,'b')
                yield f'E.{u}-{v}.{right}.{tag}',word,da+db+ds+gl+(add(p1,p4),),-4,False

def square(v):
    return neg(v) if (v[-1] or next(i for i in v if i))<0 else v

def transform(v,order,sgn,shift):
    return add(tuple(v[i] for i in order)+(sgn*v[-1],),tuple(v[-1]*a for a in shift))

@lru_cache(None)
def canonical(den,tag):
    # order lists old cut momenta assigned to new p1,...,p4.
    candidates = []
    for perm in permutations(i for i in range(4) if i!=tag):
        order = (tag,)+perm
        for v in set(den):
            if not v[-1]: continue
            assert abs(v[-1])==1
            shift = tuple(-v[-1]*v[i] for i in order)+(0,)
            for sgn in (1,-1):
                ds = tuple(sorted(square(transform(a,order,sgn,shift)) for a in den))
                candidates.append((sum(i<0 for a in ds for i in a),ds,order,sgn,shift))
    return min(candidates)[1:]

def routed():
    for ident,word,den,factor,diagonal in sources():
        tag = int(ident[-1])-1
        assert len(den)==7 and len(word)==16
        ds,order,sgn,shift = canonical(tuple(sorted(map(square,den))),tag)
        newword = tuple(transform(v,order,sgn,shift) if type(v)==tuple else v for v in word)
        assert newword.count(p1)>=2
        yield ident,newword,ds,factor,diagonal,(order,sgn,shift)

def name(v):
    if type(v)==str: return v
    return ''.join(('+' if a>0 else '-')+b for a,b in zip(v,['p1','p2','p3','p4','l']) for _ in range(abs(a))).lstrip('+')

def generate(rows):
    labels = {v:f'v{i}' for i,v in enumerate(sorted(set(v for _,word,*_ in rows for v in word if type(v)==tuple)))}
    lines = ['Off Statistics;','S d,s12,s13,s14,s23,s24,s34,t1,t2,t3,t4,u;','Dimension d;','I a,b,c;',
             'V p1,p2,p3,p4,l,'+','.join(labels.values())+';']
    for i,(_,word,_,factor,*_) in enumerate(rows):
        lines.append(f'L F{i} = {factor}*g_(1,'+','.join(labels.get(v,v) for v in word)+');')
    lines.extend(['tracen,1;','.sort'])
    for v,alias in labels.items(): lines.append(f'id {alias}={name(v)};')
    for i in range(1,5):
        lines += [f'id p{i}.p{i}=0;',f'id l.p{i}=t{i}/2;']
        for j in range(i+1,5): lines.append(f'id p{i}.p{j}=s{i}{j}/2;')
    lines += ['id l.l=u;','.sort','Format Mathematica;','Format 255;']
    for i in range(len(rows)): lines.append(f'#write <traces.txt> "@%E", F{i}')
    return '\n'.join(lines+['.end',''])

def read(path):
    txt = re.sub(r'[\s\\]+','',path.read_text())
    assert txt.startswith('@')
    out = txt.split('@')[1:]
    for s in out:
        assert re.fullmatch(r'(?:s[1-4][1-4]|t[1-4]|[0-9du+*/^()-])+',s),s[:220]
    return out

def project(out):
    out.mkdir(exist_ok=True,parents=True)
    rows = list(routed())
    assert Counter(r[0][0] for r in rows)=={'G':1152,'E':128}
    assert len(set(r[0] for r in rows))==len(rows)
    (out/'spin.frm').write_text(generate(rows))
    subprocess.run([form,'-q','spin.frm'],cwd=out,check=True)
    polynomials = read(out/'traces.txt')
    assert len(polynomials)==len(rows)
    group = defaultdict(list)
    routing = []
    for i,((ident,_,ds,factor,diagonal,(order,sgn,shift)),num) in enumerate(zip(rows,polynomials)):
        key = (ident[0],ds,diagonal)
        if num!='0': group[key].append(i)
        routing.append(dict(id=ident,order=[k+1 for k in order],loop=[*shift[:4],sgn],factor=factor,zero=num=='0'))
    lines = ['Off Statistics;','S d,s12,s13,s14,s23,s24,s34,t1,t2,t3,t4,u;']
    groups = []
    for j,((ch,ds,diag),idx) in enumerate(group.items()):
        for k in idx: routing[k]['group'] = j
        groups.append(dict(channel='qqgg' if ch=='G' else 'exchange',den=ds,tag=1,diagonal=diag))
        lines.append(f'L F{j} = '+'\n+'.join('('+polynomials[k]+')' for k in idx)+';')
    lines += ['.sort','Format Mathematica;','Format 255;']
    for j in range(len(groups)): lines.append(f'#write <sum.txt> "@%E", F{j}')
    (out/'sum.frm').write_text('\n'.join(lines+['.end','']))
    subprocess.run([form,'-q','sum.frm'],cwd=out,check=True)
    for g,num in zip(groups,read(out/'sum.txt'),strict=True): g['num']=num
    assert sum(g['diagonal'] for g in groups)==2
    for path,data in [('projected',groups),('routing',routing)]:
        (out/f'{path}.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
    print('graph,tag rows',len(rows),'zero',polynomials.count('0'),'canonical groups',len(groups),'zero',sum(g['num']=='0' for g in groups))

if __name__=='__main__':
    project(Path(sys.argv[1]).resolve())
