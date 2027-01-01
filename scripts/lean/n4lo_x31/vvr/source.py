"""Feynman-gauge open-line contribution to abelian tree x two-loop VVR."""
from collections import Counter
from itertools import permutations
from pathlib import Path
import json, re, shutil, subprocess, sys, tempfile

P = ('p1','p2','p3','k','l')
G = dict(G='mu', A='nu', B='rho')
Q = (1,1,1,0,0)
EXTERNAL = ((1,0,0,0,0),(0,-1,0,0,0))

def route(word):
    v = list(EXTERNAL[0])
    props = []
    for j,w in enumerate(word):
        if w == 'J':
            v = [a-b for a,b in zip(v,Q)]
        else:
            i = 'GAB'.index(w)+2
            v[i] = v[i]+1 if w=="G" else 1-v[i]
        if j < len(word)-1:
            props.append(tuple(v))
    assert tuple(v)==EXTERNAL[1]
    return props

def words():
    for word in sorted(set(map(''.join,permutations('AABBGJ')))):
        if word.index('A') < word.index('B'):
            yield word

def vector(v):
    return ''.join('+'+p if n==1 else '-'+p if n==-1 else '' for p,n in zip(P,v)).lstrip('+')

def trace(word,tree,tag):
    def chain(s,i):
        result = []
        for w in s:
            result.extend([G.get(w,'p'+str(tag)), 't'+str(i)])
            i += 1
        return result[:-1]
    seq = ['p1',*chain(word,1),'p2',*reversed(chain(tree,6))]
    return '-g_(1,'+','.join(seq)+')'

def process(form,work,word):
    deck = ['Off Statistics;', 'Symbols d,x,y,z,h1,h2,h12,a1,a2,b1,b2,c1,c2;',
            'Dimension d;', 'Indices mu,nu,rho;', 'Vectors '+','.join(P)+',t1,...,t6;']
    props = route(word)
    jobs = [(tree,tag) for tree in ('GJ','JG') for tag in [1,2,3]]
    for i,(tree,tag) in enumerate(jobs):
        deck.append(f'L F{i}={trace(word,tree,tag)};')
    deck.extend(['tracen,1;', '.sort'])
    for i,v in enumerate(props,1):
        deck.append(f'id t{i}={vector(v)};')
    for i,(tree,tag) in enumerate(jobs):
        deck.extend([f'if (expression(F{i}));',f' id t6={vector(route(tree)[0])};','endif;'])
    deck.extend(['id p1.p1=0; id p2.p2=0; id p3.p3=0;',
        'id p1.p2=x/2; id p1.p3=y/2; id p2.p3=z/2;',
        'id k.k=h1; id l.l=h2; id k.l=h12/2;',
        'id p1.k=a1/2; id p2.k=b1/2; id p3.k=c1/2;',
        'id p1.l=a2/2; id p2.l=b2/2; id p3.l=c2/2;',
        '.sort','Format 255;'])
    for i in range(len(jobs)):
        deck.append(f'#write <out{i}> "%E",F{i}')
    deck.append('.end')
    (work/'trace.frm').write_text('\n'.join(deck)+'\n')
    subprocess.run([form,'-q','trace.frm'],cwd=work,check=True)
    rows = []
    for i,(tree,tag) in enumerate(jobs):
        out = work/f'out{i}'
        num = re.sub(r'[\s\\]+','',out.read_text())
        out.unlink()
        assert re.fullmatch(r'(?:[0-9*^+\-/dxyz]|h12?|h2|[abc][12])+',num)
        if num == '0':
            continue
        assert (tree,tag) not in [('JG',1),('GJ',2)]
        den = props+route(tree)+[(0,0,0,1,0),(0,0,0,0,1)]
        rows.append(dict(id=f'{word}:{tree}:{tag}',tag=tag,den=den,num=num))
    return rows

def main(path):
    form = shutil.which('form') or str(Path.home()/'programs/form/bin/form')
    rows = []
    allwords = list(words())
    keep = [w for w in allwords if not set(route(w)).intersection(EXTERNAL)]
    assert len(allwords)==90
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        for word in keep:
            rows.extend(process(form,Path(tmp),word))
    assert len({r['id'] for r in rows})==len(rows)
    print(len(keep),'of 90 virtual orderings,',len(rows),'nonzero rows',Counter(r['tag'] for r in rows))
    path.write_text(json.dumps(rows,indent=None,separators=(',',':'))+'\n')

if __name__=='__main__':
    main(Path(sys.argv[1]))
