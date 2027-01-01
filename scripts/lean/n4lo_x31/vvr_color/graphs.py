"""Vector-current qqg 2-loop graphs, all outgoing. Integer weights in units 1/8."""
from pathlib import Path
import sys, itertools, json, re, tempfile, subprocess, shutil
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'vvr'))
from fixed import add, neg, p, b, r, k, l, q
import source

def sub(a,h):return add(a,neg(h))

J=neg(q)
G=r
def one_cycle(letters):
    for w in itertools.permutations(letters):
        if w.index('A')<w.index('B'):
            yield ''.join(w)

def fermions():
    # A single exchanged gluon, with polarization insertion.
    for word in one_cycle('ABGJ'):
        factors={'FFf':-8}
        if word.index('A')<word.index('G')<word.index('B'):
            factors['FAf']=4
        yield 'f'+word, factors, word, dict(A=k,B=neg(k),G=r,J=J), [k,k,l,sub(l,k)], ('A',sub(l,k),'B',l)
    # Two gluons fuse at the real emission. Bubble on either leg, or triangle.
    for word in one_cycle('ABJ'):
        h=sub(r,k)
        for i,u in zip('AB',[k,h]):
            yield 'y'+i+word, {'FAf':-4}, word, dict(A=k,B=h,J=J), [k,h,u,l,sub(l,u)], (i,sub(l,u),'C',l), ('C' if i=='A' else 'A', 'C' if i=='B' else 'B','G',neg(k),neg(h),r)
        yield 't'+word, {'FAf':4},word,dict(A=k,B=h,J=J),[k,h,l,sub(l,k),sub(l,r)], ('A',sub(l,k),'B',sub(l,r),'G',l)

def singlet():
    h=neg(add(p,b,k))
    ext=dict(A=neg(k),B=neg(h),J=J,G=r)
    for w in ('ABGJ','ABJG','AGBJ'):
        momenta=list(itertools.accumulate([ext[c] for c in w],add,initial=l))[1:]
        assert momenta[-1]==l
        yield 's'+w,{'S':-1},'AB',dict(A=k,B=h),[k,h]+momenta,tuple(itertools.chain.from_iterable(zip(w,momenta)))

def prop(word,momenta):
    lines=list(itertools.accumulate([momenta[c] for c in word],add,initial=p))[1:]
    assert lines[-1]==neg(b)
    return lines[:-1]

def process(graph,work,ward=False):
    key,colors,word,momenta,den,closed,*vertices=graph
    lines=prop(word,momenta)
    if set(lines).intersection(source.EXTERNAL):
        return []
    vectors={}
    def name(u):
        if u in (p,b,r,k,l):
            return source.P[(p,b,r,k,l).index(u)]
        if u not in vectors:
            vectors[u]='t'+str(len(vectors))
        return vectors[u]
    jobs=[(tree,tag) for tag in ([3] if ward else [1,2,3]) for tree in ('GJ','JG') if (tag,tree) not in ((1,'JG'),(2,'GJ'))]
    expressions=[]
    for tree,tag in jobs:
        def index(i):
            if i=='J':return 'p'+str(tag)
            if i=='G' and ward:return 'p3'
            return 'i'+i
        def gamma(i):return name(i) if isinstance(i,tuple) else index(i)
        def chain(w,vs):
            return list(itertools.chain.from_iterable(zip(w,vs)))+[w[-1]]
        def metric(i,j):
            return 'd_('+index(i)+','+index(j)+')'
        def component(u,i):
            return 'd_('+name(u)+','+index(i)+')'
        treechain=chain(tree,source.route(tree))
        if ward:
            treechain[treechain.index('G')]=p
        seq=[p,*chain(word,lines),b,*reversed(treechain)]
        expr='-g_(1,'+','.join(map(gamma,seq))+')'
        if closed:expr+='*g_(2,'+','.join(map(gamma,closed))+')'
        for vertex in vertices:
            if vertex[0]=='dot':
                expr+='*'+component(vertex[2],vertex[1])
                continue
            if vertex[0]=='metric':
                expr+='*'+metric(*vertex[1:])
                continue
            if vertex[0]=='quartic':
                _,(a1,a2,a3,a4),wt=vertex
                def term(i,j,t,u):
                    return '('+metric(i,t)+'*'+metric(j,u)+'-'+metric(i,u)+'*'+metric(j,t)+')'
                expr+='*('+'+'.join(str(w0)+'*'+term(*v) for w0,v in zip(wt,[(a1,a2,a3,a4),(a1,a3,a2,a4),(a1,a4,a2,a3)]) if w0)+')'
                continue
            i,j,t,a1,a2,a3=vertex
            assert add(a1,a2,a3)==(0,0,0,0,0)
            expr+='*('+'+'.join(metric(h,s)+'*('+component(u,f)+'-'+component(v,f)+')'
                      for h,s,f,u,v in [(i,j,t,a1,a2),(j,t,i,a2,a3),(t,i,j,a3,a1)])+')'
        expressions.append(expr)
    deck=['Off Statistics;','Symbols d,x,y,z,h1,h2,h12,a1,a2,b1,b2,c1,c2;',
          'Dimension d;', 'Indices '+','.join('i'+a for a in 'ABCDEFGHIKLM')+';',
          'Vectors '+','.join(source.P)+',t0,...,t30;']
    deck.extend(f'L F{i}={expr};' for i,expr in enumerate(expressions))
    if closed:deck+=['tracen,2;', '.sort']
    deck+=['tracen,1;', '.sort']
    for u,label in vectors.items():
        rhs=''.join(f'{a:+d}*{x}' for a,x in zip(u,source.P) if a).lstrip('+')
        deck.append(f'id {label}={rhs};')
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
    form=shutil.which('form') or str(Path.home()/'programs/form/bin/form')
    subprocess.run([form,'-q','trace.frm'],cwd=work,check=True)
    rows=[]
    for i,(tree,tag) in enumerate(jobs):
        out=work/f'out{i}'
        num=re.sub(r'[\s\\]+','',out.read_text())
        out.unlink()
        assert re.fullmatch(r'(?:[0-9*^+\-/dxyz]|h12?|h2|[abc][12])+',num),num[:256]
        if num!='0':
            rows.append(dict(id=f"{key}{'W' if ward else ''}:{tree}:{tag}",tag=tag,den=lines+den+source.route(tree),num=num,colors=colors))
    return rows

if __name__=='__main__':
    path=Path(sys.argv[1])
    mode=sys.argv[2]
    graphs={'f':fermions,'s':singlet}[mode]()
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        rows=[row for graph in graphs for row in process(graph,Path(tmp),'ward' in sys.argv)]
    graphs=len({i['id'].split(':')[0] for i in rows})
    assert graphs=={'f':17,'s':3}[mode]
    assert len(rows)==(graphs if 'ward' in sys.argv else {'f':54,'s':12}[mode])
    print(graphs,len(rows),Counter(c for row in rows for c in row['colors']))
    path.write_text(json.dumps(rows,separators=(',',':'))+'\n')
