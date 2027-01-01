"""Connected two-loop times tree VA. Closed loops and pure-glue graphs share the projector."""
import os,sys,json,subprocess,itertools,re,shutil
from pathlib import Path
home=Path(os.environ.get('EC_HOME',Path.home()/'EC_N4LO'))
vc=home/'scripts/lean/n4lo_x31/vvr_color'
sys.path.insert(0,str(vc))
import graphs as g
from graphs import p,b,r,q,k,l
form=shutil.which('form') or str(Path.home()/'programs/form/bin/form')
setup='ScratchSize 80M\nLargeSize 160M\nSmallSize 18M\nSmallExtension 32M\nSortIOSize 1M\nWorkspace 10M\n'

def chain(w,vs):
    return list(itertools.chain.from_iterable(zip(w,vs)))+[w[-1]]

def dipole(seq,tag,side):
    # 'VA' denotes a vector loop and a conjugated axial tree. No gluon sum here.
    def tr(vec,ax):
        pair=[vec,ax] if side=='VA' else [ax,vec]
        it=iter(pair)
        return 'g_(1,'+','.join(next(it) if u=='J' else u for u in seq)+')'
    t='p'+str(tag)
    sign='-' if side=='VA' else '+'
    return sign+'('+tr('mu','Q,mu,'+t)+'-'+tr('Q',t)+'+Q.'+t+'*'+tr('mu','mu')+'-'+tr(t,'Q')+')'

def build(graphs=None):
    deck=['Off Statistics;','Symbols d,x,y,z,h1,h2,h12,a1,a2,b1,b2,c1,c2;',
          'Dimension d;', 'Indices iA,iB,iC,iD,iE,iF,iG,mu;', 'Vectors p1,p2,p3,k,l,Q,t0,...,t80;']
    vectors={}
    def name(u):
        if isinstance(u,str):return u if u=='J' else 'i'+u
        if u in (p,b,r,k,l):return g.source.P[(p,b,r,k,l).index(u)]
        if u not in vectors:vectors[u]='t'+str(len(vectors))
        return vectors[u]
    def vertex(v):
        def metric(s,t):
            return f'd_(i{s},i{t})'
        if v[0]=='metric':return metric(*v[1:])
        if v[0]=='dot':return f'd_({name(v[2])},i{v[1]})'
        if v[0]=='quartic':
            _,(a,b,c,d),coef=v
            def part(i,j,t,u):
                return f'({metric(i,t)}*{metric(j,u)}-{metric(i,u)}*{metric(j,t)})'
            return '('+'+'.join(str(w)+'*'+part(*jj) for w,jj in zip(coef,((a,b,c,d),(a,c,b,d),(a,d,b,c))) if w)+')'
        i,j,t,a1,a2,a3=v
        assert g.add(a1,a2,a3)==(0,)*5
        def part(s,t,u,m,n):
            return f'd_(i{s},i{t})*(d_({name(m)},i{u})-d_({name(n)},i{u}))'
        return '('+'+'.join([part(i,j,t,a1,a2),part(j,t,i,a2,a3),part(t,i,j,a3,a1)])+')'
    for side in ['VA','AV']:
        w=['p1','J','p2','J']
        deck.append(f'L Born{side}=2*({dipole(w,1,side)})-2*({dipole(w,2,side)});')
    jobs=[]
    for key,colors,word,momenta,den,closed,*vertices in (g.fermions() if graphs is None else graphs):
        lines=g.prop(word,momenta)
        if set(lines).intersection(g.source.EXTERNAL):continue
        factor=('*g_(2,'+','.join(map(name,closed))+')' if closed else '/4')+''.join('*'+vertex(v) for v in vertices)
        for tree,tag,side in itertools.product(['GJ','JG'],[1,2],['VA','AV']):
            seq=[p,*chain(word,lines),b,*reversed(chain(tree,g.source.route(tree)))]
            current=dipole(list(map(name,seq)),tag,side)
            # -g gluon sum and signed primary tags. Divide color units by four:
            # 1/2 from Born normalization and 1/2 for the two interference orientations.
            sign='-' if tag==1 else '+'
            deck.append(f'L F{len(jobs)}={sign}({current}){factor};')
            assert (graphs is None)==bool(closed)
            if closed:assert all(n%4==0 for n in colors.values())
            jobs.append(dict(id=f'{key}:{tree}:{tag}:{side}',tag=tag,den=lines+den+g.source.route(tree),
                             colors={c:n//4 for c,n in colors.items()} if closed else colors))
    assert len(jobs)==(17 if graphs is None else len(graphs))*8 and len(vectors)<=81
    deck+=['tracen,2;','.sort','tracen,1;','.sort','Skip BornVA,BornAV;','id Q=p1+p2+p3;','.sort',
           'Skip;','NSkip BornVA,BornAV;','id Q=p1+p2;','.sort']
    assert all(max(map(abs,u))<=1 for u in vectors)
    for u,label in vectors.items():
        deck.append('id '+label+'='+g.source.vector(u)+';')
        if graphs is not None:deck.append('.sort')
    deck+=['id p1.p1=0; id p2.p2=0; id p3.p3=0;', 'id p1.p2=x/2; id p1.p3=y/2; id p2.p3=z/2;',
           'id k.k=h1; id l.l=h2; id k.l=h12/2;', 'id p1.k=a1/2; id p2.k=b1/2; id p3.k=c1/2;',
           'id p1.l=a2/2; id p2.l=b2/2; id p3.l=c2/2;', '.sort','Format 255;',
           '#write <born.out> "%E;%E;",BornVA,BornAV']
    deck.extend(f'#write <traces.out> "{j}=%E;",F{j}' for j in range(len(jobs)))
    deck.append('.end')
    return jobs,deck

def run(work,graphs=None):
    work.mkdir(exist_ok=True)
    assert not (work/'traces.out').exists()
    jobs,deck=build(graphs)
    (work/'form.set').write_text(setup)
    (work/'traces.frm').write_text('\n'.join(deck)+'\n')
    subprocess.run([form,'-q','traces.frm'],cwd=work,check=True)
    read=lambda name:re.sub(r'[\s\\]+','',(work/name).read_text()).split(';')
    born=read('born.out')
    assert born==['-8*x^2+4*d*x^2']*2+[''],born
    terms=read('traces.out')
    assert len(terms)==len(jobs)+1 and not terms[-1]
    for j,(row,text) in enumerate(zip(jobs,terms)):
        index,num=text.split('=')
        assert int(index)==j and re.fullmatch(r'(?:[0-9*^+\-/dxyz]|h12?|h2|[abc][12])+',num)
        row['num']=num
    print('rows',len(jobs),'nonzero',sum(j['num']!='0' for j in jobs),flush=True)
    (work/'odd.json').write_text(json.dumps(jobs,separators=(',',':'))+'\n')

if __name__=='__main__':
    run(Path(sys.argv[1]))
