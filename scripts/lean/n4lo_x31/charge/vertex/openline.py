"""Open fermion line with two exchanged gluons or one cubic, one sea loop."""
from targets import *
from hashlib import sha256
import traceback
for base in [*Path(__file__).resolve().parents,Path.home()/'EC_N4LO']:
    guard=base/'scripts/lean/n4lo_x40/dis'
    if (guard/'memory_guard.py').is_file():
        sys.path.insert(0,str(guard))
        break
import memory_guard
form=os.environ.get('FORM') or shutil.which('form') or Path.home()/'programs/form/bin/form'
def lines(word,mom):
    a=p;den=[]
    for x in word:
        a=add(a,mom[x])
        den.append(a)
    assert den.pop()==neg(b)
    return den
def sources():
    # The open chord labels are A,C and B,D, first left attachment A.
    for order in ('ACBD','ABCD','ABDC'):
        for pos in (1,2,3):
            word=order[:pos]+'J'+order[pos:]
            ps=lines(word,dict(J=J,A=k,B=l,C=neg(k),D=neg(l)))
            if p in ps or neg(b) in ps:
                assert order=='ACBD'
                continue
            for i,j,y in [('A','C',k),('B','D',l)]:
                color={'FFf':'-1'}
                if order=='ABCD':color['FAf']='1/2'
                # The second gluon carries the same metric at its two ends.
                w=word.replace('D','B') if i=='A' else word.replace('C','A')
                yield ('exchange_'+word+'_'+i,w,ps,[k,l,y,m,sub(m,y)],(i,sub(m,y),j,m),None,color)
    h=neg(add(k,l))
    for word in ('AJBC','ABJC'):
        ps=lines(word,dict(A=k,B=l,C=h,J=J))
        for idx,y in zip('ABC',[k,l,h]):
            vert=tuple('ABC'.replace(idx,'E'))+(neg(k),neg(l),neg(h))
            yield ('cubic_'+word+'_'+idx,word,ps,[k,l,h,y,m,sub(m,y)],(idx,sub(m,y),'E',m),vert,{'FAf':'-1/2'})
        closed=('A',sub(m,k),'B',add(m,h),'C',m)
        yield ('triangle_'+word,word,ps,[k,l,h,m,sub(m,k),add(m,h)],closed,None,{'FAf':'1/2'})

def make_deck(word,ps,extra,closed,vert):
    ds,powers=basis(ps+extra)
    syms=sy.symbols("u1:13")
    M=sy.Matrix([inv(v) for v in ds])
    u=M.inv()*sy.Matrix([x-v[0]*v[1] for x,v in zip(syms,ds)])
    rules=['id p1.p1=0;id p2.p2=0;id p1.p2=1/2;']
    for (i,j),r in zip(axes,u):
        rules.append(f'id {P[i]}.{P[j]}=({r})'+('/2;' if i!=j else ';'))
    label={}
    def tok(v):
        if isinstance(v,str):return 'i'+v
        if v in (p,b,k,l,m):return P[(p,b,k,l,m).index(v)]
        return label.setdefault(v,'v'+str(len(label)+1))
    def openword(J):
        seq=['p1']
        for i,w in enumerate(word):
            seq.append(J if w=='J' else tok(w))
            if i<len(ps):seq.append(tok(ps[i]))
        return 'g_(1,'+','.join(seq)+',p2,mu)'
    tail=''
    if closed:tail+='*g_(2,'+','.join(map(tok,closed))+')'
    if vert and vert[0]=='glue':
        from gluons import tensor
        tail+='*'+tensor(vert,tok)
    elif vert:
        a,c,f,x,y,z=vert
        assert not any(add(x,y,z))
        terms=[f'd_({tok(i)},{tok(j)})*({tok(u)}({tok(t)})-{tok(v)}({tok(t)}))' for i,j,t,u,v in
                [(a,c,f,x,y),(c,f,a,y,z),(f,a,c,z,x)]]
        tail+='*('+'+'.join(terms)+')'
    deck=['Off Statistics;','Symbols d,u1,...,u12;','Dimension d;',
          'Indices iA,iB,iC,iD,iE,mu;','Vectors p1,p2,k,l,m,v1,...,v24;']
    if vert and vert[0]=='glue':deck.append('Indices iF;')
    deck+=['L V=-'+openword('mu')+tail+';',
           'L D=('+openword('p2,mu,p1')+'-'+openword('p1,mu,p2')+')'+tail+';']
    if closed:deck+=['tracen,2;','.sort']
    deck+=['contract;','tracen,1;',*rules,'.sort']
    for v,x in sorted(label.items(),key=lambda ent:sum(map(abs,ent[0]))):
        deck+=[f'id {x}={vec(v)};',*rules,'.sort']
    deck+=['Format 255;','#write <V> "%E", V','#write <D> "%E", D','.end']
    return '\n'.join(deck)+'\n',ds,powers

def indices(text,base):
    text=re.sub(r'[\s\\]+','',text)
    assert re.fullmatch(r'(?:[0-9d+*^\-/]|u[0-9]+)+',text)
    if text=='0':return {}
    out={}
    for term in re.findall('[+-]?[^+-]+',text):
        nu=base.copy();c=[]
        for factor in term.lstrip('+-').split('*'):
            v,_,j=factor.partition('^')
            if v.startswith('u'):nu[int(v[1:])-1]-=int(j or 1)
            else:c.append(factor)
        key=','.join(map(str,nu))
        out[key]=out.get(key,'')+('-' if term.startswith('-') else '+')+('*'.join(c) or '1')
    return {key:'('+c+')/(2*(d-2))' for key,c in out.items()}

def form_settings(path):
    (path/'form.set').write_text('ScratchSize 80M\nLargeSize 130M\nSmallSize 16M\nSmallExtension 26M\nSortIOSize 1M\nWorkspace 12M\n')

def compute(graph,out):
    name,word,ps,extra,closed,vert,weights=graph
    deck,ds,base=make_deck(word,ps,extra,closed,vert)
    path=out/name
    path.mkdir(exist_ok=True)
    f=path/'trace.frm'
    if f.exists():assert f.read_text()==deck
    f.write_text(deck)
    form_settings(path)
    if not (path/'ok').exists():
        for key in ('V','D'):
            if (path/key).exists():raise ValueError('partial output in '+str(path))
        subprocess.run([form,'-q','trace.frm'],cwd=path,check=True,timeout=120)
        (path/'ok').touch()
    row=dict(den=ds,base=base,colors=weights)
    for key in ('D','V'):row[key]=indices((path/key).read_text(),base)
    return [name,row]
def run(out):
    assert len(list(sources()))==20
    data={'v001':serial()}
    for idx,graph in enumerate(sources(),2):
        row=compute(graph,out)
        data[f'v{idx:03d}']=row
        tmp=out/'open.part'
        tmp.write_text(json.dumps(data,separators=(',',':'))+'\n')
        tmp.replace(out/'open.json')
        print(idx,row[0],len(row[1]['V']),len(row[1]['D']),flush=True)
def work(task):
    try:run(task[0]);return True
    except Exception:traceback.print_exc();return False
if __name__=='__main__':
    memory_guard.WORKER=1450<<20
    raise SystemExit(0 if memory_guard.run(work,[(Path.cwd(),)],1) else 1)
