"""Three-loop pure-glue FFA completion and FAA subsets."""
from chords import *
import itertools

def reweights(out):
    # A one-loop polarization is transverse after integration at fixed
    # external k. Both quark and gluon+ghost kernels are measured by
    # polarization.py in Feynman gauge. Include exactly one pure bubble.
    x=json.loads((out/'open.json').read_text())
    r=-(3*d-2)/(4*(d-2))
    rows={}
    for key,(name,obj) in x.items():
        if name.startswith('triangle'):continue
        weight=r/2 if key=='v001' else r
        rows[key]={t.replace('f','A'):fmt(weight*sy.sympify(c)) for t,c in obj['colors'].items()}
    assert len(rows)==19
    (out/'reweight.json').write_text(json.dumps(rows,indent=1)+'\n')
def reverse(w):return w[::-1].translate(str.maketrans('ACDE','CAED'))
def vgraph(w):
    h=neg(add(k,l))
    ps=lines(w,dict(A=k,B=l,C=h,D=m,E=neg(m),J=J))
    if p in ps or neg(b) in ps:return None
    # f^{abc} t^a t^b t^c combines to C_A C_F/2 in this cubic convention.
    # The chord contributes C_F, less C_A/2 if it encloses one or two legs.
    t=sum(w.index('D')<w.index(j)<w.index('E') for j in 'ABC')
    mult=1+int(w!=reverse(w))
    colors={'FFA':fmt(sy.Rational(mult,2))}
    if t in (1,2):colors['FAA']=fmt(-sy.Rational(mult,4))
    vert=('A','B','C',neg(k),neg(l),neg(h))
    return 'gluon_'+w,w.replace('E','D'),ps,[k,l,h,m],(),vert,colors
def vgraphs():
    ordered=[]
    for abc in itertools.combinations(range(5),3):
        x=iter('ABC')
        y=iter('DE')
        s=''.join(next(x) if i in abc else next(y) for i in range(5))
        for j in range(1,5):
            w=s[:j]+'J'+s[j:]
            if vgraph(w):ordered.append(w)
    rep=[w for w in ordered if w<=reverse(w)]
    assert set(ordered)==set(rep)|{reverse(w) for w in rep}
    return sorted([vgraph(w) for w in rep],key=lambda g:(-len(set(g[2])),g[0]))
def run_cubic(out):
    reweights(out)
    data={}
    for idx,g in enumerate(vgraphs(),52):
        row=compute(g,out)
        data[f'v{idx:03d}']=row
        print(idx,g[0],len(set(g[2]))+4,len(row[1]['D']),len(row[1]['V']),flush=True)
        tmp=out/'cubic.part'
        tmp.write_text(json.dumps(data,separators=(',',':'))+'\n')
        tmp.replace(out/'cubic.json')
def work_cubic(task):
    try:run_cubic(task[0]);return True
    except Exception:traceback.print_exc();return False
if __name__=='__main__':
    memory_guard.WORKER=1450<<20
    raise SystemExit(0 if memory_guard._run(work_cubic,[(Path.cwd(),)],1) else 1)
