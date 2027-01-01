"""Pure abelian 3-loop connected bare D,V. Extra chord weights for FFA,FAA."""
from openline import *

def canonical(word):
    labels=dict(zip(dict.fromkeys(word.replace('J','')),'ABC'))
    return ''.join(labels.get(x,x) for x in word)
def live(w):
    # A prefix without an open chord is an on-shell external self-energy.
    return all(any(w[:i].count(t)%2 for t in 'ABC') for i in range(1,len(w)))
def words():
    candidates={canonical(''.join(u)) for u in permutations('AABBCCJ') if u[0]!='J' and u[-1]!='J'}
    valid={w for w in candidates if live(w)}
    representatives={w for w in valid if w<=canonical(w[::-1])}
    assert (len(candidates),len(valid),len(representatives))==(75,50,28)
    assert valid==representatives|{canonical(w[::-1]) for w in representatives}
    return sorted(representatives)
def color(w):
    r=sum((w.index(a)<w.index(c)<w.rindex(a))!=(w.index(a)<w.rindex(c)<w.rindex(a))
          for a,c in [('A','B'),('A','C'),('B','C')])
    # tr(AA BB CC), tr(ABAB CC), tr(ABACBC), tr(ABCABC)
    return dict(zip(('FFF','FFA','FAA'),(sy.S.One,-sy.Rational(r,2),sy.Rational(max(0,r-1),4))))
def graph(w):
    u=p;ps=[]
    for j,x in enumerate(w):
        v=dict(A=k,B=l,C=m,J=J)[x]
        u=add(u,neg(v) if x in w[:j] else v)
        ps.append(u)
    assert ps.pop()==neg(b)
    assert not ({p,neg(b)}&set(ps))
    multiplicity=1+int(w!=canonical(w[::-1]))
    cols={t:fmt(c*multiplicity) for t,c in color(w).items() if c}
    return 'chord_'+w,w,ps,[k,l,m],(),None,cols

def run_chords(out):
    data={}
    # Largest families first.
    graphs=sorted([graph(w) for w in words()],key=lambda g:-len(set(g[2])))
    for idx,g in enumerate(graphs,24):
        row=compute(g,out)
        data[f'v{idx:03d}']=row
        print(idx,g[0],len(set(g[2]))+3,len(row[1]['D']),len(row[1]['V']),flush=True)
        tmp=out/'chords.part'
        tmp.write_text(json.dumps(data,separators=(',',':'))+'\n')
        tmp.replace(out/'chords.json')
    assert sum(int(row[1]['colors']['FFF']) for row in data.values())==50
def work_chords(task):
    try:run_chords(task[0]);return True
    except Exception:traceback.print_exc();return False
if __name__=='__main__':
    memory_guard.WORKER=1450<<20
    raise SystemExit(0 if memory_guard.run(work_chords,[(Path.cwd(),)],1) else 1)
