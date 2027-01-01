"""Route and trace five-particle CF^4 one-loop/tree interferences at generic d."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from functools import cache
from itertools import combinations, permutations
from pathlib import Path
import json, lzma, re, subprocess, sys

form = '/home/anjie/programs/form/bin/form'
p1,p2,p3,p4,p5,l = basis = tuple(tuple(int(i==j) for j in range(6)) for i in range(6))
def add(*v): return tuple(map(sum,zip(*v)))
def neg(v): return tuple(-i for i in v)
q = add(*basis[:5])
indices = 'abch'
particles = '12345'
invariants = ['s'+i+j for i,j in combinations(particles,2)]+['t'+i for i in particles]+['u']

def chord(vertices):
    """Pin the orientation of the virtual index c. Drop external on-shell self energies."""
    for seq in permutations(vertices+'cC'):
        seq = ''.join(seq)
        if seq.index('c')<seq.index('C') and not seq.startswith('cC') and not seq.endswith('cC'):
            yield seq

def line(i,j,seq,mom,tag):
    r,word,den = i,[],[]
    for pos,v in enumerate(seq):
        word.append(tag if v=='J' else v.lower())
        r = add(r,mom[v])
        if pos+1<len(seq):
            word.append(r)
            den.append(r)
    assert r==neg(j)
    return tuple(word),tuple(den)

@cache
def square(v):
    return neg(v) if (v[-1] or next(i for i in v if i))<0 else v

def permute(v,order):
    return tuple(v[i] for i in order)+(v[-1],)

def transform(v,order,sgn,shift):
    return tuple(v[i]+v[-1]*a for i,a in zip(order,shift))+(sgn*v[-1],)

@cache
def translations(den):
    # Minimize negative entries before enumerating tag-preserving permutations.
    cand = []
    for v in set(den):
        if not v[-1]: continue
        assert v[-1]==1
        shift = neg(v[:-1])+(0,)
        for sgn in (1,-1):
            ds = [square(transform(a,range(5),sgn,shift)) for a in den]
            assert l in ds
            cand.append((sum(i<0 for a in ds for i in a),ds,sgn,shift))
    best = min(c[0] for c in cand)
    return tuple((ds,sgn,shift) for n,ds,sgn,shift in cand if n==best)

@cache
def canonical(den,tag):
    # order lists old legs at new positions. Nonloop squares all have a common sign.
    return min((tuple(sorted(square(permute(v,order)) for v in ds)),order,sgn,permute(shift,order))
               for ds,sgn,shift in translations(den) for tail in permutations(i for i in range(5) if i!=tag)
               for order in [(tag,)+tail])

def route(row):
    ident,word,den,factor = row
    assert len(word)==20 and len(den)==9 and isinstance(factor,int)
    assert sorted(x for x in word if type(x)==str)==sorted(indices*2)
    tag = int(ident[-1])-1
    ds,order,sgn,shift = canonical(tuple(sorted(map(square,den))),tag)
    def mv(v):
        return transform(v,order,sgn,shift) if isinstance(v,tuple) else v
    assert mv(basis[tag])==p1 and ds==tuple(sorted(map(square,map(mv,den))))
    return ident,tuple(map(mv,word)),ds,factor,(order,sgn,shift)

def sources():
    # Fix external gluon order on the loop side. S3 cancels 1/3!.
    mom = dict(a=p3,b=p4,h=p5,c=l,C=neg(l),J=neg(q))
    for left in chord('abhJ'):
        if ''.join(v for v in left if v in 'abh')!='abh': continue
        for perm in permutations('abhJ'):
            right=''.join(perm)
            for tag,t in enumerate(basis[:5],1):
                A,da=line(p1,p2,left,mom,t)
                B,db=line(p1,p2,right,mom,t)
                yield f'G.{left}.{right}.{tag}',(p1,)+A+(p2,)+B[::-1],da+db+(l,),-2

here = Path(__file__).resolve().parent
trace = here.parent/'six'/'trace'
sys.path.insert(0,str(trace))
from generate import compact, prepare

def grouped(rows):
    # Slot 6 is l. All routed vectors here are signed sums over subsets.
    table = defaultdict(Counter)
    routing = []
    for ident,word,ds,factor,(order,sgn,shift) in map(route,rows):
        scale = factor
        names = []
        for v in word:
            if isinstance(v,str):
                names.append(v)
                continue
            a = square(v)
            assert set(a)<={0,1}
            if a!=v:scale=-scale
            names.append('p'+''.join(str(i+1) for i,n in enumerate(a) if n))
        table[ds][tuple(names)] += scale
        routing.append(dict(id=ident,order=[k+1 for k in order],loop=[*shift[:5],sgn],
                            factor=factor,ds=ds))
    assert len({r['id'] for r in routing})==len(routing)
    pos = {ds:j for j,ds in enumerate(sorted(table))}
    for r in routing:r['group']=pos[r.pop('ds')]
    return {str(j):compact(table[ds]) for ds,j in pos.items()},list(pos),routing

def run(out,i,groups):
    work=out/f'part{i}'
    work.mkdir()
    prepare(work,groups)
    match = re.compile(r'[stu0-9d/*+^-]+')
    expr={}
    with subprocess.Popen([out/'contract'],cwd=work,stdout=subprocess.PIPE,text=True) as proc:
        for j in groups:
            key,p=proc.stdout.readline().rstrip().split(' ')
            assert key==j and match.fullmatch(p)
            expr[j]=p
        assert not proc.stdout.read() and proc.wait()==0
    return expr

def project(out,rows,channel,workers=4):
    out = Path(out).resolve()
    out.mkdir(exist_ok=True,parents=True)
    groups,den,routing = grouped(rows)
    print('rows',len(routing),'groups',len(groups),'words',sum(map(len,groups.values())),flush=True)
    with lzma.open(out/'routing.json.xz','wt') as f:
        json.dump(routing,f,separators=(',',':'))
        f.write('\n')
    subprocess.run(['g++','-std=c++17','-DVRRR','-O3','-march=native','-Wall','-Wextra',
                    '-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',
                    trace/'contract.cpp','-o',out/'contract'],check=True)
    with ThreadPoolExecutor(workers) as pool:
        jobs=[pool.submit(run,out,i,dict(list(groups.items())[i::workers]))for i in range(workers)]
        expr={k:v for job in jobs for k,v in job.result().items()}
    assert expr.keys()==groups.keys()
    print('nonzero groups',sum(p!='0' for p in expr.values()),flush=True)
    with lzma.open(out/'projected.json.xz','wt',preset=1) as f:
        f.write('[')
        for j,ds in enumerate(den):
            if j:f.write(',')
            json.dump(dict(channel=channel,den=ds,tag=1,num=expr[str(j)]),f,separators=(',',':'))
        f.write(']\n')

if __name__=='__main__':
    assert __debug__
    project(Path(sys.argv[1]),sources(),'qqggg')
