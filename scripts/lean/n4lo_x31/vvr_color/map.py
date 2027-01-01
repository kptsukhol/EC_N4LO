"""Map all graphs to the CF^3 families and prepare only new Kira targets."""
from graphs import *
import fixed as F
import numpy as np
from collections import defaultdict

def map_graph(pool):
    dyn=[v for v in pool if any(v[3:])]
    assert all(t in map(tuple,dyn) for t in (k,l))
    for f,props in F.families.items():
        inds={F.canonical(u):i for i,u in enumerate(props[:7])}
        for K,L in itertools.product(props[:7]+list(map(neg,props[:7])),repeat=2):
            if abs(K[3]*L[4]-K[4]*L[3])!=1:
                continue
            for perm in itertools.permutations([p,b,r]):
                basis=(*perm,K,L)
                def trans(v):
                    return F.canonical(tuple(sum(a*c for a,c in zip(v,col)) for col in zip(*basis)))
                if all(trans(v) in inds for v in dyn):
                    return f,basis,tuple(inds[trans(v)] for v in dyn)
    raise LookupError(pool)

def reduce_map(rows,work):
    deck=['Off Statistics;', 'Symbols d,x,y,z,h1,h2,h12,a1,a2,b1,b2,c1,c2,u,v,w,t0,...,t8;']
    by_graph=defaultdict(list)
    for i,row in enumerate(rows):
        by_graph[row['id'].split(':')[0]].append((i,row))
    matrices={name:F.family_matrix(pr) for name,pr in F.families.items()}
    out=[]
    for name,group in by_graph.items():
        fam,basis,indices=map_graph(group[0][1]['den'])
        nus=[indices.count(i) for i in range(9)]
        for i,row in group:
            assert [u for u in row['den'] if any(u[3:])]==[u for u in group[0][1]['den'] if any(u[3:])]
            deck.append(f'L F{i}={row["num"]};')
            weight=F.dot2(q,basis[row['tag']-1])@matrices[fam]
            den='('+F.linear(weight)+')'
            for prop in row['den']:
                if not any(prop[3:]):
                    v=np.array(prop)@np.array(basis)
                    den+='*('+F.linear(F.square(v)@matrices[fam])+')'
            out.append(dict(id=row['id'],colors=row['colors'],den=den,basis=basis,fam=fam,indices=nus,i=i))
        for sym,(a,b0) in zip(F.sp,F.pairs):
            v=F.square(basis[a]) if a==b0 else F.dot2(basis[a],basis[b0])
            deck.append(f'id {sym}={F.linear(v@matrices[fam])};')
        deck.extend(['.sort','Format 255;'])
        for i,row in group:
            deck.append(f'#write <num{i}> "%E",F{i}')
        deck.extend(['Drop;', '.sort'])
    deck.append('.end')
    (work/'map.frm').write_text('\n'.join(deck)+'\n')
    form=shutil.which('form') or str(Path.home()/'programs/form/bin/form')
    subprocess.run([form,'-q','map.frm'],cwd=work,check=True)
    for row in out:
        nus=row.pop('indices')
        i=row.pop('i')
        exp=re.sub(r'[\s\\]+','',(work/f'num{i}').read_text())
        assert re.fullmatch(r'(?:[0-9*^+\-/duvw]|t[0-8])+',exp)
        coeff=defaultdict(str)
        for mon in re.findall('[+-]?[^+-]+',exp):
            nu=nus.copy()
            sign='-' if mon.startswith('-') else '+'
            rest=[]
            for fac in mon.lstrip('+-').split('*'):
                if fac.startswith('t'):
                    nu[int(fac[1])]-=int(fac[3:]) if '^' in fac else 1
                else:
                    rest.append(fac)
            key=row['fam']+'['+','.join(map(str,nu))+']'
            coeff[key]+=sign+('*'.join(rest) or '1')
        row['num']=dict(coeff)
    # FORM also emits fractional monomials for three- and four-gluon vertices.
    def modular(expr):
        return re.sub(r'/(\d+)',lambda t:'*'+str(pow(int(t[1]),-1,1000003)),expr)
    F.verify([dict(row,num={k:modular(v) for k,v in row['num'].items()}) for row in out],
             {row['id']:dict(row,num=modular(row['num'])) for row in rows})
    return out

def cached(dirs):
    available=set()
    for folder in dirs:
        for path in folder.glob('results/*/kira_*.m'):
            available.update(re.findall(r'\b([a-z]{2}\[[0-9,-]+\]) ->',path.read_text()))
        for path in folder.glob('results/*/masters.final'):
            available.update(line.split()[0] for line in path.read_text().splitlines())
    return available

def prepare(work,rows,cache):
    all_targets={i for row in rows for i in row['num']}
    needed=all_targets-cached(cache)
    print(len(all_targets),'targets,',len(needed),'new')
    ts=defaultdict(set)
    for i in needed:
        ts[i[:2]].add(tuple(map(int,i[3:-1].split(','))))
    if not needed:return
    for f in F.families:
        if not ts[f]:
            ts[f].add((1,)*7+(0,0))
    F.config(work,ts)
    yml=(work/'jobs.yaml').read_text()
    for f,v in ts.items():
        dot=max(sum(max(0,n-1) for n in nu) for nu in v)
        if dot>1:
            yml=re.sub('('+r'topologies: \['+f+r'\].*?)r: 8, s: (\d+), d: 1',
                       lambda t:f'{t[1]}r: {7+dot}, s: {t[2]}, d: {dot}',yml)
    (work/'jobs.yaml').write_text(yml)

if __name__=='__main__':
    work=Path(sys.argv[1])
    work.mkdir()
    files,dirs=sys.argv[2:sys.argv.index('--')],sys.argv[sys.argv.index('--')+1:]
    rows=[row for path in files for row in json.loads(Path(path).read_text())]
    assert len(rows)==len({r['id'] for r in rows})
    mapped=reduce_map(rows,work)
    (work/'fixed.json').write_text(json.dumps(mapped,separators=(',',':'))+'\n')
    prepare(work,mapped,list(map(Path,dirs)))
