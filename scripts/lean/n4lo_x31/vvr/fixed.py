"""Map 2-loop photon amplitudes to the PA/NA/NB 1->3 topologies."""
from itertools import permutations
from source import route,vector
from collections import Counter,defaultdict
from pathlib import Path
import json,re,sys,shutil,subprocess
import numpy as np

p,b,r,k,l=[tuple(int(i==j) for i in range(5)) for j in range(5)]
def add(*args):
    return tuple(map(sum,zip(*args)))
def neg(u):
    return tuple(-i for i in u)
q=add(p,b,r)
m=neg(add(k,l))
families={
 'pa':[k,add(k,neg(q)),add(k,neg(q),p),l,add(l,b),add(l,b,r),m],
 'na':[k,add(k,neg(q)),add(k,neg(q),r),l,add(l,p),m,add(m,b)],
 'nb':[k,add(k,neg(q)),l,add(l,r),m,add(m,p),add(m,p,b)]}

for name,(a,h,t,u) in zip(("pc","pd","pe"),[(neg(q),p,b,r),(p,neg(q),b,r),(p,b,r,neg(q))]):
    families[name]=[k,add(k,a),add(k,a,h),add(k,a,h,t),l,add(l,u),m]

def canonical(v):
    return v if next(i for i in v if i)>0 else neg(v)

def mapping(w):
    pool=route(w)+[k,l]
    dyn=[v for v in pool if any(v[3:])]
    for f,props in families.items():
        inds={canonical(u):i for i,u in enumerate(props)}
        for K in props+list(map(neg,props)):
            for L in props+list(map(neg,props)):
                if abs(K[3]*L[4]-K[4]*L[3])!=1:
                    continue
                for perm in permutations([p,b,r]):
                    basis=(*perm,K,L)
                    def trans(v):
                        return canonical(add(*(u if a==1 else neg(u) for u,a in zip(basis,v) if a)))
                    if all(trans(v) in inds for v in dyn[:-2]):
                        return f,basis,tuple(inds.get(trans(v),-1) for v in pool)


sp=['x','y','z','h1','h2','h12','a1','a2','b1','b2','c1','c2']
pairs=[(0,1),(0,2),(1,2),(3,3),(4,4),(3,4),(0,3),(0,4),(1,3),(1,4),(2,3),(2,4)]

def square(u):
    return np.array([u[i]*u[j] for i,j in pairs])

def dot2(u,v):
    return square(add(u,v))-square(u)-square(v)

def linear(coeff):
    return ''.join(f'{c:+d}*{v}' for c,v in zip(coeff,['u','v','w']+[f't{i}' for i in range(9)]) if c).lstrip('+') or '0'

def family_matrix(pr):
    a=np.stack([square(add(p,b)),square(add(p,r)),square(add(b,r)),*map(square,pr)])
    for i in [k,l]:
        for j in [p,b,r]:
            row=square(add(i,j))
            if np.linalg.matrix_rank(np.vstack([a,row]))>len(a):
                pr.append(add(i,j))
                a=np.vstack([a,row])
    inverse=np.rint(np.linalg.inv(a)).astype(int)
    assert np.array_equal(a@inverse,np.eye(12))
    return inverse

def inputs(src,work):
    rows=json.loads(src.read_text())
    out=defaultdict(list)
    deck=['Off Statistics;', 'Symbols d,x,y,z,h1,h2,h12,a1,a2,b1,b2,c1,c2,u,v,w,t0,...,t8;']
    for i,row in enumerate(rows):
        word,tree,tag=row['id'].split(':')
        if word[0]=='J' or word[-1]=='J':
            continue
        out[word].append((i,row))
    assert len(out)==40
    maps={word:mapping(word) for word in out}
    matrices={name:family_matrix(pr) for name,pr in families.items()}
    denoms={}
    for word,group in out.items():
        name,basis,indices=maps[word]
        for i,row in group:
            deck.append(f'L F{i}={row["num"]};')
            weight=dot2(q,basis[row['tag']-1])@matrices[name]
            den='('+linear(weight)+')'
            for prop in row['den']:
                if not any(prop[3:]):
                    v=np.array(prop)@np.array(basis)
                    den+='*('+linear(square(v)@matrices[name])+')'
            denoms[i]=den
            for v in row['den'][:5]+row['den'][6:]:
                if any(v[3:]):
                    assert canonical(tuple(np.array(v)@basis)) in {canonical(d) for d in families[name][:7]}
        for sym,(a,b0) in zip(sp,pairs):
            v=square(basis[a]) if a==b0 else dot2(basis[a],basis[b0])
            deck.append(f'id {sym}={linear(v@matrices[name])};')
        deck.extend(['.sort','Format 255;'])
        for i,row in group:
            deck.append(f'#write <num{i}> "%E",F{i}')
        deck.extend(['Drop;', '.sort'])
    deck.append('.end')
    (work/'map.frm').write_text('\n'.join(deck)+'\n')
    form=shutil.which('form') or str(Path.home()/'programs/form/bin/form')
    subprocess.run([form,'-q','map.frm'],cwd=work,check=True)
    targets=defaultdict(set)
    rows=[]
    for word,group in out.items():
        fam,basis,indices=maps[word]
        nus=[indices.count(i) for i in range(9)]
        for i,row in group:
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
                key=fam+'['+','.join(map(str,nu))+']'
                coeff[key]+=sign+('*'.join(rest) or '1')
                targets[fam].add(tuple(nu))
            rows.append(dict(id=row['id'],basis=basis,den=denoms[i],num=dict(coeff)))
    verify(rows,{r['id']:r for r in json.loads(src.read_text())})
    (work/'fixed.json').write_text(json.dumps(rows,sort_keys=True)+'\n')
    return targets

def verify(rows,original):
    # Check the full routings including tags, tree and repeated propagators at a finite-field point.
    prime=1000003
    rng=np.random.default_rng(1031)
    gram=rng.integers(2,900,(5,5),dtype=int)
    gram=gram+gram.T
    for i in range(3):
        gram[i,i]=0
    def polynomial(expr,values):
        assert re.fullmatch(r'[0-9a-dht-xyz*+()^-]+',expr)
        return eval(expr.replace('^','**'),{'__builtins__':{}},values)%prime
    for entry in rows:
        src=original[entry['id']]
        old=np.array(entry['basis'])@gram@np.transpose(entry['basis'])
        sps={a:int(old[i,j])*(1 if i==j else 2) for a,(i,j) in zip(sp,pairs)}
        lhs=polynomial(src['num'],dict(sps,d=17))
        for t in src['den']:
            lhs=lhs*pow(int(t@old@t),-1,prime)%prime
        lhs=lhs*pow(int(2*sum(old[src['tag']-1,:3])),-1,prime)%prime
        vals=dict(d=17,u=int(2*gram[0,1]),v=int(2*gram[0,2]),w=int(2*gram[1,2]))
        rhs=0
        for key,coeff in entry['num'].items():
            term=polynomial(coeff,vals)
            for t,n in zip(families[key[:2]],map(int,key[3:-1].split(','))):
                term=term*pow(int(t@gram@t),-n,prime)%prime
            rhs+=term
        assert lhs==rhs*pow(polynomial(entry['den'],vals),-1,prime)%prime,entry['id']

def config(work,targets):
    cfg=work/'config'
    cfg.mkdir()
    (cfg/'kinematics.yaml').write_text("""kinematics:
  incoming_momenta: [p1,p2,p3,q]
  momentum_conservation: [q,-p1-p2-p3]
  kinematic_invariants: [[s,2],[y,2],[z,2]]
  scalarproduct_rules:
    - [[p1,p1],0]
    - [[p2,p2],0]
    - [[p3,p3],0]
    - [[p1+p3,p1+p3],y]
    - [[p2+p3,p2+p3],z]
    - [[p1+p2,p1+p2],s-y-z]
  symbol_to_replace_by_one: s
""")
    yml='integralfamilies:\n'
    jobs='jobs:\n  - reduce_sectors:\n      reduce:\n'
    files=''
    for f,pr in families.items():
        yml+=f'  - name: "{f}"\n    loop_momenta: [k,l]\n    top_level_sectors: [127]\n    propagators:\n'
        yml+=''.join(f'      - ["{vector(v)}",0]\n' for v in pr)
        ts=sorted(targets[f])
        rank=max(-sum(min(i,0) for i in nu) for nu in ts)
        dots=max(sum(max(i-1,0) for i in nu) for nu in ts)
        print(f,len(ts),'rank',rank,'dots',dots,'sectors',Counter(sum(i>0 for i in nu) for nu in ts))
        (work/f'{f}.txt').write_text(''.join(f+'['+','.join(map(str,nu))+']\n' for nu in ts))
        jobs+=f'        - {{topologies: [{f}], sectors: [127], r: 8, s: {max(2,rank)}, d: 1}}\n'
        files+=f'          - [{f},{f}.txt]\n'
    jobs+='      select_integrals:\n        select_mandatory_list:\n'+files
    jobs+='      run_initiate: true\n      run_triangular: true\n      run_back_substitution: true\n  - kira2math:\n      target:\n'+files
    (cfg/'integralfamilies.yaml').write_text(yml)
    (work/'jobs.yaml').write_text(jobs)

if __name__=='__main__':
    work=Path(sys.argv[2])
    work.mkdir()
    config(work,inputs(Path(sys.argv[1]),work))
