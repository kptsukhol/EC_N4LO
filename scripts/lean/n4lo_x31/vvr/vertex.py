"""Project the half-off-shell quark-gluon vertex and generate exact Kira targets."""
from pathlib import Path
import sys, subprocess, os, re, json, shutil
from collections import defaultdict
from source import G, P, EXTERNAL, words, route, vector

R = 'p1+p3'
# Integral denominators are positive Minkowski squares, R^2=1.
props = {'va':['k','l','p1+k',R+'+l',R+'+k',R+'+k+l','p1+k+l'],
         'vb':['k','l','p1+k',R+'+l',R+'+k','p1+l','p1+k+l']}

def projection(w,wd):
    family = 'vb' if w=='ABAGBJ' else 'va'
    den = list(map(vector,route(w)))+['k','l']
    assert set(den) <= set(props[family]) | {R}
    nus = tuple(den.count(p) for p in props[family])
    seq = ','.join(f'{G[c]},t{i}' for i,c in enumerate(w[:-1],1))
    transverse = f'g_(1,p1,{seq},mu)-2*g_(1,p1,{seq.replace("mu","p1")},p3)'
    ward = f'g_(1,p1,{seq.replace("mu","p3")},p3)'
    deck = ['Off Statistics;', 'Symbols d,x1,...,x7,u,v;',
            'Dimension d;', 'Indices mu,nu,rho;', 'Vectors '+','.join(P)+',t1,...,t5;',
            'L T='+transverse+';', 'L W='+ward+';', 'tracen,1;', '.sort']
    deck += [f'id t{i}={vector(v)};' for i,v in enumerate(route(w),1)]
    deck += ['id p1.p1=0; id p3.p3=0; id p1.p3=1/2;',
        'id k.k=x1; id l.l=x2; id k.l=v/2;',
        'id p1.k=(x3-x1)/2; id p3.k=(x5-x3-1)/2;',
        'id p1.l=(u-x2)/2; id p3.l=(x4-u-1)/2;',
        'id u=x7-x3-v; id v=x6-x4-x5+1;' if family=='va' else 'id u=x6; id v=x7-x3-x6;',
        '.sort','Format 255;', '#write <T> "%E",T', '#write <W> "%E",W','.end']
    (wd/'proj.frm').write_text('\n'.join(deck)+'\n')
    form=shutil.which('form') or str(Path.home()/'programs/form/bin/form')
    subprocess.run([form,'-q','proj.frm'],cwd=wd,check=True)
    rows={}
    for name in ['T','W']:
        path=wd/name
        exp=re.sub(r'[\s\\]+','',path.read_text())
        path.unlink()
        assert re.fullmatch(r'(?:[0-9*^+\-/d]|x[1-7])+',exp)
        coeff=defaultdict(str)
        for mon in re.findall('[+-]?[^+-]+',exp):
            nu=list(nus)
            s = '-' if mon.startswith('-') else '+'
            rest=[]
            for fac in mon.lstrip('+-').split('*'):
                if fac.startswith('x'):
                    nu[int(fac[1])-1]-=int(fac[3:]) if '^' in fac else 1
                else:
                    rest.append(fac)
            coeff[family+'['+','.join(map(str,nu))+']']+=s+('*'.join(rest) or '1')
        rows[name]=dict(coeff)
    return family,rows,nus

def prepare(wd):
    cfg=wd/'config'
    cfg.mkdir(parents=True)
    (cfg/'kinematics.yaml').write_text("""kinematics:
  incoming_momenta: [p1,p3,q]
  momentum_conservation: [q,-p1-p3]
  kinematic_invariants: [[s,2]]
  scalarproduct_rules:
    - [[p1,p1],0]
    - [[p3,p3],0]
    - [[p1+p3,p1+p3],s]
  symbol_to_replace_by_one: s
""")
    rows={}
    sectors=defaultdict(set)
    targets=defaultdict(set)
    for w in words():
        if not w.endswith('J') or set(route(w)).intersection(EXTERNAL):
            continue
        fam,rows[w],nus=projection(w,wd)
        sectors[fam].add(sum(1<<i for i,n in enumerate(nus) if n>0))
        for co in rows[w].values():
            targets[fam].update(co.keys())
    assert len(rows)==10
    (wd/'inputs.json').write_text(json.dumps(rows,sort_keys=True)+'\n')
    families='integralfamilies:\n'
    jobs='jobs:\n  - reduce_sectors:\n      reduce:\n'
    files=''
    for f,pr in props.items():
        tops=sorted(i for i in sectors[f] if all(j==i or j&i!=i for j in sectors[f]))
        families+=f'  - name: "{f}"\n    loop_momenta: [k,l]\n    top_level_sectors: {tops}\n    propagators:\n'
        families+=''.join(f'      - ["{p}",0]\n' for p in pr)
        print(f,tops,len(targets[f]))
        (wd/f'{f}.txt').write_text('\n'.join(sorted(targets[f]))+'\n')
        jobs+=f'        - {{topologies: [{f}], sectors: {tops}, r: 7, s: 3, d: 2}}\n'
        files+=f'          - [{f},{f}.txt]\n'
    jobs+='      select_integrals:\n        select_mandatory_list:\n'+files
    jobs+='      run_initiate: true\n      run_triangular: true\n      run_back_substitution: true\n  - kira2math:\n      target:\n'+files
    (cfg/'integralfamilies.yaml').write_text(families)
    (wd/'jobs.yaml').write_text(jobs)

if __name__=='__main__':
    wd=Path(sys.argv[1])
    prepare(wd)
    default=Path.home()/'programs'
    os.environ.setdefault('FERMATPATH',str(default/'fermat/ferl64/fer64'))
    kira=shutil.which('kira') or str(default/'kira-3.1/bin/kira')
    with (wd/'job.log').open('w') as log:
        subprocess.run([kira,'--parallel=1','jobs.yaml'],cwd=wd,stdout=log,stderr=subprocess.STDOUT,check=True)
