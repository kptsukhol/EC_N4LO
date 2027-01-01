"""Six two-loop on-shell secondary-vertex words. FORM projections and exact Kira targets."""
from pathlib import Path
from collections import defaultdict
import json,re,sys,os,subprocess
from source import virtual,K,L

home=Path.home()/'programs'
p={'va':['k','l','p3+k','-p4+l','-p4+k','-p4+k+l','p3+k+l'],
   'vb':['k','l','p3+k','-p4+l','-p4+k','p3+l','p3+k+l']}


def vec(v):
    return ''.join(('+'if n>0 else '-')+s for s,n in zip(('p1','p2','p3','p4','k','l'),v) if n).lstrip('+')


def project(v,den,wd):
    fam='vb' if v=='bcBAC' else 'va'
    ds=[vec(t)for t in den]
    assert set(ds)<=set(p[fam]),(v,ds)
    nu=[ds.count(s)for s in p[fam]]
    seq=','.join(q.lower()+',t'+str(i)for i,q in enumerate(v[:-1],1))+','+v[-1].lower()
    text=['Off Statistics;','Symbols d,x1,...,x7,u,z;','Dimension d;','Indices a,b,c;',
          'Vectors p3,p4,k,l,t1,...,t4;',f'L T=g_(1,p3,{seq},p4,a);','tracen,1;','.sort']
    text+=[f'id t{i}={name};'for i,name in enumerate(ds[:4],1)]
    text+=['id p3.p3=0; id p4.p4=0; id p3.p4=1/2;',
           'id k.k=x1; id l.l=x2; id k.l=z/2;',
           'id p3.k=(x3-x1)/2; id p4.k=(x1-x5)/2;',
           'id p3.l=(u-x2)/2; id p4.l=(x2-x4)/2;',
           'id u=x7-x3-z; id z=x6-x4-x5;'if fam=='va'else'id u=x6; id z=x7-x3-x6;',
           '.sort','Format 255;','#write <T> "%E",T','.end']
    (wd/'sec.frm').write_text('\n'.join(text)+'\n')
    subprocess.run([home/'form/bin/form','-q','sec.frm'],cwd=wd,check=True)
    raw=re.sub(r'[\s\\]+','',(wd/'T').read_text())
    (wd/'T').unlink()
    assert re.fullmatch(r'(?:[0-9*^+\-/d]|x[1-7])+',raw)
    terms=defaultdict(str)
    for mon in re.findall('[+-]?[^+-]+',raw):
        powers=nu.copy()
        factors=[]
        for f in mon.lstrip('+-').split('*'):
            if f.startswith('x'):powers[int(f[1])-1]-=int(f[3:])if '^'in f else 1
            else:factors.append(f)
        terms[fam+'['+','.join(map(str,powers))+']']+=('-'if mon.startswith('-')else'+')+('*'.join(factors)or'1')
    return fam,sum(1<<i for i,n in enumerate(nu)if n),terms


def main(wd):
    cfg=wd/'config'
    cfg.mkdir(parents=True,exist_ok=True)
    (cfg/'kinematics.yaml').write_text("""kinematics:
  incoming_momenta: [p3,p4,q]
  momentum_conservation: [q,-p3-p4]
  kinematic_invariants: [[s,2]]
  scalarproduct_rules:
    - [[p3,p3],0]
    - [[p4,p4],0]
    - [[p3+p4,p3+p4],s]
  symbol_to_replace_by_one: s
""")
    rows={}
    sectors=defaultdict(set)
    targets=defaultdict(set)
    for u,v,_,b,photons,_ in virtual():
        if u!='aJ':continue
        assert photons[-2:]==(K,L)
        f,s,rows['aJ-'+v]=project(v,b+(K,L),wd)
        sectors[f].add(s)
        targets[f].update(rows['aJ-'+v])
    assert len(rows)==6
    (wd/'inputs.json').write_text(json.dumps(rows,sort_keys=True)+'\n')
    families='integralfamilies:\n'
    jobs='jobs:\n  - reduce_sectors:\n      reduce:\n'
    files=''
    for f,pr in p.items():
        tops=sorted(i for i in sectors[f] if all(j==i or j&i!=i for j in sectors[f]))
        families+=f'  - name: "{f}"\n    loop_momenta: [k,l]\n    top_level_sectors: {tops}\n    propagators:\n'
        families+=''.join(f'      - ["{s}",0]\n'for s in pr)
        print(f,tops,len(targets[f]),flush=True)
        (wd/f'{f}.txt').write_text('\n'.join(sorted(targets[f]))+'\n')
        jobs+=f'        - {{topologies: [{f}], sectors: {tops}, r: 7, s: 3, d: 2}}\n'
        files+=f'          - [{f},{f}.txt]\n'
    jobs+='      select_integrals:\n        select_mandatory_list:\n'+files
    jobs+='      run_initiate: true\n      run_triangular: true\n      run_back_substitution: true\n  - kira2math:\n      target:\n'+files
    (cfg/'integralfamilies.yaml').write_text(families)
    (wd/'jobs.yaml').write_text(jobs)
    os.environ.setdefault('FERMATPATH',str(home/'fermat/ferl64/fer64'))
    with (wd/'job.log').open('w')as log:
        subprocess.run([home/'kira-3.1/bin/kira','--parallel=1','jobs.yaml'],cwd=wd,stdout=log,stderr=subprocess.STDOUT,check=True)


if __name__=='__main__':main(Path(sys.argv[1]).resolve())
