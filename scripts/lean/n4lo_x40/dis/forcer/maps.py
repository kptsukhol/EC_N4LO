"""Ask FORCER to rewrite 2p_i.p_j against every DIS template in one pass."""
from itertools import combinations_with_replacement
from pathlib import Path
import re
import subprocess
import sys
from backend import FORM,FORCER,pn,route

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from forward import base


def graphs():
    rows={}
    for L in range(1,5):
        for t in ('q','g'):
            for _,_,edges,photons in base(L,t):
                r=route(list(dict.fromkeys(edges))+photons)
                assert rows.setdefault(r.topology,r.vx)==r.vx
    return rows


def program(rows):
    probes=[]
    for k,vx in enumerate(rows.values(),1):
        n=max(map(int,re.findall(r'p(\d+)',vx)))
        dots='+'.join(f'label^{1000*k+i*20+j}*2*{pn(i)}.{pn(j)}'
                      for i,j in combinations_with_replacement(range(n+1),2))
        # Keep every denominator present. Rewriting discards massless tadpoles.
        den='*'.join(f'(p{i}.p{i})^(-2)' for i in range(1,n+1))
        probes.append(f'{vx}*{den}*({dots})')
    return '''#-
Off Statistics;
#include forcer.h
S label;
L DIS=
'''+ '+\n'.join(probes)+''';
.sort
#define NAME "DIS"
#call loadTopologies()
#call matchTopologies(1)
#call ToForcer()
.sort
#write <probes.txt> "%E",DIS
.end
'''


def parse(rows,source):
    text=re.sub(r'[\s\\]+','',source)
    names=list(rows)
    raw={name:{} for name in names}
    for term in re.split(r'(?<!\^)(?=[+-])',text):
        if not term:
            continue
        m=re.fullmatch(r'([+-]?)(?:(\d+)\*)?label\^(\d+)\*(M[a-z0-9]+)((?:\*i\d+(?:\^-?\d+)?)*)',term)
        assert m,term
        sign,absval,label,topo,mons=m.groups()
        a=(-1 if sign=='-' else 1)*int(absval or 1)
        k,rem=divmod(int(label),1000)
        assert names[k-1]==topo,(names[k-1],topo)
        p=[0]*15
        for i,u in re.findall(r'\*i(\d+)(?:\^(-?\d+))?',mons):
            p[int(i)]=int(u or 1)
        raw[topo].setdefault(divmod(rem,20),[]).append((a,p))
    out={}
    for name,terms in raw.items():
        (q,base),=terms[0,0]
        assert q==2
        mat={}
        for ij,parts in sorted(terms.items()):
            c=[0]*15
            for a,p in parts:
                diff=[x-y for x,y in zip(p,base)]
                assert all(y>=0 for y in diff) and sum(diff)<=1
                c[diff.index(1) if any(diff) else 0]+=a
            mat[ij]=c
        check(mat,rows[name])
        out[name]=mat
    return out


def check(mat,vx):
    n=max(map(int,re.findall(r'p(\d+)',vx)))
    assert set(mat)==set(combinations_with_replacement(range(n+1),2))
    assert mat[0,0]==[2]+[0]*14
    for i in range(1,n+1):
        assert sorted(mat[i,i])==[0]*14+[2]
    for vertex in re.findall(r'vx\((.*?)\)',vx):
        edges=[(-1 if x.startswith('-') else 1,0 if 'Q' in x else int(x.lstrip('-p'))) for x in vertex.split(',')]
        for j in range(n+1):
            values=[[a*x for x in mat[tuple(sorted((i,j)))]] for a,i in edges]
            assert all(sum(col)==0 for col in zip(*values)),(vertex,j,values)


def main(work,rows=None):
    if rows is None:
        rows=graphs()
    work.mkdir(parents=True,exist_ok=True)
    (work/'probe.frm').write_text(program(rows))
    (work/'probes.txt').unlink(missing_ok=True)
    subprocess.run([FORM,'-q','-p',FORCER,'-t','.','probe.frm'],cwd=work,check=True)
    maps=parse(rows,(work/'probes.txt').read_text())
    for name,mat in maps.items():
        text=''.join(' '.join(map(str,(*ij,*c)))+'\n' for ij,c in mat.items())
        (work/f'{name}.txt').write_text(text)


if __name__=='__main__':
    assert __debug__
    main(Path(sys.argv[1]))
