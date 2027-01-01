"""Check the m3 linear IBP plans and their C++ equation reader on actual rows.

Run with scripts/run_py312.sh -B scripts/lean/n4lo_cf4/reduce/plan_test.py /tmp/cf4_src/m3.
A one-dimensional momentum assignment suffices for each probe. Rank-one
Gram matrices span all 15 quadratic coordinates, including the external scale.
"""
from collections import Counter,defaultdict
from io import StringIO
from itertools import combinations_with_replacement
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import plan

HERE=Path(__file__).resolve().parent
POINTS=((1000003,734),(998244353,308643))
# Call the production parser, shift convention, index packing and lower flag.
READER=r'''
#include <bits/stdc++.h>
#include "quotient.h"
int main(){
    using namespace cf4;
    int p,d;
    while(std::cin>>p>>d){
        Index n{};
        for(int j=0,x;j<14;j++){std::cin>>x;n[j]=x;}
        cut::Cut op(std::cin,p,d);
        for(const auto& e:op.op){
            op.equation(cut::code(n),e,[&](cut::U q,cut::I c,bool lower){
                std::cout<<lower<<" "<<cut::mod(c);
                auto r=cut::index(q);
                for(int j=0;j<14;j++)std::cout<<" "<<int(r[j]);
                std::cout<<"\n";
            });
            std::cout<<"end\n";
        }
    }
    assert(std::cin.eof());
}
'''


def sector(n,delta):
    assert len(n)==14 and max(n[11:])<=0
    return (1<<delta)|sum(1<<j for j,m in enumerate(n[:11]) if m>0)


def sample(root,key,data,stats):
    """Pick one nonzero real irreducible-sector row per shifted family."""
    delta=data['powers'].index(1)
    cuts=json.loads((root/(key+'.cuts')).read_text())
    classes=cuts['classes']
    cases=[]
    with (root/(key+'.txt')).open('rb') as src:
        size=src.seek(0,2)
        for samples in (128,2049):
            for k in range(samples):
                src.seek(size*k//samples)
                if k:src.readline()
                row=tuple(map(int,src.readline().split()))
                assert len(row)==27
                n=row[:14]
                mask=sector(n,delta)
                if not classes.get(str(mask),'').startswith('irreducible'):continue
                if any(not sum(v*pow(d,i,p) for i,v in enumerate(row[14:]))%p for p,d in POINTS):continue
                cost=(sum(x<0 for x in n[11:]),n[delta]<=0,n[delta]<0,sum(x==1 for x in n[:11]))
                cases.append((cost,n,mask))
            if cases:break
    assert cases,key
    _,n,mask=max(cases)
    stats[classes[str(mask)]]+=1
    stats['shift_negative' if n[delta]<0 else 'shift_zero' if n[delta]==0 else 'shift_positive']+=1
    return n,delta,mask


def forms(data):
    """Use the current and chord routing plus ISP names, independently of H and J."""
    j=data['j']
    chords=data['chords']
    isp=[]
    for name in data['basis']['forms'][11:]:
        i,k=map(int,re.fullmatch(r'2\*(\d+)\.(\d+)',name).groups())
        isp.append((i,k))
    def evaluate(x):
        L,*K,p=x
        lines=[L-(r<j)*p-sum(h for (a,b),h in zip(chords,K,strict=True) if a<=r<b)
               for r in range(8)]
        return [q*q for q in lines+K]+[2*x[i]*x[k] for i,k in isp]+[p*p]
    return evaluate


def difference(x,A,F):
    """Exact directional derivative of each quadratic, with the direction held fixed."""
    y=[sum(t*z for t,z in zip(v,x,strict=True)) for v in A]+[0]
    plus=F([u+v for u,v in zip(x,y)])
    minus=F([u-v for u,v in zip(x,y)])
    assert all((a-b)%2==0 for a,b in zip(plus,minus))
    return [(a-b)//2 for a,b in zip(plus,minus)]


def direction(div,moves,F):
    # Recover the 4x5 infinitesimal matrix directly from the changes of the
    # four bare loop squares (slots 8-11). No generator direction is supplied.
    def point(i,j):
        return tuple(int(k==i or k==j) for k in range(5))
    def grad(x):
        z=F(x)
        h=[0]*15
        for i,j,c in moves:h[i]-=c*z[j]
        return h
    grid={point(i,j):grad(point(i,j)) for i,j in combinations_with_replacement(range(5),2)}
    A=[]
    for i in range(4):
        diag=grid[point(i,i)][7+i]
        row=[grid[point(i,j)][7+i]-(j!=i)*diag for j in range(5)]
        assert all(x%2==0 for x in row)
        A.append([x//2 for x in row])
    assert div==sum(A[i][i] for i in range(4))
    for x,h in grid.items():assert h==difference(x,A,F)
    return A


def rank(rows,p):
    piv={}
    for row in rows:
        for i,t in enumerate(row):
            if not t%p:continue
            if i in piv:row[:]=[(x-t*y)%p for x,y in zip(row,piv[i])]
            else:
                r=pow(t,-1,p)
                piv[i]=[x*r%p for x in row]
                break
    return len(piv)


def check(key,data,n,delta,mask,config,reader,p,d,stats):
    lines=config.splitlines()
    shift,m,count=map(int,lines[0].split())
    assert shift==delta and m==mask and len(lines)==1+count+20
    for master in lines[1:1+count]:
        assert sector(list(map(int,master.split())),delta)==mask
    F=forms(data)
    x=(2,7,29,113,1)
    z=F(x)
    assert all(t%p for t in z)
    eps=(4-d)*pow(2,-1,p)%p
    powers=[v+(j==delta)*eps for j,v in enumerate(n)]
    directions=[]
    for line in lines[1+count:]:
        div,length,*raw=map(int,line.split())
        assert len(raw)==3*length
        moves=list(zip(raw[::3],raw[1::3],raw[2::3]))
        assert all(0<=i<14 and 0<=j<=14 and c for i,j,c in moves)
        A=direction(div,moves,F)
        assert rank([r[:] for r in A],p)==1
        directions.append(sum(A,[]))
        # Compare each coefficient and the cut classification of every term.
        expected=defaultdict(int)
        expected[n]=div*d
        for i,j,c in moves:
            q=list(n)
            q[i]+=1
            if j!=14:q[j]-=1
            expected[tuple(q)]+=c*powers[i]
            if powers[i]%p:
                stats['constant']+=j==14
                stats['ISP derivative']+=i>=11
                stats['shift derivative']+=i==delta
        got=defaultdict(int)
        normalized=0
        for row in reader:
            if row=='end':break
            lower,w,*q=map(int,row.split())
            assert lower==(sector(q,delta)!=mask) and 0<=w<p
            got[tuple(q)]+=w
            normalized+=w*product_ratio(z,n,q,p)
            stats['lower terms']+=lower
        else:raise ValueError('short C++ response')
        assert all((expected[k]-got[k])%p==0 for k in set(expected)|set(got)),key
        # Independent logarithmic derivative at a nonsingular assignment.
        direct=d*sum(A[i][i] for i in range(4))
        for power,t,h in zip(powers,z,difference(x,A,F)):
            direct-=power*h*pow(t,-1,p)
        assert (normalized-direct)%p==0,key
        stats['equations']+=1
    assert rank(directions,p)==20,key
    stats['full rank plans']+=1


def product_ratio(z,n,q,p):
    value=1
    for t,i,j in zip(z,n,q):
        if i!=j:value=value*pow(t,i-j,p)%p
    return value


def run(root):
    stats=Counter()
    items=json.loads((root/'index.json').read_text())
    plans=[]
    payload=StringIO()
    for key,data in items.items():
        n,delta,mask=sample(root,key,data,stats)
        buf=StringIO()
        plan.write(root,key,mask,buf)
        cfg=buf.getvalue()
        plans.append((key,data,n,delta,mask,cfg))
        for p,d in POINTS:
            print(p,d,*n,file=payload)
            payload.write(cfg)
    with tempfile.TemporaryDirectory() as temp:
        exe=Path(temp)/'read_plan'
        subprocess.run(['g++','-std=c++17','-O2','-I',HERE,'-x','c++','-','-o',exe],
                       input=READER,text=True,check=True)
        out=subprocess.check_output([exe],input=payload.getvalue(),text=True)
    reader=iter(out.splitlines())
    for args in plans:
        for p,d in POINTS:check(*args,reader,p,d,stats)
    assert next(reader,None) is None
    assert all(stats[k]>0 for k in ('constant','ISP derivative','shift derivative','lower terms',
                                     'shift_negative','shift_zero','shift_positive'))
    print(json.dumps(dict(points=POINTS,families=len(items),counts=stats),indent=1))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('keep assertions enabled')
    run(Path(sys.argv[1]))
