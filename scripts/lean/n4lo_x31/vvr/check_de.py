"""Differentiate the actual scalar integrals at q²=1, y=2, z=3 for a DE map check."""
from fractions import Fraction as Q
from basis import basis
from pathlib import Path
import sys,shutil
import numpy as np
from fixed import family_matrix, dot2, families

def derivative(f,nu,rates,inverse):
    row={}
    for i,n in enumerate(nu):
        if not n:
            continue
        v=families[f][i]
        # Scaled external momenta keep the three external lines on shell.
        dv=[a*b for a,b in zip(v,rates)]+[0,0]
        factors=dot2(v,dv)@inverse
        factors=list(factors[3:])+[np.dot(factors[:3],[-4,2,3])]
        for j,c in enumerate(factors):
            if c:
                mu=list(nu)
                mu[i]+=1
                if j!=9:
                    mu[j]-=1
                k=f+'['+','.join(map(str,mu))+']'
                row[k]=row.get(k,0)-n*c
    return row

if __name__=='__main__':
    src,out=map(Path,sys.argv[1:])
    shutil.copytree(src/'config',out/'config')
    kin=out/'config/kinematics.yaml'
    kin.write_text(kin.read_text().replace(',[y,2],[z,2]','').replace('],y]','],2*s]').replace('],z]','],3*s]').replace('],s-y-z]','],-4*s]'))
    (out/'jobs.yaml').write_text((src/'jobs.yaml').read_text().replace('r: 8, s: 2, d: 1','r: 9, s: 1, d: 2'))
    x,y,z=Q(-4),Q(2),Q(3)
    vy=[(-1/x+1/y)/2,(-1/x-1/y)/2,(1/x+1/y)/2]
    vz=[(-1/x-1/z)/2,(-1/x+1/z)/2,(1/x+1/z)/2]
    for f,ints in basis.items():
        inverse=family_matrix(families[f])
        targets=set((src/f'{f}.txt').read_text().splitlines())
        for axis,rates in [('y',vy),('z',vz)]:
            rows=[]
            for idx in ints.split():
                co=derivative(f,tuple(map(int,idx+'00')),rates,inverse)
                targets.update(co)
                rows.append('+'.join(f'({v})*{k}' for k,v in co.items()))
            (out/f'{f}.d{axis}').write_text('{'+',\n'.join(rows)+'}\n')
        (out/f'{f}.txt').write_text('\n'.join(sorted(targets))+'\n')
