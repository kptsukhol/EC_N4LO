"""Charge-weighted 4q+g cut from the generic-d five-body amplitudes."""
from collections import defaultdict
from itertools import product
from pathlib import Path
import os
import json
import re
import subprocess
import sys

ROOT=Path(os.environ.get('EC_N4LO',Path.home()/'EC_N4LO')).resolve()
sys.path.insert(0,str(ROOT/'scripts/lean/n4lo_x31'))
from rrr_pairs.source import (CHANNELS, LEGS, PAIRS, FORM, amplitude, canonical,
                              program, save)
# Fermi sign/multiplicity -2 is included by program for exchange.
TAGS={'direct':(1,1,0,0,0), 'exchange':(1,1,1,-1,0)}


def groups(mode,colors):
    right={'direct':'1234','exchange':'3214'}[mode]
    names=CHANNELS[mode]
    maps=[]
    groups=defaultdict(list)
    active={name:set() for name in names}
    for L,R in product(amplitude(*'1234','l'),amplitude(*right,'r')):
        il,a,p,s,dl,cl,fl=L
        ir,b,q,t,dr,cr,fr=R
        first=('1',)+p+('2',)+q[::-1]
        last=('3',)+s+('4',)+t[::-1]
        traces=(first+last,) if mode=='exchange' else (first,last)
        projection=[colors[name][a][b] for name in names]
        for tag,weight in zip(LEGS,TAGS[mode],strict=True):
            ds,order=canonical(tag,tuple(sorted(dl+dr)))
            key='x1,x1,'+','.join('s'+d for d in ds)
            maps.append([il,ir,tag,cl*cr,a,b,''.join(order),key,weight])
            if not weight or all(f=='0' for f in projection):
                continue
            perm=dict(zip(LEGS,order))
            assert perm[tag]=='1'
            def rename(s):
                if s=='J':
                    return 'p1'
                return 'p'+''.join(sorted(perm[v] for v in s)) if s.isdigit() else s
            factors=[f'g_({n},'+','.join(map(rename,word))+')' for n,word in enumerate(traces,1)]
            factors.extend(rename(f)+'(a)' for f in (fl,fr) if f)
            weights=[]
            for name,c in zip(names,projection,strict=True):
                if c!='0':
                    weights.append('('+c+')*c'+name)
                    active[name].add(key)
            groups[key].append(f'{cl*cr*weight:+d}*('+'+'.join(weights)+')*'+'*'.join(factors))
    assert len(maps)==22**2*5
    return groups,maps,active

def run(work,mode):
    colors=json.loads((work/'color.json').read_text())
    table,maps,active=groups(mode,colors)
    print(mode,len(maps),len(table),flush=True)
    save(work,mode+'.maps',maps)
    (work/(mode+'.frm')).write_text('\n'.join(program(mode,table))+'\n')
    subprocess.run([FORM,'-q',mode+'.frm'],cwd=work,check=True)
    text=re.sub(r'[\s\\]+','',(work/(mode+'.out')).read_text())
    rows=text.split(';')
    assert len(rows)==len(table)+1 and not rows[-1]
    results={n:{} for n in CHANNELS[mode]}
    for i,(key,row) in enumerate(zip(table,rows)):
        index,poly=row.split('=')
        assert index==str(i)
        split=defaultdict(list)
        if poly!='0':
            for term in re.findall(r'[+-]?[^+-]+',poly):
                name,=re.findall(r'c([A-Za-z]+)',term)
                assert name in results and key in active[name]
                t=re.sub(r'\*c'+name+r'\b','',term)
                assert re.fullmatch(r'(?:s(?:'+'|'.join(PAIRS)+r')|[d0-9*/^+\-])+',t),term
                split[name].append(t)
        for name in results:
            if key in active[name]:
                results[name][key]=''.join(split[name]).lstrip('+') or '0'
    for name,data in results.items():
        raw=save(work,name,data)
        print(name,len(data),sum(v!='0' for v in data.values()),flush=True)


if __name__=='__main__':
    work=Path(sys.argv[1]).resolve()
    work.mkdir(parents=True,exist_ok=True)
    script=ROOT/'scripts/lean/n4lo_x31/rrr_pairs/color.wls'
    subprocess.run([os.environ.get('WOLFRAM_KERNEL',str(Path.home()/'programs/WolframEngine/15.0/Executables/WolframKernel')),
                    '-noprompt','-script',str(script)],cwd=work,check=True)
    for mode in TAGS:
        run(work,mode)
