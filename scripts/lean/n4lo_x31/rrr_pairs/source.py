"""CDR q qbar q' q'bar g source. Reuse the Abelian chain and extend its color basis."""
from collections import defaultdict
from itertools import product
from pathlib import Path
import gzip
import json
import re
import subprocess
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from rrr.source import FORM, LEGS, PAIRS, MOMENTA, diagrams, line, canonical

CHANNELS={'singlet':['S'], 'direct':['FFf','FAf'], 'exchange':['FFF','FFA','FAA']}


def amplitude(i,j,k,l,h):
    labels=dict(zip('1234',i+j+k+l))
    def rename(s):
        if s.isdigit():
            return ''.join(sorted(labels.get(t,t) for t in s))
        return h if s=='l' else s
    for label,p,s,den,sign in diagrams('exchange'):
        color=(int(p.index('a')>p.index('l')) if 'a' in p else 2+int(s[0]=='l'))
        yield label.replace('l',h),color,tuple(map(rename,p)),tuple(map(rename,s)),list(map(rename,den)),sign,None
    # Outgoing momenta (-R,P,g) at the cubic vertex, with R=P+g.
    P=''.join(sorted(k+l))
    R=P+'5'
    vertex=[(h,h,P,-2),(h,h,'5',-1),(P,'a',None,1),('5','a',None,-1),
            ('a',P,None,1),('a','5',None,2)]
    for order in ('J'+h,h+'J'):
        first,den,sign=line(i,j,order,{h:R})
        for t,(mu,nu,fac,c) in enumerate(vertex):
            yield order+'/V'+str(t),4,tuple(mu if v==h else v for v in first),(nu,),den+[P,R],sign*c,fac


def groups(mode,colors):
    right={'direct':'1234','singlet':'3412','exchange':'3214'}[mode]
    names=CHANNELS[mode]
    maps=[]
    groups=defaultdict(list)
    active={name:set() for name in names}
    for L,R in product(amplitude(*'1234','l'),amplitude(*right,'r')):
        il,a,p,s,dl,cl,fl=L
        ir,b,q,t,dr,cr,fr=R
        if mode=='singlet':
            q,t=t,q
        first=('1',)+p+('2',)+q[::-1]
        last=('3',)+s+('4',)+t[::-1]
        traces=(first+last,) if mode=='exchange' else (first,last)
        projection=[colors[name][a][b] for name in names]
        for tag in LEGS:
            ds,order=canonical(tag,tuple(sorted(dl+dr)))
            key='x1,'+','.join('s'+d for d in ds)
            maps.append([il,ir,tag,cl*cr,a,b,''.join(order),key])
            if all(f=='0' for f in projection):
                continue
            perm=dict(zip(LEGS,order))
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
            groups[key].append(f'{cl*cr:+d}*('+'+'.join(weights)+')*'+'*'.join(factors))
    assert len(maps)==22**2*5
    return groups,maps,active


def program(mode,groups):
    names=CHANNELS[mode]
    yield 'Off Statistics;'
    yield 'S d,'+','.join('s'+p for p in PAIRS)+','+','.join('c'+n for n in names)+';'
    yield 'Dimension d;'
    yield 'V '+','.join('p'+p for p in MOMENTA)+';'
    yield 'I a,l,r;'
    for i,terms in enumerate(groups.values()):
        # -g for the gluon, plus -2 only for identical exchange.
        yield f'L F{i} = '+('2' if mode=='exchange' else '-1')+'*('
        yield from terms
        yield ');'
    yield 'tracen,1;'
    if mode!='exchange':
        yield 'tracen,2;'
    yield 'contract;'
    yield '.sort'
    for m in reversed(MOMENTA[5:]):
        yield 'id p'+m+' = '+'+'.join('p'+p for p in m)+';'
    for i in LEGS:
        yield f'id p{i}.p{i}=0;'
    for i,j in PAIRS:
        yield f'id p{i}.p{j}=s{i}{j}/2;'
    yield '.sort'
    yield 'Format 255;'
    for i in range(len(groups)):
        yield f'#write <{mode}.out> "{i}=%E;", F{i}'
    yield '.end'


def save(work,name,data):
    raw=(json.dumps(data,sort_keys=True,indent=2 if isinstance(data,dict) else None)+'\n').encode()
    (work/(name+'.json.gz')).write_bytes(gzip.compress(raw,mtime=0))
    return raw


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
        if name=='FFF':
            ref=Path(__file__).resolve().parents[4]/'results/lean/n4lo_x31/rrr/exchange.json.gz'
            assert raw==gzip.decompress(ref.read_bytes())


if __name__=='__main__':
    work=Path(sys.argv[1]).resolve()
    work.mkdir(parents=True,exist_ok=True)
    script=Path(__file__).with_name('color.wls').resolve()
    subprocess.run(['/home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel',
                    '-noprompt','-script',str(script)],cwd=work,check=True)
    for mode in CHANNELS:
        run(work,mode)
