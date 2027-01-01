"""CDR q qbar ggg color-ordered partial amplitudes with Ward spin subtraction."""
from collections import defaultdict, Counter
from itertools import permutations, product
from pathlib import Path
import json
import gzip
import re
import subprocess
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from rrr.source import LEGS, PAIRS, MOMENTA, FORM, canonical, line

# 4 times the coefficients of CF^3, CF^2 CA, CF CA^2 in Tr(abc R^dagger)/Nc.
COLORS={'345':(4,0,0), '354':(4,-2,0), '435':(4,-2,0),
        '453':(4,-4,1),'534':(4,-4,1),'543':(4,-6,2)}
IND=dict(zip('345','abc'))

def diagrams(order,side,ward=''):
    root,sub='lm' if side=='L' else 'rt'
    def emit(name,blocks,extra=(),coef=1,*vertices):
        outgoing=dict(blocks)
        keys=list(outgoing)
        assert len(keys)==len(blocks)
        for j in range(len(keys)+1):
            word,den,sign=line('1','2',keys[:j]+['J']+keys[j:],outgoing)
            yield name+str(j),word,tuple(den)+tuple(extra),coef*sign,vertices
    rev=bool(ward) and (ward[0]==order[2] or ward==order[1:])
    x,y,z=order[::-1] if rev else order
    a,b,c=(IND[s] for s in (x,y,z))
    xy,yz,P=[''.join(sorted(s)) for s in (x+y,y+z,order)]
    if not ward:
        yield from emit('Q',[(a,x),(b,y),(c,z)])
        yield from emit('AB',[(root,xy),(c,z)],[xy],1,(root,a,b,x,y))
        yield from emit('BC',[(a,x),(root,yz)],[yz],1,(root,b,c,y,z))
        yield from emit('ABC',[(root,P)],[xy,P],1,(root,sub,c,xy,z),(sub,a,b,x,y))
        yield from emit('BCA',[(root,P)],[yz,P],1,(root,a,sub,x,yz),(sub,b,c,y,z))
        yield from emit('V4',[(root,P)],[P],1,(root,a,b,c))
    elif ward[1]==y or ward[0]==y:
        i=ward[0]
        sign=1 if i==x else -1
        chain=[(root,xy),(c,z)]
        yield from emit('D',chain[::-1] if rev else chain,[xy],-sign if rev else sign,(root,i))
        yield from emit('V',[(root,P)],[xy,P],sign,(root,sub,c,xy,z),(sub,i))
        yield from emit('H',[(root,P)],[yz,P],sign,(root,i if i==x else yz),(c,y))
    else:
        assert ward==x+z
        yield from emit('E',[(root,P)],[xy,P],1,(root,xy),(b,x))
        yield from emit('F',[(root,P)],[yz,P],-1,(root,x),(b,z))

def groups():
    grouped=defaultdict(Counter)
    maps=[]
    for order in COLORS:
        for ward in ['']+[''.join(ij) for ij in permutations('345',2)]:
            for L,R in product(diagrams('345','L',ward),diagrams(order,'R',ward[::-1])):
                il,wl,dl,cl,vl=L
                ir,wr,dr,cr,vr=R
                den=tuple(sorted(dl+dr))
                sign=cl*cr*(1 if ward else -1)
                word=('1',)+wl+('2',)+wr[::-1]
                for tag in LEGS:
                    ds,image=canonical(tag,den)
                    key='x1,'+','.join('s'+d for d in ds)
                    rename=dict(zip(LEGS,image))
                    def leg(t):
                        if t=='J':return 'p1'
                        if t.isdigit():return 'p'+''.join(sorted(rename[k] for k in t))
                        return t
                    gamma=','.join(map(leg,word))
                    vertices=tuple(tuple(map(leg,v))for v in vl+vr)
                    grouped[key][gamma,vertices,COLORS[order]]+=sign
                    maps.append((order,ward,il,ir,tag,sign,''.join(image),key))
    assert len(maps)==5*(6*16**2+(4*7+2*4)**2)
    return grouped,maps

def vertex(v):
    if len(v)==2:
        m,p=v
        return f'{p}({m})'
    if len(v)==4:
        m,a,b,c=v
        return f'(2*d_({m},{b})*d_({a},{c})-d_({m},{c})*d_({a},{b})-d_({m},{a})*d_({b},{c}))'
    m,a,b,p,q=v
    return (f'(d_({m},{a})*(2*{p}({b})+{q}({b}))-d_({m},{b})*({p}({a})+2*{q}({a}))'
            f'-d_({a},{b})*({p}({m})-{q}({m})))')

def program(grouped,name):
    yield 'Off Statistics;'
    yield 'S d,FFF,FFA,FAA,'+','.join('s'+p for p in PAIRS)+';'
    yield 'Dimension d;'
    yield 'V '+','.join('p'+p for p in MOMENTA)+';'
    yield 'I a,b,c,l,m,r,t;'
    for i,terms in enumerate(grouped.values()):
        yield f'L F{i} = 1/4*('
        for (word,vertices,(f,g,h)),coeff in terms.items():
            if not coeff:continue
            factor=''.join('*'+vertex(v)for v in vertices)
            yield f'{coeff:+d}*({f}*FFF+{g}*FFA+{h}*FAA)*g_(1,{word})'+factor
        yield ');'
    yield 'contract;'
    yield 'tracen,1;'
    yield '.sort'
    for m in reversed(MOMENTA[5:]):
        yield 'id p'+m+' = '+'+'.join('p'+p for p in m)+';'
    for i in LEGS:yield f'id p{i}.p{i}=0;'
    for i,j in PAIRS:yield f'id p{i}.p{j}=s{i}{j}/2;'
    yield '.sort'
    yield 'Bracket FFF,FFA,FAA;'
    yield '.sort'
    yield 'Format 255;'
    for i in range(len(grouped)):
        yield f'#write <{name}.out> "{i}=%E;", F{i}'
    yield '.end'


def run(path,name,g):
    inpath=path/(name+'.frm')
    inpath.write_text('\n'.join(program(g,name))+'\n')
    with (path/(name+'.log')).open('w') as log:
        subprocess.run([FORM,'-q',inpath.name],cwd=path,stdout=log,stderr=subprocess.STDOUT,
                       timeout=600,check=True)
    print(name,len(g),'groups done',flush=True)


def collect(path,name,g):
    raw=re.sub(r'[\s\\]+','',(path/(name+'.out')).read_text()).split(';')
    assert raw[-1]=='' and len(raw)==len(g)+1
    for i,key in enumerate(g):
        index,poly=raw[i].split('=')
        assert str(i)==index
        found=re.findall(r'\+(F[FA][FA])\*\(([^()]+)\)',poly)
        assert poly=='0' or poly==''.join(f'+{c}*({p})' for c,p in found), (name,i,poly[:120])
        assert len(found)==len(dict(found))
        for c,p in found:
            assert c in ('FFF','FFA','FAA')
            assert re.fullmatch(r'(?:s(?:'+'|'.join(PAIRS)+r')|[d0-9*/^+\-])+',p)
            yield c,key,p


if __name__=='__main__':
    import concurrent.futures
    path=Path(sys.argv[1]).resolve()
    path.mkdir(parents=True,exist_ok=True)
    grouped,maps=groups()
    ordered=sorted(grouped.items(),key=lambda item:-len(item[1]))
    chunks=[(f'g{i}',dict(ordered[i::3])) for i in range(3)]
    if '--collect' not in sys.argv:
        with concurrent.futures.ThreadPoolExecutor(3) as pool:
            jobs=[pool.submit(run,path,name,g) for name,g in chunks]
            for job in jobs:job.result()
    data={c:{}for c in ('FFF','FFA','FAA')}
    for name,g in chunks:
        for c,key,poly in collect(path,name,g):
            data[c][key]=poly
    data['maps']=maps
    for key,obj in data.items():
        print(key,len(obj))
        (path/(key+'.json.gz')).write_bytes(gzip.compress((json.dumps(obj,sort_keys=True)+'\n').encode(),mtime=0))
