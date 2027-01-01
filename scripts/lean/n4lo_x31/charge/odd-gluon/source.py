"""Connected parity-odd VA 3-gluon cut. Unit-weight antisymmetric three-form."""
from collections import defaultdict, Counter
from itertools import permutations, product
from pathlib import Path
import json,gzip,re,subprocess,sys,os
ROOT=Path(os.environ.get('EC_N4LO',Path.home()/'EC_N4LO')).resolve()
sys.path.insert(0,str(ROOT/'scripts/lean/n4lo_x31'))
from rrr.source import LEGS, PAIRS, MOMENTA, FORM, canonical
from rrr_gluon.source import diagrams, COLORS, vertex, collect

def primary(word,tag='p1'):
    assert word.count('J')==2
    def trace(vec,ax):
        return 'g_(1,'+word.replace('J',vec,1).replace('J',ax)+')'
    return '('+trace('mu','q,mu,'+tag)+'-'+trace('q',tag)+'+q.'+tag+'*'+trace('mu','mu')+'-'+trace(tag,'q')+')'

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
                for tag,charge in [('1',1),('2',-1)]:
                    ds,image=canonical(tag,den)
                    key='x1,'+','.join('s'+d for d in ds)
                    rename=dict(zip(LEGS,image))
                    assert rename[tag]=='1'
                    def leg(t):
                        if t.isdigit():return 'p'+''.join(sorted(rename[k] for k in t))
                        return t
                    gamma=','.join(map(leg,word))
                    vertices=tuple(tuple(map(leg,v)) for v in vl+vr)
                    grouped[key][gamma,vertices,COLORS[order]]+=sign*charge
                    maps.append((order,ward,il,ir,tag,sign,''.join(image),key,charge))
    assert len(maps)==2*(6*16**2+(4*7+2*4)**2)
    return grouped,maps


def program(grouped,name):
    yield 'Off Statistics;'
    yield 'S d,FFF,FFA,FAA,'+','.join('s'+p for p in PAIRS)+';'
    yield 'Dimension d;'
    yield 'V q,'+','.join('p'+p for p in MOMENTA)+';'
    yield 'I a,b,c,l,m,r,t,mu;'
    born='p1,J,p2,J'
    yield 'L Born=-2*'+primary(born)+'+2*'+primary(born,'p2')+';'
    for i,terms in enumerate(grouped.values()):
        # Color matrix /4 and signed conjugated three-form /2.
        yield f'L F{i} = -1/8*('
        for (word,vertices,(f,g,h)),coeff in terms.items():
            if not coeff:continue
            factor=''.join('*'+vertex(v)for v in vertices)
            yield f'{coeff:+d}*({f}*FFF+{g}*FFA+{h}*FAA)*'+primary(word)+factor
        yield ');'
    yield 'contract;'
    yield 'tracen,1;'
    yield '.sort'
    yield 'Skip Born;'
    yield 'id q=p1+p2+p3+p4+p5;'
    yield '.sort'
    yield 'Skip; NSkip Born;'
    yield 'id q=p1+p2;'
    yield '.sort'
    for m in reversed(MOMENTA[5:]):
        yield 'id p'+m+' = '+'+'.join('p'+p for p in m)+';'
    for i in LEGS:yield f'id p{i}.p{i}=0;'
    for i,j in PAIRS:yield f'id p{i}.p{j}=s{i}{j}/2;'
    yield '.sort'
    yield f'#write <{name}.born> "%E", Born'
    yield 'Bracket FFF,FFA,FAA;'
    yield '.sort'
    yield 'Format 255;'
    for i in range(len(grouped)):
        yield f'#write <{name}.out> "{i}=%E;", F{i}'
    yield '.end'


def run(path,name,g):
    inpath=path/(name+'.frm')
    assert not (path/(name+'.born')).exists() and not (path/(name+'.out')).exists()
    inpath.write_text('\n'.join(program(g,name))+'\n')
    with (path/(name+'.log')).open('w') as log:
        subprocess.run([FORM,'-q',inpath.name],cwd=path,stdout=log,stderr=subprocess.STDOUT,
                       timeout=1200,check=True)
    assert ''.join((path/(name+'.born')).read_text().split())=='-8*s12^2+4*d*s12^2'
    print(name,len(g),'groups done',flush=True)


if __name__=='__main__':
    import concurrent.futures
    path=Path(sys.argv[1]).resolve()
    path.mkdir(parents=True,exist_ok=True)
    (path/'form.set').write_text('ScratchSize 80M\nLargeSize 170M\nSmallSize 18M\nSmallExtension 32M\nSortIOSize 1M\nWorkspace 10M\n')
    grouped,maps=groups()
    ordered=sorted(grouped.items(),key=lambda item:-len(item[1]))
    chunks=[(f'g{i}',dict(ordered[i::12])) for i in range(12)]
    if '--collect' not in sys.argv:
        with concurrent.futures.ThreadPoolExecutor(2) as pool:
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
