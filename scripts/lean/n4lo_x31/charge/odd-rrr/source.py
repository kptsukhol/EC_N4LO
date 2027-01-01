"""Generic-d VA dipole, direct and identical-quark exchange tree 4q+g cut."""
from collections import defaultdict
from itertools import product
from pathlib import Path
import os,json,re,sys,subprocess
from hashlib import sha256
ROOT=Path(os.environ.get('EC_N4LO',Path.home()/'EC_N4LO'))
src=ROOT/'scripts/lean/n4lo_x31'
sys.path.insert(0,str(src))
from rrr_pairs.source import CHANNELS, LEGS, PAIRS, FORM, amplitude, canonical, program, save

def primary(word,tag='p1'):
    # Unit-weight antisymmetric Gamma[q,mu,tag] on the reversed right word.
    assert word.count('J')==2
    def trace(vec,ax):
        return 'g_(1,'+','.join(word).replace('J',vec,1).replace('J',ax)+')'
    return '('+trace('mu','q,mu,'+tag)+'-'+trace('q',tag)+'+q.'+tag+'*'+trace('mu','mu')+'-'+trace(tag,'q')+')'

def groups(colors,mode):
    exchange=mode=="exchange"
    tags=(1,-1,1,-1) if exchange else (1,-1)
    names=CHANNELS[mode]
    sectors=defaultdict(list)
    maps=[]
    for left,right in product(amplitude(*'1234','l'),amplitude(*('3214' if exchange else '1234'),'r')):
        il,a,p,s,dl,cl,fl=left
        ir,b,r,t,dr,cr,fr=right
        first=('1',)+p+('2',)+r[::-1]
        sea=('3',)+s+('4',)+t[::-1]
        weight='+'.join('('+colors[c][a][b]+')*c'+c for c in names if colors[c][a][b]!='0')
        for tag,charge in zip(LEGS,tags):
            ds,order=canonical(tag,tuple(sorted(dl+dr)))
            key='x1,'+','.join('s'+d for d in ds)
            maps.append([il,ir,tag,cl*cr,a,b,''.join(order),key,charge])
            if not weight:continue
            perm=dict(zip(LEGS,order))
            assert perm[tag]=='1'
            def rename(v):
                return 'p'+''.join(sorted(perm[x] for x in v)) if v.isdigit() else v
            if exchange:
                factors=[primary(tuple(map(rename,first+sea)))]
            else:
                factors=[primary(tuple(map(rename,first))),'g_(2,'+','.join(map(rename,sea))+')']
            factors.extend(rename(f)+'(a)' for f in (fl,fr) if f)
            # program includes the -g gluon sum and -2 for exchange. The extra - is bar(Gamma3).
            # 1/(q.p_i) / [4(d-2)] = 1/[2 x_i (d-2)].
            sectors[key].append(f'{-cl*cr*charge:+d}/2*('+weight+')*'+'*'.join(factors))
    assert len(maps)==22**2*len(tags)
    return sectors,maps

def run(out,mode):
    assert sha256((out/'color.json').read_bytes()).hexdigest()=='fa2d380536f743d12d559e33ee6950125d5c640015e0932708dfadbf45b94715'
    if any((out/f).exists() for f in (mode+'.out','born.out')):
        raise ValueError('FORM needs a fresh output directory')
    (out/'form.set').write_text('ScratchSize 80M\nLargeSize 170M\nSmallSize 18M\nSmallExtension 32M\nSortIOSize 1M\nWorkspace 10M\n')
    table,maps=groups(json.loads((out/'color.json').read_bytes()),mode)
    save(out,mode+'.maps',maps)
    lines=[]
    for line in program(mode,table):
        if line=='I a,l,r;':
            line='V q; I a,l,r,mu;'
            born=('p1','J','p2','J')
            lines.extend([line,'L Born=-2*'+primary(born)+'+2*'+primary(born,'p2')+';'])
            continue
        if line.startswith('id p2345 ='):
            lines.extend(['Skip Born;','id q=p1+p2+p3+p4+p5;','.sort',
                          'Skip;','NSkip Born;','id q=p1+p2;','.sort'])
        lines.append(line)
    lines.insert(lines.index('.end'),'#write <born.out> "%E", Born')
    (out/(mode+'.frm')).write_text('\n'.join(lines)+'\n')
    subprocess.run([FORM,'-q',mode+'.frm'],cwd=out,check=True)
    assert ''.join((out/'born.out').read_text().split())=='-8*s12^2+4*d*s12^2'
    text=re.sub(r'[\s\\]+','',(out/(mode+'.out')).read_text())
    rows=text.split(';')
    assert len(rows)==len(table)+1 and not rows[-1]
    data={c:{} for c in CHANNELS[mode]}
    for i,(key,row) in enumerate(zip(table,rows)):
        index,poly=row.split('=')
        assert int(index)==i
        split=defaultdict(list)
        if poly!='0':
            for term in re.findall(r'[+-]?[^+-]+',poly):
                name,=re.findall(r'c([A-Za-z]+)',term)
                val=re.sub(r'\*c'+name+r'\b','',term)
                assert re.fullmatch(r'(?:s(?:'+'|'.join(PAIRS)+r')|[d0-9*/^+\-])+',val),term
                split[name].append(val)
        for name,v in split.items():data[name][key]=''.join(v).lstrip('+')
    expected={'direct':dict(FFf=26,FAf=37),'exchange':dict(FFF=177,FFA=197,FAA=143)}
    assert {k:len(t) for k,t in data.items()}==expected[mode]
    for name,terms in data.items():
        save(out,name,terms)
        print(name,len(terms),flush=True)

if __name__=='__main__':
    assert __debug__
    out=Path(sys.argv[1]).resolve()
    out.mkdir(parents=True,exist_ok=True)
    if not (out/'color.json').is_file():
        subprocess.run([os.environ.get('WOLFRAM_KERNEL',Path.home()/'programs/WolframEngine/15.0/Executables/WolframKernel'),
                        '-noprompt','-script',src/'rrr_pairs/color.wls'],cwd=out,check=True)
    run(out,sys.argv[2] if len(sys.argv)>2 else 'direct')
