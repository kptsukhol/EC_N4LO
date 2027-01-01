"""Abelian six-body q qbar + 4g detector numerator in generic d, q²=1."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, permutations, product
from pathlib import Path
import argparse, json, re, subprocess, sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'n4lo_x31'))
from rrr.source import FORM, line

LEGS='123456'
PAIRS=[''.join(p) for p in combinations(LEGS,2)]
MOMENTA=[''.join(p) for n in range(1,6) for p in combinations(LEGS,n)]
PILOT='x1,s123,s124,s23,s24,s35,s356,s45,s456'
GLUONS='abcd'

@cache
def images(tag):
    return [str.maketrans(LEGS,''.join(t)) for t in permutations(LEGS) if t[int(tag)-1]=='1']

@cache
def canonical(tag,den):
    ds,order=min((tuple(sorted(''.join(sorted(d.translate(p))) for d in den)),LEGS.translate(p))
                 for p in images(tag))
    return 'x1,'+','.join('s'+d for d in ds), order

def groups():
    # S4 gluon relabelings let us fix their left order, canceling 1/4!.
    graphs={''.join(order):line('1','2',order,dict(zip(GLUONS,'3456')))
            for order in permutations('J'+GLUONS)}
    left=[l for l in graphs if l.replace('J','')==GLUONS]
    grouped=defaultdict(Counter)
    maps=[]
    for l,r in product(left,graphs):
        wl,dl,sl=graphs[l]
        wr,dr,sr=graphs[r]
        word=('1',)+wl+('2',)+wr[::-1]
        den=tuple(sorted(dl+dr))
        assert len(word)==20 and len(den)==8
        for tag in LEGS:
            key,order=canonical(tag,den)
            mapping=str.maketrans(LEGS+GLUONS,order+'abch')
            def rename(v):
                if v=='J':return 'p1'
                t=v.translate(mapping)
                return 'p'+''.join(sorted(t)) if t.isdigit() else t
            grouped[key][tuple(map(rename,word))]+=sl*sr
            maps.append([l,r,tag,sl*sr,order,key])
    assert len(maps)==3600 and len(graphs)==120
    return grouped,maps

def compact(terms):
    # In the cyclic even trace reversal has positive sign. Normalize dummy
    # names in order of appearance, preserving their pairings.
    def normalize(word):
        names=iter('abch')
        lookup={}
        out=[]
        for v in word:
            if len(v)==1:
                if v not in lookup:lookup[v]=next(names)
                v=lookup[v]
            out.append(v)
        return tuple(out)
    counts=Counter()
    for word,n in terms.items():
        assert len(word)==20 and 'p1' in word
        if any(x==y=='p1' for x,y in zip(word,word[1:]+word[:1])):
            continue  # slash(p1)^2 = 0
        rep=min(normalize(w[i:]+w[:i]) for w in (word,word[::-1])
                for i,v in enumerate(w) if v=='p1')
        counts[rep]+=n
    return {k:v for k,v in counts.items() if v}

def program(traces):
    yield 'Off Statistics;'
    yield 'S d,'+','.join('s'+p for p in PAIRS)+';'
    yield 'Dimension d;'
    yield 'V '+','.join('p'+p for p in MOMENTA)+';'
    yield 'I a,b,c,h;'
    for i,terms in enumerate(traces.values()):
        yield f'L F{i} = 0'
        for word, coeff in terms.items():
            yield f'{coeff:+d}*g_(1,'+','.join(word)+')'
        yield ';'
    yield 'tracen,1;'
    yield '.sort'
    for n in (5,4,3,2):
        for m in MOMENTA:
            if len(m)==n: yield 'id p'+m+' = p'+m[:-1]+'+p'+m[-1]+';'
        for i in LEGS:yield f'id p{i}.p{i}=0;'
        yield '.sort'
    for i,j in PAIRS:yield f'id p{i}.p{j}=s{i}{j}/2;'
    yield '.sort'
    yield 'Format 255;'
    for i in range(len(traces)):yield f'#write <trace.out> "{i}=%E;", F{i}'
    yield '.end'

def run(work,traces):
    work.mkdir(parents=True)
    (work/'trace.frm').write_text('\n'.join(program(traces))+'\n')
    subprocess.run([FORM,'-q','trace.frm'],cwd=work,check=True)
    rows=re.sub(r'[\s\\]+','',(work/'trace.out').read_text()).split(';')
    assert rows.pop()=='' and len(rows)==len(traces)
    vals={}
    for i,(k,row) in enumerate(zip(traces,rows,strict=True)):
        index,poly=row.split('=')
        assert index==str(i) and re.fullmatch(r'(?:s(?:'+'|'.join(PAIRS)+r')|[d0-9*/^+\-])+',poly)
        vals[k]=poly
    return vals

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('work',type=Path)
    parser.add_argument('--batch',type=int,nargs=2,metavar=('START','STOP'),
                        help='zero-based sorted denominator keys, exclusive STOP')
    args=parser.parse_args()
    work=args.work.resolve()
    grouped,maps=groups()
    compressed={k:compact(terms) for k,terms in grouped.items()}
    assert len(grouped)==877 and sum(bool(v) for v in compressed.values())==765
    assert sum(map(len,compressed.values()))==883
    if args.batch:
        i,j=args.batch
        assert 0<=i<j<=len(grouped)
        keys=sorted(grouped)[i:j]
        name=f'group-{i:03d}-{j:03d}'
    else:
        keys=[PILOT]
        name='pilot'
    selection={k:compressed[k] for k in keys}
    vals=run(work/name,selection)
    selected=[m for m in maps if m[-1] in selection]
    assert set(vals)=={m[-1] for m in selected}
    for suffix,obj in [('.maps.json',selected),('.json',vals)]:
        with (work/(name+suffix)).open('x') as out:
            out.write(json.dumps(obj)+'\n')
    print(name,len(keys),len(selected),sum(x!='0' for x in vals.values()),'nonzero')

if __name__=='__main__':
    assert __debug__
    main()
