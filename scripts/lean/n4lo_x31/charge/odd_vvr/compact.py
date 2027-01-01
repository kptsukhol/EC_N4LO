"""Reduce the VA rows over Q(d,y,z) before the existing basis conversion."""
import os,re,json
from collections import defaultdict
from pathlib import Path
from flint import fmpq_mpoly as P, fmpq_mpoly_ctx

ctx=fmpq_mpoly_ctx.get(['d','y','z'])
one=P(1,ctx)
zero=P(0,ctx)
def poly(s):
    return P(s.replace('u','(1-y-z)').replace('v','y').replace('w','z'),ctx)

def combine(pairs):
    top,bot=zero,one
    for p,q in pairs:
        if not p:continue
        g=bot.gcd(q)
        top=top*(q/g)+p*(bot/g)
        bot=bot*(q/g)
    # FLINT returns a monic gcd over Q. Cancel the common scalar as well.
    g=top.gcd(bot)*bot.leading_coefficient()
    return top/g,bot/g

def collect(rows,colors):
    sums={c:defaultdict(dict) for c in colors}
    for row in rows:
        assert 'W:' not in row['id']
        for target,text in row['num'].items():
            value=poly(text)
            for c,n in row['colors'].items():
                if n and c in sums:
                    acc=sums[c][target]
                    den=row['den']
                    acc[den]=acc.get(den,zero)+value*n/8
    for c in colors:
        out={}
        for key,part in sums[c].items():
            a,b=combine((p,poly(q)) for q,p in part.items())
            if a:out[key]=str(a),str(b)
        assert out
        path=Path(c)
        path.mkdir(exist_ok=True)
        (path/'input.json').write_text(json.dumps(out))
        print(c,len(out),'nonzero integrals',flush=True)

def read_tables(dirs):
    rules={}
    for folder in dirs:
        for path in sorted(Path(folder).glob('results/*/kira_*.m')):
            for line in path.read_text().splitlines():
                s=line.strip()
                if s in ('{','}',',',''):continue
                if s.endswith('->'):
                    key=s[:-2].strip()
                    terms=[]
                    rules.setdefault(key,terms)
                elif s!='+ 0':
                    m=re.fullmatch(r'\+ ([a-z]{2}\[[0-9,-]+\])(?:\*(.*))?',s)
                    assert m,line[:100]
                    f=m[2] or '1'
                    if '/' in f:
                        assert f.startswith('(') and f.endswith(')')
                        a,b=map(poly,f[1:-1].split('/'))
                    else:a,b=poly(f),one
                    terms.append((m[1],a,b))
    return rules

def project(colors,base,dirs):
    masters=sorted({line.split()[0] for f in (base/'fixed/results').glob('*/masters.final')
                    for line in f.read_text().splitlines() if line.strip()})
    assert len(masters)==55
    rules=read_tables(dirs)
    for c in colors:
        dest=Path(c)
        terms={k:tuple(map(poly,value)) for k,value in json.loads((dest/'input.json').read_bytes()).items()}
        for _ in range(10):
            if terms.keys()<=set(masters):break
            sums=defaultdict(list)
            for k,(a,b) in terms.items():
                if k in masters:
                    sums[k].append((a,b))
                else:
                    for sub,p,q in rules[k]:
                        sums[sub].append((p*a,q*b))
            terms={k:combine(v) for k,v in sums.items()}
            terms={k:v for k,v in terms.items() if v[0]}
            print(c,len(terms),'survivors',flush=True)
        assert terms and terms.keys()<=set(masters),terms.keys()-set(masters)
        out=[]
        for k in masters:
            a,b=terms.get(k,(zero,one))
            out.append(f'{k}->({a})/({b})')
        (dest/'kira.wl').write_text('<|'+',\n'.join(out)+'|>\n')

if __name__=='__main__':
    import sys
    assert __debug__
    os.chdir(os.environ['X31VVR'])
    colors=os.environ['COLORS'].split()
    if sys.argv[1]=='collect':
        collect(json.loads((Path(os.environ['SRC'])/'fixed.json').read_bytes()),colors)
    else:
        assert sys.argv[1]=='project'
        base=Path(os.environ['BASE'])
        project(colors,base,[base/s for s in ('fixed','close1','basis')]+os.environ['TABLES'].split())
