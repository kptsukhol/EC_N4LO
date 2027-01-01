"""Generate exact combined signed detector sources from the mapped q qbar trees."""
from pathlib import Path
import gzip, hashlib, json, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from gluon.source import FORM, PILOT, PAIRS, compact, groups as gluon
from exchange.source import groups as exchange

def get():
    merged,maps=gluon()
    hashes=[]
    def bind(data):
        hashes.append(hashlib.sha256(json.dumps(data,separators=(',',':')).encode()).hexdigest())
    bind(maps)
    for n,positions in [(2,[1]),(3,[0,1,2])]:
        edges,records=exchange(n,'123456',positions)
        bind(records)
        for k,row in edges.items():
            if n==2:merged[k].subtract(row)
            else:merged[k].update(row)
    g={k:compact(v) for k,v in sorted(merged.items())}
    assert len(g)==3956 and sum(map(bool,g.values()))==3115 and sum(map(len,g.values()))==6054
    return g,hashes

def generate(f,grouped):
    print('Off Statistics;\nFormat 255;\nSymbols a,b,c,h,d,x,y1,y2,y3,y4,y5,'+','.join('t'+str(i) for i in range(12))+';\nCFunctions T,A;\nDimension d;\nVectors '+','.join('v'+str(i) for i in range(12))+';',file=f)
    print('L P=g_(1,'+','.join('v'+str(i) for i in range(12))+');\ntracen,1;\n.sort\n#write <wick> "%E;",P\nDrop P;',file=f)
    for i,word in enumerate(grouped):
        print(f'L F{i}=T('+','.join(word)+');',file=f)
    print('#do k=1,4',file=f)
    for n in range(6):
        wild=''.join(f'y{i+1}?,' for i in range(n))
        values=wild.replace('?','')
        print('id T(?l,x?{a,b,c,h},'+wild+'x?,?r)=A(?r,?l,0'+(','+values[:-1] if n else '')+');',file=f)
    print('''id T(?l,x?{a,b,c,h},?m,x?,?r)=A(?r,?l,0,?m);
repeat;
id A(?b,0,x?,?m)=2*T(?b,?m,x)-A(?b,x,0,?m);
endrepeat;
id A(?b,0)=d*T(?b);
.sort
#enddo''', file=f)
    for i in range(len(grouped)):
        print(f'#write <orders> "%E;",F{i}',file=f)
    print('.end',file=f)

def streams(g,pats):
    for key,terms in g.items():
        yield key+' '+str(len(terms))
        for word,n in terms.items():
            masks=[str(sum(1<<(int(k)-1)for k in x[1:]))for x in word if x.startswith('p')]
            assert len(masks)==12
            it=iter('t'+str(i) for i in range(12))
            pattern=tuple(next(it) if x.startswith('p') else x for x in word)
            yield ' '.join([str(pats.setdefault(pattern,len(pats))),str(n),*masks])


def prepare(w,g):
    pats={}
    with (w/'source').open('w') as f:
        for line in streams(g,pats):
            print(line,file=f)
    print(f'{w.name} patterns {len(pats)}',flush=True)
    with (w/'trace.frm').open('w') as f: generate(f,pats)
    subprocess.run([FORM,'-q','trace.frm'],cwd=w,check=True)

def run(w,i,g):
    start=time.monotonic()
    tag=f'part{i}'
    route=w/tag
    route.mkdir()
    prepare(route,g)
    middle=time.monotonic()
    print(tag,'FORM',middle-start,flush=True)
    count=raw=nonzero=0
    out=w/(tag+'.json.gz')
    temp=out.with_suffix('.tmp')
    with temp.open('xb') as f, gzip.GzipFile(filename='',mode='wb',fileobj=f,compresslevel=2,mtime=0) as dest:
        with subprocess.Popen([w/'contract'],cwd=route,stdout=subprocess.PIPE) as proc:
            dest.write(b'{')
            for expected in g:
                line=proc.stdout.readline()
                key,poly=line.rstrip(b'\n').split(b' ')
                assert key.decode()==expected and poly and re.fullmatch(b'[s0-9d/*+^\\-]+',poly)
                if count:dest.write(b',')
                dest.write(b'"'+key+b'":"'+poly+b'"')
                raw+=len(line)
                count+=1
                nonzero+=int(poly!=b'0')
            assert not proc.stdout.read(1) and proc.wait()==0
            dest.write(b'}\n')
    temp.rename(out)
    rec=dict(groups=count,nonzero=nonzero,words=sum(map(len,g.values())),sha256=hashlib.sha256(out.read_bytes()).hexdigest(),
             bytes=out.stat().st_size,raw=raw,seconds=round(time.monotonic()-start,2))
    print(tag,rec,flush=True)
    return rec

def main():
    w=Path(sys.argv[1]).resolve()
    w.mkdir()
    mode=sys.argv[2]
    assert mode in ('pilot','full')
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-Wall','-Wextra',
                    '-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',here/'contract.cpp','-o',w/'contract'],check=True)
    g,h=get()
    if mode=='pilot':
        g={k:v for k,v in g.items() if k==PILOT or len(set(k.split(',')))<=6}
    n=4 if mode=='full' else 1
    with ThreadPoolExecutor(n) as pool:
        jobs=[pool.submit(run,w,i,dict(list(g.items())[i::n])) for i in range(n)]
        rec=[j.result() for j in jobs]
    (w/'report.json').write_text(json.dumps(dict(mode=mode,parts=rec,map_hashes=h),indent=2)+'\n')

if __name__=='__main__':
    assert __debug__
    main()
