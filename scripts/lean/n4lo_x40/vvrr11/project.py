"""Exact FORM traces and denominator groups for the Abelian VV*RR cut."""
from pathlib import Path
import gzip, json, subprocess, sys, re, time
from source import groups, here, form
sys.path.insert(0,str(here.parent/'six'/'trace'))
from generate import generate


def dump(path,data):
    with path.open('xb') as f, gzip.GzipFile(filename='',mode='wb',fileobj=f,compresslevel=3,mtime=0) as g:
        g.write((json.dumps(data,separators=(',',':'))+'\n').encode())


def project(w,ch):
    start=time.monotonic()
    dest=w/ch
    dest.mkdir()
    grouped,rows=groups(ch)
    assert len(rows)==(9216 if ch=='G' else 1024)
    assert len(set(row[0] for row in rows))==len(rows)
    idx={ds:i for i,ds in enumerate(grouped)}
    routing=[dict(id=id_,matrix=mat,group=idx[ds],twice=twice,nilpotent=zero)
             for id_,mat,ds,twice,zero in rows]
    dump(dest/'routing.json.gz',routing)
    pats={}
    with (dest/'source').open('w') as f:
        for ds,g in grouped.items():
            print(idx[ds],len(g),file=f)
            for word,c in g.items():
                vectors=[v for v in word if not isinstance(v,str)]
                assert len(vectors)==12
                it=iter('t'+str(i) for i in range(12))
                pat=tuple(x if isinstance(x,str) else next(it) for x in word)
                print(pats.setdefault(pat,len(pats)),c,*(i for v in vectors for i in v),file=f)
    with (dest/'trace.frm').open('w') as f:
        generate(f,pats)
    print(ch,len(rows),'tagged pairs',len(grouped),'groups',len(pats),'patterns',flush=True)
    subprocess.run([form,'-q','trace.frm'],cwd=dest,check=True)
    print(ch,'FORM',time.monotonic()-start,flush=True)
    n=0
    with subprocess.Popen([w/'contract'],cwd=dest,stdout=subprocess.PIPE) as proc:
        with (dest/'projected.json.gz').open('xb') as f, gzip.GzipFile(filename='',mode='wb',fileobj=f,compresslevel=3,mtime=0) as g:
            g.write(b'[')
            for ds,j in idx.items():
                k,p=proc.stdout.readline().rstrip().split()
                assert int(k)==j and re.fullmatch(rb'[stwmuvd0-9/*^+\-]+',p)
                if j: g.write(b',')
                g.write(json.dumps(dict(den=ds,num=p.decode(),tag=1),separators=(',',':')).encode())
                n+=int(p!=b'0')
            assert not proc.stdout.read(1) and proc.wait()==0
            g.write(b']\n')
    print(ch,n,'nonzero groups',time.monotonic()-start,flush=True)


if __name__=='__main__':
    assert __debug__
    w=Path(sys.argv[1]).resolve()
    w.mkdir(exist_ok=True,parents=True)
    if sys.argv[2]=='build':
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-Wall','-Wextra','-Wno-return-type',
                        '-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',
                        here/'contract.cpp','-o',w/'contract'],check=True)
    else:
        assert sys.argv[2] in ('G','E')
        project(w,sys.argv[2])
