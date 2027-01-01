"""Check the collected one-scale numerators by direct FORM generic-d traces."""
from collections import defaultdict
from pathlib import Path
import json,lzma,subprocess,sys,tempfile
from project import sources,form,invariants,route

def compare(rows,polys,path):
    labels={}
    def token(v):
        if type(v)==str:return v
        return labels.setdefault(v,'v'+str(len(labels)))
    body=[]
    for i,terms in enumerate(rows):
        s=''.join(f'{n:+d}*g_(1,'+','.join(map(token,word))+')' for word,n in terms)
        body.append(f'L G{i}={s}-('+polys[i]+');')
    vec=['p1','p2','p3','p4','p5','l']
    code=['Off Statistics;','S d,'+','.join(invariants)+';','Dimension d;','I a,b,c,h;',
          'V '+','.join(vec+list(labels.values()))+';',*body,'tracen,1;','.sort']
    scalar=['id l.l=u;']
    for i in range(1,6):
        scalar+=[f'id p{i}.p{i}=0;',f'id l.p{i}=t{i}/2;']
        for j in range(i+1,6):scalar.append(f'id p{i}.p{j}=s{i}{j}/2;')
    for k in range(1,7):
        for v,s in labels.items():
            if sum(map(abs,v))!=k:continue
            rhs=''.join(f'{n:+d}*{p}' for n,p in zip(v,vec) if n)
            code.append(f'id {s}={rhs};')
        code+=scalar+['.sort']
    code+=[f'#write <diff> "%E;",G{i}'for i in range(len(rows))]
    (path/'control.frm').write_text('\n'.join(code+['.end','']))
    subprocess.run([form,'-q','control.frm'],cwd=path,check=True)
    assert (path/'diff').read_text().split()==['0;']*len(rows)

def main(w):
    rows=defaultdict(list)
    data=json.loads((w/'moments.json').read_text())
    maps=json.loads(lzma.open(w/'routing.json.xz').read())
    for row,r in zip(sources(),maps,strict=True):
        if str(r['group']) in data:
            ident,word,ds,n,_=route(row)
            assert ident==r['id']
            rows[str(r['group'])].append((word,n))
    assert rows.keys()==data.keys()
    for first in range(0,len(data),3):
        keys=list(data)[first:first+3]
        with tempfile.TemporaryDirectory(dir=w)as path:
            compare([rows[k]for k in keys],[data[k]['num']for k in keys],Path(path))
        print('FORM generic d',keys,flush=True)
    print('records',sum(map(len,rows.values())))

if __name__=='__main__':
    assert __debug__
    main(Path(sys.argv[1]).resolve())
