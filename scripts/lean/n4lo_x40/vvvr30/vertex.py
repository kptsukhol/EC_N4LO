"""Signed three-loop form factor targets at (p1+p3)^2=1, terminal current."""
from source import *
import gzip, json, subprocess, sys, tempfile
import sympy as s

ONE=(1,0,1,0,0,0)
AXES=[(i,j) for j in (3,4,5) for i in range(j+1) if i!=1]
X=s.symbols('u1:13')


def inv(v):
    assert v[1]==0
    return [v[i]*v[j] for i,j in AXES]


def basis(word):
    props=[v for v in route(word) if v!=ONE]+list(LOOPS)
    assert route(word)[-1]==ONE
    unique=list(dict.fromkeys(props))
    assert s.Matrix([inv(v) for v in unique]).rank()==len(unique)
    basis=unique.copy()
    for i,j in AXES:
        v=tuple(int(h==i or h==j) for h in range(6))
        if s.Matrix([inv(w) for w in basis+[v]]).rank()>len(basis):
            basis.append(v)
    assert len(basis)==12
    matrix=s.Matrix([inv(v) for v in basis])
    linear=matrix.inv()*s.Matrix([u-v[0]*v[2] for u,v in zip(X,basis)])
    assert abs(matrix.det())==1
    return basis,[props.count(v) for v in basis],linear


def proj(word):
    seq=','.join(f'{G[c]},t{i}' for i,c in enumerate(word[:-1],1))
    T=f'g_(1,p1,{seq},mu)-2*g_(1,p1,{seq.replace("mu","p1")},p3)'
    W=f'g_(1,p1,{seq.replace("mu","p3")},p3)'
    lines=['Off Statistics;', 'Dimension d;', 'Indices mu,nu,rho,sigma;',
           'Symbols d,u1,...,u12;', 'Vectors '+','.join(P)+',t1,...,t7;',
           'L T='+T+';','L W='+W+';','tracen,1;','.sort']
    lines[1:4]=[lines[3],lines[1],lines[2]]
    pr,powers,linear=basis(word)
    rules=['id p1.p1=0; id p3.p3=0; id p1.p3=1/2;']
    for (i,j),x in zip(AXES,linear):
        rules.append(f'id {P[i]}.{P[j]}=({x})'+('/2;' if i!=j else ';'))
    for i,p in reversed(list(enumerate(route(word),1))):
        lines.extend([f'id t{i}={vector(p)};',*rules,'.sort'])
    lines.extend(['Format 255;','#write <T> "%E",T','#write <W> "%E",W','.end'])
    return '\n'.join(lines+['']),pr,powers


def indices(text,powers):
    assert re.fullmatch(r'(?:[0-9d+*^\-/]|u[0-9]+)+',text)
    if text=='0':
        return {}
    result={}
    for term in re.findall('[+-]?[^+-]+',text):
        nu=powers.copy()
        coeff=[]
        for factor in term.lstrip('+-').split('*'):
            var,_,n=factor.partition('^')
            if var.startswith('u'):
                nu[int(var[1:])-1]-=int(n or 1)
            else:
                coeff.append(factor)
        k=','.join(map(str,nu))
        result[k]=result.get(k,'')+('-' if term.startswith('-') else '+')+('*'.join(coeff) or '1')
    return result


def compute(word,wd):
    dest=wd/f'{word}.json.gz'
    if not dest.exists():
        deck,pr,powers=proj(word)
        with tempfile.TemporaryDirectory(dir=wd) as tmp:
            path=Path(tmp)
            (path/'trace.frm').write_text(deck)
            subprocess.run([FORM,'-q','trace.frm'],cwd=tmp,check=True,timeout=90)
            data=dict(den=pr,base=powers)
            for k in ['T','W']:
                text=re.sub(r'[\s\\]+','',(path/k).read_text())
                data[k]=indices(text,powers)
            p=path/'all.gz'
            p.write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))
            p.replace(dest)
    return json.loads(gzip.decompress(dest.read_bytes()))


def run(wd):
    wd.mkdir(exist_ok=True)
    keep=[w for w in words() if w[-1]=='J' and not set(route(w)).intersection(EXTERNAL)]
    assert len(keep)==74
    for w in keep:
        data=compute(w,wd)
        print(w,len(data['T']),len(data['W']),flush=True)


if __name__=='__main__':
    run(Path(sys.argv[1]))
