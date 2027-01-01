"""Forward substitution with Z and a division-free stress-tensor projection."""
import json
from hashlib import sha256
from pathlib import Path
import sys

from sympy import Symbol, expand, sympify, series, Rational, zeta


def check(data,mixing):
    ep=Symbol('ep')
    d=4-2*ep
    lab=Symbol('lab')
    m=json.loads(Path(mixing).read_text())
    A,B=([sympify(v) for v in m[k]] for k in ['A','B'])
    Z=[[sympify(x).subs(Symbol('eps'),ep) for x in row[0]] for row in m['Z']]
    raw=json.loads((data/'raw.json').read_text())
    stored=json.loads((data/'coefficient.json').read_text())
    last=len(raw)//2
    z={j:Symbol(f'z{j}') for j in range(2,8)}
    def tidy(p):
        return expand(expand(p).subs({z[4]:Rational(2,5)*z[2]**2,z[6]:Rational(8,35)*z[2]**3}))
    def cut(p,h):
        p=tidy(p)
        return sum(t for t in p.as_ordered_terms() if t.as_powers_dict()[ep]<=h)
    # Expand each rational normalization before multiplying by its Laurent row.
    L=([0,0],)
    F=([1,0],)
    for n in range(1,last+1):
        tl=[]; tf=[]
        for tag,b in [('q',Rational(1,8)),('g',-1/(4*(d-2)))]:
            expr=expand(sympify(raw[str(n)+tag]))
            def norm(w):
                return series(b*w,ep,0,5).removeO()
            tl.append(cut(norm(1/(d**2-1))*expr.coeff(lab,0),4-n))
            if n<=3:
                tf.append(cut(norm(1/((d-1)*(d-2)))*expr.coeff(lab)
                            +norm(1/((d+1)*(d-2)))*expr.coeff(lab,0),3-n))
        for arr,bare,depth,name in ((L,tl,4,'CL'),(F,tf,3,'C2')):
            for j,t in enumerate(bare):
                q=cut(t-sum(arr[n-h][0]*Z[h][j] for h in range(1,min(3,n)+1)),depth-n)
                assert q.is_polynomial(ep),(name,n,j,q)
                bare[j]=q
                assert not tidy(q.subs(ep,0)-sympify(stored[name][n][j])),(name,n,j)
        L+= (tl,)
        if tf:F+=(tf,)
    # Evaluate both Wilson rows on (B,-A) directly, without forming rho.
    def weight(arr):
        return [tidy(sum(B[h]*arr[n-h][0]-A[h]*arr[n-h][1]
                         for h in range(min(3,n)+1))).subs(ep,0) for n in range(len(arr))]
    l=weight(L)
    f=weight(F)
    x=[sympify(v) for v in stored['X']]
    assert len(x)==last+1 and x[0]==1
    for n in range(1,last+1):
        assert not tidy(9*l[n]+sum(x[i]*(4*f[n-i]-l[n-i]) for i in range(1,n+1))),n
    print(f'Forward substitution and unnormalized stress projection pass through order {last}.')
    return x


def compare_four(data,x,reference):
    from batch import jobs
    from weighted.restore import compare
    assert len(x)==5
    families=json.loads((data/'families.json').read_bytes())
    raw=json.loads((data/'raw.json').read_bytes())
    assert set(families)==set(raw)=={f'{i}{k}' for i in range(1,5) for k in 'qg'}
    for key,block in families.items():
        table=jobs(key)
        assert set(block)==set(table)
        for name,rows in table.items():
            assert block[name]['source']==sha256(json.dumps(rows).encode()).hexdigest()
            assert block[name]['ids']==[r[0] for r in rows]
        assert raw[key]=='+'.join('('+block[n]['raw']+')' for n in sorted(block))
    for family,ans in json.loads((data/'weighted/checked.json').read_bytes()).items():
        key,name=family.split('/')
        saved=families[key][name]
        assert (ans['source'],ans['ids'])==(saved['source'],saved['ids'])
        compare(ans['raw'],saved['raw'])
    value=x[4].subs({Symbol(f'z{i}'):zeta(i) for i in range(2,9)})
    ref=json.loads(reference.read_bytes())
    for name,v in [('rho4',value),('aE4',-value/2)]:
        delta=expand(v-sympify(ref[name]))
        print('DIS - JTJ',name,delta)
        assert delta==0


if __name__=='__main__':
    assert __debug__
    assert len(sys.argv) in (3,4)
    data=Path(sys.argv[1])
    x=check(data,sys.argv[2])
    if len(sys.argv)==4:
        compare_four(data,x,Path(sys.argv[3]))
