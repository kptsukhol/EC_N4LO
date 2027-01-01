"""Compare raw FORM rows against explicit d-dimensional Clifford matrices."""
from odd_vvr import *
import numpy as np
import fixed as f
sys.path.insert(0,str(home/'scripts/lean/nnlo_detector_moments'))
from numeric_source import gammas,slash,dot

def compare(rows,d):
    rng=np.random.default_rng(4017+d)
    vec=rng.normal(size=(3,d-1))
    ps=np.vstack([np.column_stack((np.linalg.norm(vec,axis=1),vec)),rng.normal(size=(2,d))])
    gs=np.array(gammas(d))
    n=len(gs[0])
    m=np.array([1]+[-1]*(d-1))
    def sl(v):return slash(v,gs)
    Q=sl(ps[:3].sum(axis=0))
    P,B=map(sl,ps[:2])
    labels='ABGJC'
    def field(h,arr):
        shape=[1]*5
        shape[labels.index(h)]=d
        return arr.reshape(tuple(shape)+arr.shape[1:])
    def axial(T):
        return (Q@gs@T+gs@T@Q+T@Q@gs-Q@T@gs-T@gs@Q-gs@Q@T)/6
    def matrix(seq,ax):
        M=np.eye(n)
        for x in seq:
            if isinstance(x,str):M=M@field(x,ax if x=='J' and ax is not None else gs)
            else:M=M@sl(np.array(x)@ps)
        return M
    def trace(M):return np.trace(M,axis1=-1,axis2=-2)*(4/n)
    metric={h:field(h,m) for h in labels}
    def vertex(v):
        i,j,t,a,b,c=v
        def part(h,s,u,X,Y):
            # Use an upper-index vertex and sum the metric signs once per index.
            mat=field(h,np.eye(d))
            ix=labels.index(s)
            return np.moveaxis(mat,5,ix).reshape(tuple(d if z in (h,s) else 1 for z in labels))*metric[h]*field(u,(np.array(X)-np.array(Y))@ps)
        return part(i,j,t,a,b)+part(j,t,i,b,c)+part(t,i,j,c,a)
    def tree(seq,ax):
        M=matrix(seq,ax)
        return gs[0]@M.conj().swapaxes(-1,-2)@gs[0]
    sp={a:dot(ps[i],ps[j])*(1 if i==j else 2) for a,(i,j) in zip(f.sp,f.pairs)}
    sp['d']=d
    def evaluate(s):
        assert re.fullmatch(r'(?:[0-9*^+\-/dxyz]|h12?|h2|[abc][12])+',s)
        terms=re.findall('[+-]?[^+-]+',s)
        return sum(eval(''.join(terms[i:i+48]).replace('^','**'),{'__builtins__':{}},sp) for i in range(0,len(terms),48))
    refs={}
    for key,colors,word,momenta,den,closed,*vertices in g.fermions():
        lines=g.prop(word,momenta)
        if set(lines).intersection(g.source.EXTERNAL):continue
        fac=trace(matrix(closed,None))
        for v in vertices:fac=fac*vertex(v)
        for z in labels[:4+len(vertices)]:fac=fac*metric[z]
        for t,tag,side in itertools.product(['GJ','JG'],[1,2],['VA','AV']):
            A=axial(P if tag==1 else B)
            left=matrix(chain(word,lines),A if side=='AV' else None)
            right=tree(chain(t,g.source.route(t)),A if side=='VA' else None)
            val=-np.sum(trace(P@left@B@right)*fac)*(1 if tag==1 else -1)
            refs[f'{key}:{t}:{tag}:{side}']=val
    assert set(refs)=={row['id'] for row in rows}
    err=max(abs(refs[row['id']]-evaluate(row['num']))/max(1,abs(refs[row['id']])) for row in rows)
    gap=max(abs(v-refs[key[:-2]+'AV'])/max(1,abs(v)) for key,v in refs.items() if key.endswith('VA'))
    print(d,err,gap,flush=True)
    assert err<3e-9 and ((d==4 and gap<1e-10) or (d==6 and gap>.01))
    return {'dimension':d,'rows':len(refs),'max_scaled_error':float(err),'max_VA_AV_gap':float(gap)}

if __name__=='__main__':
    work=Path(sys.argv[1])
    rows=json.loads((work/'odd.json').read_text())
    checks=[compare(rows,d) for d in (4,6)]
    (work/'matrix.json').write_text(json.dumps(checks,indent=1)+'\n')
