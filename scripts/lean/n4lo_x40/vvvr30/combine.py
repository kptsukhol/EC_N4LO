"""Re-evaluate all closed graphs and test the complete Ward projection if available."""
import gzip
from evaluate import *
from triangle import phase


def combine(files):
    wd=RESULTS/'n4lo_x40/vvvr30'
    input1=json.loads((wd/'reducible.json').read_text())
    input2=json.loads((wd/'triangle.json').read_text())
    vp=json.loads(gzip.decompress((wd/'vertex.json.gz').read_bytes()))
    labels={f'v{i}':(w,vp[w]) for i,w in enumerate(sorted(vp))}
    total={}
    def add(data):
        for j,x0 in data.items():
            k=int(j)
            total[k]=total.get(k,s.S.Zero)+s.sympify(x0)
    add(input1['sum'])
    add(input2['sum'])
    completed=set(sum(input1['words'].values(),[])+sum((input2[k]['words'] for k in ('02','11','20')),[]))
    # Reassemble the gluon-tag part only. Its sum vanishes for the whole vertex.
    ward=s.Integer(0)
    prop=json.loads((RESULTS/'n4lo_cf4/propagator/dressing.json').read_text())
    a,b=1-e,1-4*e
    g0=[(1+e,1),(1-e,2),(2-2*e,-1)]
    base=[(a,1),(b,1),(2*a+b,-1)]
    factor=s.series(8*(1-27*z2*e**2)/(a+b-1),e,0,4).removeO()
    ward+=factor*normalized_gammas(3*g0+base,4,3)*polynomial(prop['irreducible']['3']['series'])
    line=[1]+[polynomial(prop['series'][str(n)]) for n in (1,2)]
    tri=[phase(i,2-i,True) for i in range(3)]
    ward+=sum(line[i]*line[2-i]*tri[i] for i in range(3))
    # Independent telescoping test for insertions of G into ABBCCA.
    # The v(0,2) triangle and the dressed self-energy share a scalar
    # integral, and their beta factors have ratio -(1-3e)/(1-e).
    subset=line[1]**2*(tri[1]+tri[2]+2*e/(1-e)*tri[0])
    inserted={'ABBCGCAJ','ABGBCCAJ'}
    for f in files:
        data=json.loads(Path(f).read_text())
        ids={}
        for name,m in data['maps'].items():
            matches=lookup(name,labels)
            assert len(matches)==1 and matches[m['row']]==dict(matrix=m['matrix'],indices=m['indices'])
            ids[name]=m['row']
        for word,row in data['words'].items():
            if 'bare' not in row:
                continue
            assert labels[row['family']][0]==word
            assert word not in completed
            local={k:ids[k] for k in row['alpha']}
            expected=evaluate_graph(row,local)
            assert expected['needed']==row['needed']
            assert expected['bare']=={int(j):x0 for j,x0 in row['bare'].items()}
            add(row['bare'])
            if word=='ABGCCBAJ':
                assert {int(j):x0 for j,x0 in row['bare'].items()}==evaluate()['sum']
            completed.update([word,norm_words(word[::-1])])
            glu=dict(row,alpha={k:'0' for k in row['alpha']})
            value=sum(e**j*s.sympify(x0) for j,x0 in evaluate_graph(glu,local)['bare'].items())
            ward+=value
            if word in inserted:
                subset+=value
    if inserted<=completed:
        test=s.series(subset,e,0,1).removeO().expand()
        assert test==0,test
    pending=sorted(set(vp)-completed)
    if not pending:
        assert len(completed)==148
        test=s.series(ward,e,0,1).removeO().expand()
        assert test==0,test
    return dict(cut='VVVR30 CF^4',orderings=len(completed),
                bare={j:str(total[j].expand()) for j in sorted(total) if total[j].expand()},
                pending_before_charge_doubling=pending,
                ward_checked=not pending)


if __name__=='__main__':
    print(json.dumps(combine(sys.argv[1:]),indent=2))
