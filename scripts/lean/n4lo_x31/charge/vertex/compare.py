"""Compare V against the published form factor, check D through ε^0 and resolve h from direct D."""
from integrate import *
from gamma_series import Gargs


def parse(expr):
    assert re.fullmatch(r'(?:[0-9*e+() ^/\-]|Zeta\[[0-9]\]|Pi|hFFf|hFAf)+',expr)
    expr=expr.replace('Pi','pi').replace('^','**')
    return normalize(s.sympify(re.sub(r'Zeta\[(\d)\]',r'z\1',expr)))


def polynomial(row):
    return sum(e**int(k)*s.sympify(v) for k,v in row['coeff'].items())


def serial_check(rows):
    # Integrate the two bubbles first, then a triangle carrying k^(-2−4ε).
    d=4-2*e
    bg=(3*d-2)/(2*(d-1))
    bf=-2*(d-2)/(d-1)
    tri=lambda a:[(a+e,1),(1-e-a,2),(2-2*e-a,-1)]
    coeff=[(1+e,2),(1-e,4),(2-2*e,-2)]
    for key,num in [('V',[-2,d-8,-2]),('D',[-2,(d*d-14*d+32)/(d-2),2*(d-6)*(d-3)/(d-2)])]:
        val=sum(normalized_gammas(coeff+tri(1+2*e-j),3,3)*n for j,n in enumerate(num))
        direct=normalize(s.series(2*bf*bg*val/e**2,e,0,2).removeO())
        delta=(direct-polynomial(rows['FAf_'+key])).expand()
        assert delta==0,delta


def check(data,ref):
    result={}
    for c in ['FFf','FAf']:
        v=polynomial(data[c+'_V'])
        det=polynomial(data[c+'_D'])
        vec_ref=parse(ref['V3_spacelike'][c])
        h=s.Symbol('h'+c)
        det_ref=parse(ref['D3_spacelike'][c])
        assert det_ref.coeff(h)==-e/3
        delta=(v-vec_ref).expand()
        if delta:
            print(c,'V discrepancy',delta,file=sys.stderr)
            continue
        hard=s.cancel(3*(det_ref.subs(h,0)-det)/e)
        assert not hard.has(e) and not (det_ref.subs(h,hard)-det).expand(),(c,hard)
        bare=parse(ref['B_bare'][c]).subs(h,hard).expand()
        # Independently continue from the Euclidean form factors.
        lo=min(int(i) for k in ('D','V') for i in data[c+'_'+k]['coeff'])
        cos=normalize(s.series(s.cos(3*s.pi*e),e,0,2-lo).removeO())
        total=((v+det)*cos+parse(ref['B12_bare'][c])).expand()
        residual=(total-bare).expand()
        assert all(residual.coeff(e,i)==0 for i in range(lo,2))
        result[c]=dict(h=str(hard),VVV={j:str(bare.coeff(e,j)) for j in range(lo,2)})
    assert len(result)==2
    return result


if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='serial':
        serial_check(json.loads(Path(sys.argv[2]).read_text())['totals'])
        print('two bubbles and triangle matched')
    else:
        print(json.dumps(check(json.loads(Path(sys.argv[1]).read_text())['totals'],json.loads(Path(sys.argv[2]).read_text())['columns']),indent=1))
