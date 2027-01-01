"""Reconstruct normalized coefficients of five-loop masters and log-Gamma products."""
from collections import Counter,defaultdict
from fractions import Fraction
from math import comb,gcd,lcm,prod
from pathlib import Path
import json
import os
import sys

from image import evaluate,fit as initial_fit,pade,sha,shift
from assemble import WORK,polynomial,convolve,fmt
from products import merge,taylor

DOTTED={m:WORK/'families'/f'int{m}.json' for m in (156,161)}


def normalize(item,used=None):
    rows=merge(item)
    if not any(m in DOTTED and not k for m,k,_ in rows):return rows
    assert 'summary' in item and all(not k for _,k,_ in rows)
    weights={m:w for m,_,w in rows}
    p,d,n=item['p'],item['d'],item['N']
    for label,path in DOTTED.items():
        if label not in weights:continue
        if used is not None:used[path.stem]=sha(path)
        relation=json.loads(path.read_bytes())
        assert relation['master']==label and relation['variable']=='d-4'
        dotted=weights.pop(label)
        for m,(a,b) in relation['rhs'].items():
            assert int(m) not in DOTTED
            v=taylor(polynomial(a)/polynomial(b),p,d,n)
            w=weights.setdefault(int(m),[0]*n)
            for i in range(n):
                w[i]=(w[i]+sum(v[j]*dotted[i-j] for j in range(i+1)))%p
    return [[m,[],w] for m,w in sorted(weights.items()) if any(w)]


def recover(a,q):
    # Euclidean convergents, allowing unequal numerator/denominator heights.
    # Require unused bits and check every rational function at an unused point.
    if not a:return Fraction(0)
    x,y=q,a
    u,v=0,1
    best=None
    while y:
        score=abs(y*v)
        if 2*score<q and (best is None or score<best[0]):
            best=score,Fraction(y,v)
        k=x//y
        x,y=y,x-k*y
        u,v=v,u-k*v
    if not best or best[0]*4>=q:raise ArithmeticError('more CRT fields required')
    r=best[1]
    if (r.numerator-a*r.denominator)%q or r.denominator%q==0:
        raise ArithmeticError('noninvertible coefficient')
    return r


def common_lift(values,q):
    # Small end coefficients often expose the common denominator long
    # before the largest coefficient admits scalar rational reconstruction.
    # Select candidates using only the CRT residues. The extra prime check
    # in lift() remains independent of this choice.
    simple=[]
    for a in values:
        try:x=recover(a,q)
        except ArithmeticError:continue
        simple.append((abs(x.numerator)*x.denominator,x.denominator))
    best,den=None,1
    for _,b in [(0,1),*sorted(simple)]:
        m=lcm(den,b)
        if m==den and best is not None:continue
        den=m
        if 16*m>=q:break
        while 16*m<q:
            coeff=[(x*m+q//2)%q-q//2 for x in values]
            largest=max(map(abs,coeff))
            height=max(m,largest)
            if best is None or height<best[0]:best=(height,m,coeff)
            if 16*height<q:break
            # Scaling by the known LCM can expose a small missing factor
            # even when the original numerator times denominator exceeds q.
            try:k=recover(largest,q).denominator
            except ArithmeticError:break
            if k==1:break
            m*=k
    if best and 16*best[0]<q:
        return [Fraction(a,best[1]) for a in best[2]]


def polynomial_lift(values,q,base=None,prime=None):
    answer=common_lift(values,q)
    if answer:return answer
    # The monomial height can be much smaller about d=3. Select the
    # origin entirely on CRT data, then restore powers of x=d-4.
    alt=common_lift(shift(values,-1,q),q)
    if alt:
        answer=[sum(c*comb(i,j) for i,c in enumerate(alt) if i>=j)
                for j in range(len(alt))]
        assert all((c.numerator-v*c.denominator)%q==0
                   for c,v in zip(answer,values,strict=True))
        return answer
    if base is not None:
        answer=numerator_lift(values,base,q,prime)
        if answer:return answer
    return [recover(a,q) for a in values]


def label(m,k):
    return int(m),tuple(map(tuple,k))


def roots(poly,p):
    """Recover small rational linear factors from the long first field."""
    assert poly[-1]==1
    remaining=list(poly)
    for b in range(1,13):
        for a in range(-32,33):
            x=a*pow(b,-1,p)%p
            while len(remaining)>1:
                division=remaining[:]
                for i in range(len(division)-1,0,-1):
                    division[i-1]=(division[i-1]+x*division[i])%p
                if division[0]:break
                remaining=division[1:]
                yield a,b
            if len(remaining)==1:return
    raise ValueError(('unresolved denominator',remaining))


def deflate(values,base,q,prime):
    """Remove primitive factors of the numerator verified modulo q."""
    scale=prod(b for a,b in roots(base,prime))
    v=[x*scale%q for x in values]
    inv=pow(values[-1],-1,prime)
    factors=[]
    try:
        for a,b in roots([x*inv%prime for x in values],prime):
            t=v[:]
            for j in range(len(t)-1,0,-1):
                t[j]=t[j]*pow(b,-1,q)%q
                t[j-1]=(t[j-1]+a*t[j])%q
            if t[0]:continue
            v=t[1:]
            factors.append((a,b))
    except ValueError:
        pass  # The remaining numerator need not split.
    return v,factors,scale


def numerator_lift(values,base,q,prime):
    """Deflate primitive factors and strip values at x=0,-1 and infinity."""
    try:v,factors,scale=deflate(values,base,q,prime)
    except ValueError:return
    # A step at infinity removes the top coefficient. The finite
    # steps divide by x and x+1, retaining their respective remainders.
    for nodes in [(0,1,None),(0,0,1,0,1,None),(0,1,None,1,0,0),(1,0,1,0,None,1)]:
        t=v[:]
        jets=[]
        for i in range(len(v)):
            node=nodes[i%len(nodes)]
            if node is None:
                jets.append(t.pop())
                continue
            if node:
                for j in range(len(t)-1,0,-1):t[j-1]=(t[j-1]-t[j])%q
            jets.append(t.pop(0))
        answer=common_lift(jets,q)
        if not answer:
            # Small end terms may miss a small factor of the LCM.
            den=1
            for x in jets:
                try:c=recover(x,q)
                except ArithmeticError:continue
                if (abs(c.numerator)*c.denominator<<16)<q:
                    den=lcm(den,c.denominator)
            for k in range(1,65):
                m=den*k
                if 16*m>=q:break
                z=[(x*m+q//2)%q-q//2 for x in jets]
                if 16*max(map(abs,z))<q:
                    answer=[Fraction(x,m) for x in z]
                    break
        if not answer:continue
        poly=[]
        for i in reversed(range(len(answer))):
            node=nodes[i%len(nodes)]
            if node is None:
                poly.append(answer[i])
                continue
            poly=[answer[i]]+poly
            if node:
                for j in range(len(poly)-1):poly[j]+=poly[j+1]
        break
    else:
        from homogeneous import lift as lift_form
        poly=lift_form(v,q,recover,shift)
        if not poly:return
    for a,b in factors:
        poly=[b*x-a*y for x,y in zip([0]+poly,poly+[0])]
    poly=[c/scale for c in poly]
    assert all((c.numerator-x*c.denominator)%q==0 for x,c in zip(values,poly,strict=True))
    return poly


def shared_factors(w,p,center,donors,reserve=6):
    # Denominators of other masters are trial multipliers only. A surplus
    # factor divides back out of the fitted numerator. No other field, pole
    # cancellation or master value is consulted here.
    for trial in donors:
        local=shift(trial,center,p)
        v=[sum(c*w[i-j] for j,c in enumerate(local[:i+1]))%p for i in range(len(w))]
        try:
            a,b=pade(v,p,center,reserve)
            list(roots(b,p))
            factors=list(roots(trial,p))
        except ValueError:
            continue
        for u,t in factors:
            r=u*pow(t,-1,p)%p
            div=a[:]
            for i in range(len(div)-1,0,-1):div[i-1]=(div[i-1]+r*div[i])%p
            if div[0]:
                b=[(c-r*d)%p for c,d in zip([0]+b,b+[0])]
            else:
                a=div[1:]
        na,nb=shift(a,center,p),shift(b,center,p)
        if len(na)+6>len(w):continue
        assert nb[0]
        assert all(sum(c*w[i-j] for j,c in enumerate(nb[:i+1]))%p==
                   (na[i] if i<len(na) else 0) for i in range(len(w)))
        return [a,b]


def fit(rec):
    pairs=initial_fit(rec)
    for item,(_,_,w) in zip(pairs,rec['normalized'],strict=True):
        if item[2]:continue
        # For a tight first field also require a complete small-rational
        # factorization. Replay checks the reserved orders separately.
        try:
            pair=pade(w,rec['p'],rec['d']-4,2)
            assert len(list(roots(pair[1],rec['p'])))==len(pair[1])-1
        except ValueError:
            continue
        item[2]=pair
    tried=set()
    while any(not pair for _,_,pair in pairs):
        # Newly fitted terms can expose further factors in the same field.
        donors={tuple(b[1]) for _,_,b in pairs if b}
        p=rec['p']
        common=Counter()
        for den in donors:
            try:common |= Counter(roots(den,p))
            except ValueError:continue
        if common and common.total()+6<len(rec['normalized'][0][2]):
            den=[1]
            for a,b in common.elements():
                c=-a*pow(b,-1,p)%p
                den=[(t+c*s)%p for t,s in zip([0]+den,den+[0])]
            donors.add(tuple(den))
        fresh=sorted(donors-tried,key=lambda b:(-len(b),b))
        if not fresh:break
        tried.update(fresh)
        for item,(_,_,w) in zip(pairs,rec['normalized'],strict=True):
            if not item[2]:
                item[2]=shared_factors(w,p,rec['d']-4,fresh)
    # A donor can have surplus factors. Allow three spare orders before
    # cancellation, still six above the reduced numerator. Require agreement.
    for item,(_,_,w) in zip(pairs,rec['normalized'],strict=True):
        if item[2]:continue
        for donor in sorted(tried):
            pair=shared_factors(w,p,rec['d']-4,[donor],reserve=3)
            if pair:
                if item[2] and pair!=item[2]:
                    raise ArithmeticError(('conflicting denominator fits',item[:2]))
                item[2]=pair
    return pairs


class AmbiguousNumerator(ArithmeticError):
    pass


def corrections(size,modulus,center,short):
    # At degree j the leading coefficient must vanish at complete
    # primes and primes with more than j fitted orders. At every
    # other prime the center root supplies all required zeros.
    depths={p:len(w)-1 for p,w in short.items()}
    rows=[]
    for j in range(min(depths.values()),size):
        lead=modulus//prod(p for p,n in depths.items() if n<=j)
        k=min(j,max(depths.values()))
        w=[lead*comb(k,i)*pow(-center,k-i,modulus)%modulus for i in range(k+1)]
        rows.append([0]*(j-k)+w+[0]*(size-j-1))
    return rows


def complete_numerator(v,modulus,center,short,scale=None,*,binary=False):
    """Recover missing orders by small coefficient height, reserving the last of each jet."""
    from sympy import Matrix
    from sympy.matrices.normalforms import hermite_normal_form
    full=modulus//prod(short)
    n=min(map(len,short.values()))-1
    k=len(v)-n
    if any(len(w)!=n+1 for w in short.values()):raise ArithmeticError('unequal jets need LLL')
    if not 1<=k<=6 or n<12:raise ArithmeticError('need longer fields')
    basis=corrections(len(v),modulus,center,short)
    def project(x):
        low=x[:6]
        if binary:
            low=[t*pow(2,2*i-32,modulus)%modulus for i,t in enumerate(low)]
        return low+shift(x,-1,modulus)[:6]+x[-1:-7:-1]
    rows=[[1]+project(v)]+[[0]+project(b) for b in basis]
    rows.extend([0]+[modulus*int(i==j) for j in range(18)] for i in range(18))
    # Weight the common denominator and the smaller end coefficients
    # more heavily. Accept only a well-separated candidate.
    if scale is None:scale=[10**19]+[10**(2*j) for j in range(5,-1,-1)]*3
    h=hermite_normal_form(Matrix(rows).T).T
    def norm(row):return sum(t*t for t in row)
    a,b,*_ = sorted((h*Matrix.diag(*scale)).lll().tolist(),key=norm)
    if 256*norm(a)>=norm(b):raise AmbiguousNumerator('ambiguous numerator')
    den,*jets=[int(x//s) for x,s in zip(a,scale,strict=True)]
    if gcd(den,modulus)!=1:raise ArithmeticError('nonunit denominator')
    inv=pow(den,-1,modulus)
    for i,u in enumerate(reversed(basis)):
        # The leading coefficient of each correction is full.
        c,r=divmod(jets[12+i]*inv%modulus-v[-1-i],full)
        if r:raise ArithmeticError('inconsistent full fields')
        v=[(x+c*y)%modulus for x,y in zip(v,u,strict=True)]
    if any((den*x-y)%modulus for x,y in zip(project(v),jets,strict=True)):
        raise ArithmeticError('inconsistent projection')
    for p,jet in short.items():
        if shift(v,center,p)[:len(jet)]!=jet:
            raise ArithmeticError(('unused Taylor order',p))
    return v


def complete_jets(top,den,prime,full,center,short):
    """Complete one or two short jets, reserving their last orders."""
    v,factors,scale=deflate(top,den,full,prime)
    n=min(map(len,short.values()))-1
    unequal=any(len(w)!=n+1 for w in short.values())
    if len(short) not in (1,2) or len(v)<max(map(len,short.values())):
        raise ArithmeticError('need another complete field')
    # The first field supplies only candidate factors. Divide the short
    # jets by those factors and check the original fields below.
    tight={}
    modulus=full
    for p,jet in short.items():
        w=[x*scale%p for x in jet]
        for a,b in factors:
            inv=pow(b*center-a,-1,p)
            for i in range(len(w)):
                w[i]=(w[i]-b*(w[i-1] if i else 0))*inv%p
        tight[p]=w
        t=shift(w[:-1],-center,p)+[0]*(len(v)-len(w)+1)
        inv=pow(modulus,-1,p)
        v=[x+modulus*((y-x)*inv%p) for x,y in zip(v,t,strict=True)]
        modulus*=p
    if os.getenv('CF4_LLL') and (len(short)==1 or unequal or len(v)-n>4 or full!=prime):
        from jet_lattice import recover as lattice
        y=lattice(v,modulus,corrections(len(v),modulus,center,tight),roots(den,prime),unequal=unequal)
        for a,b in factors:y=[b*x-a*z for x,z in zip([0]+y,y+[0])]
        poly=[z/scale for z in y]
        values=[z.numerator*pow(z.denominator,-1,modulus)%modulus for z in poly]
        assert [z%full for z in values]==top
        for p,jet in short.items():
            if shift(values,center,p)[:len(jet)]!=jet:
                raise ArithmeticError(('unused Taylor order',p))
        return poly
    # In the primitive basis the leading end is typically much smaller.
    # Give it more weight without changing the 16-fold separation test.
    weights=[2**60]+[2**(2*j) for j in range(5,-1,-1)]
    weights.extend(2**(3*j+s) for s in (6,10) for j in range(5,-1,-1))
    try:
        y=complete_numerator(v,modulus,center,tight,weights)
    except AmbiguousNumerator:
        # Some primitive numerators contain large powers of two at x=0.
        # Change the lattice projection before consulting any reserved data.
        weights=[2**53]+[2**(34-5*i) for i in range(6)]
        weights.extend(2**(s-3*i) for s in (15,17) for i in range(6))
        y=complete_numerator(v,modulus,center,tight,weights,binary=True)
    for a,b in factors:y=[(b*x-a*z)%modulus for x,z in zip([0]+y,y+[0])]
    y=[x*pow(scale,-1,modulus)%modulus for x in y]
    assert [x%prime for x in y]==top
    for p,jet in short.items():
        if shift(y,center,p)[:len(jet)]!=jet:
            raise ArithmeticError(('unused Taylor order',p))
    return polynomial_lift(y,modulus,den,prime)


def replay(rec,first,prime,reserve=6,gaps=None):
    p,d,n=rec['p'],rec['d'],rec['N']
    assert reserve>=1
    for m,k,w in rec['normalized']:
        key=label(m,k)
        top,base=first[key]
        den=[1]
        for a,b in roots(base,prime):
            c=-a*pow(b,-1,p)%p
            den=[(t+c*s)%p for t,s in zip([0]+den,den+[0])]
        local=shift(den,d-4,p)
        assert local[0] and len(w)==n
        v=[sum(t*w[i-j] for j,t in enumerate(local[:i+1]))%p for i in range(n)]
        # A short independently run field can use small numerator roots
        # from the long field. The quotient must still have a zero tail.
        need=len(top)
        factors=[]
        if n<need+reserve:
            original=v.copy()
            inv=pow(top[-1],-1,prime)
            try:
                for a,b in roots([q*inv%prime for q in top],prime):
                    c=-a*pow(b,-1,p)%p
                    scale=pow((d-4+c)%p,-1,p)
                    for i in range(n):
                        v[i]=(v[i]-(v[i-1] if i else 0))*scale%p
                    factors.append(c)
                    need-=1
                    if n>=need+reserve:break
            except ValueError:
                pass
            if n<need+reserve:
                if gaps is None:raise ValueError(('short replay',key,n,need))
                gaps.setdefault(key,{})[p]=original
                # Start with zero for every unknown Taylor coefficient.
                num=shift(original[:n-1],4-d,p)
                yield key,[num+[0]*(len(top)-len(num)),den]
                continue
        if any(v[need:]):raise ValueError(('denominator or degree mismatch',key,p))
        num=shift(v[:need],4-d,p)
        for c in factors:
            num=[(t+c*s)%p for t,s in zip([0]+num,num+[0])]
        yield key,[num,den]


def lift(images,control,reserve=6):
    primes=list(images)
    assert len(primes)>=3 and control['p'] not in primes and control['N']==1
    modulus=prod(primes)
    crt=[modulus//p*pow(modulus//p,-1,p) for p in primes]
    check={label(m,k):v[0] for m,k,v in control['normalized']}
    by_image=[]
    gaps={} if reserve==1 else None
    for p in primes:
        rec=images[p]
        assert rec['p']==p and sorted(rec['sources'])==sorted(control['sources'])
        if by_image and rec['N']<images[primes[0]]['N']:
            by_image.append(dict(replay(rec,by_image[0],primes[0],reserve,gaps)))
        else:
            by_image.append({label(m,k):pair for m,k,pair in fit(rec)})
    keys=by_image[0].keys()
    assert all(b.keys()==keys for b in by_image) and check.keys()<=keys
    p=control['p']
    terms={}
    failed=[]
    for key in keys:
        pairs=[b[key] for b in by_image]
        if not all(pairs):raise ValueError(('more Taylor orders required',key))
        try:
            polys=[]
            for side in zip(*pairs,strict=True):
                residues=[sum(x*y for x,y in zip(crt,values,strict=True))%modulus
                          for values in zip(*side,strict=True)]
                if not polys and gaps and key in gaps:
                    short=gaps[key]
                    center,={images[q]['d']-4 for q in short}
                    if ((len(short)==2 and (len(primes)==3 or os.getenv('CF4_LLL')))
                            or (len(short)==1 and len(primes)==3 and os.getenv('CF4_LLL'))):
                        full=modulus//prod(short)
                        top=[x%full for x in residues]
                        polys.append(complete_jets(top,pairs[0][1],primes[0],full,center,short))
                        continue
                    elif len(primes)-len(short)>=2 and len(primes)>=4:
                        residues=complete_numerator(residues,modulus,center,short)
                    else:raise ArithmeticError('need another complete field')
                if not polys and reserve==1:
                    poly=polynomial_lift(residues,modulus,pairs[0][1],primes[0])
                else:
                    poly=polynomial_lift(residues,modulus)
                polys.append(poly)
            mod=[[x.numerator*pow(x.denominator,-1,p)%p for x in poly] for poly in polys]
            if evaluate(mod,control['d']-4,p)!=check.get(key,0):raise ArithmeticError('control')
            terms[key]=[[str(x) for x in poly] for poly in polys]
        except (ArithmeticError,ValueError):
            failed.append(key)
    if failed:raise ArithmeticError(('additional fields needed',failed))
    return terms


def record(files,control,reserve=6):
    used={}
    values=[json.loads(path.read_bytes()) for path in files]
    ref=json.loads(control.read_bytes())
    for item in [ref,*values]:
        item.pop('pade',None)
        item['normalized']=normalize(item,used)
    images={rec['p']:rec for rec in values}
    assert len(images)==len(files)
    terms=lift(images,ref,reserve)
    exact={key:polynomial(a)/polynomial(b) for key,(a,b) in terms.items()}
    result,depths=convolve(exact)
    assert {str(a) for x in result.values() for a in x.free_symbols} <= {'M_3_5','M_3_7','M_3_3_5'}
    return dict(shapes=sorted(ref['sources']),primes=list(images),
                inputs=[sha(f) for f in files],control=ref,
                convention='normalized J_G before F5, rational coefficients ascending in d-4',
                terms=[[m,k,pair] for (m,k),pair in sorted(terms.items())],
                J_G=fmt(result,min(result)),depths=depths,**used)

if __name__=='__main__':
    assert __debug__
    out,control,*inputs=map(Path,sys.argv[1:])
    data=record(inputs,control)
    out.write_text(json.dumps(data,separators=(',',':'))+'\n')
    print(data['shapes'],len(data['terms']),data['J_G'])
