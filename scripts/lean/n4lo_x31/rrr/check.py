"""Check the S5-averaged scalar sources against physical-polarization tree amplitudes."""
from itertools import combinations, permutations
from pathlib import Path
import hashlib
import json
import re
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'nnlo_detector_moments'))
from numeric_source import dot, gammas, slash, transverse


def point(d):
    rng = np.random.default_rng(317+d)
    vec = rng.normal(size=(5,d-1))
    vec /= np.linalg.norm(vec,axis=1,keepdims=True)
    ps = rng.uniform(.7,1.3,(5,1))*np.column_stack([np.ones(5),vec])
    q = ps.sum(0)
    return ps/np.sqrt(dot(q,q))


def scalar(data, ps):
    # Evaluate all 120 images at once, since the graph-specific permutations
    # in the scalar result preserve integrals but need not preserve one point.
    momenta = ps[list(permutations(range(5)))]
    ss = {'d':ps.shape[1]}
    for n in (2,3,4):
        for idx in combinations(range(5),n):
            k = momenta[:,idx,:].sum(1)
            ss['s'+''.join(str(i+1) for i in idx)] = k[:,0]**2-(k[:,1:]**2).sum(1)
    ss['x1'] = 1-ss['s2345']
    answer = 0
    for key, num in data.items():
        assert re.fullmatch(r'(?:s[1-5][1-5]|[d0-9*/^+\-])+',num)
        den = np.prod([ss[x] for x in key.split(',')],axis=0)
        answer += eval(num.replace('^','**'),{'__builtins__':{}},ss)/den
    return float(np.mean(answer))


def spinors(p, gs):
    e,v = np.linalg.eigh(slash(p,gs)@gs[0])
    return v[:,len(e)//2:] * np.sqrt(e[len(e)//2:])


def physical(channel, ps):
    d = ps.shape[1]
    gs = gammas(d)
    q = ps.sum(0)
    # Evaluate the five tags and the current Ward identity in the same batch.
    tags = np.array([slash(p,gs) for p in [*ps,q]])
    x = np.array([2*dot(q,p) for p in ps])
    spin = [spinors(p,gs) for p in ps]
    pol = [np.array([slash(e,gs) for e in transverse(p)]) for p in ps]
    def open_line(i,j,mat):
        return (spin[i].conj().T@gs[0]) @ mat @ spin[j]
    def prop(k):
        return slash(k,gs)/dot(k,k)
    def emit(i,j,vertices):
        # Momentum always accumulates from the quark end, including -q.
        out = 0
        for order in permutations(vertices):
            k = ps[i]
            mat = np.eye(len(gs[0]))
            for mom, gamma in order[:-1]:
                k = k + mom
                mat = mat @ gamma @ prop(k)
            out = out + open_line(i,j,mat @ order[-1][1])
        return out
    def abelian(i,j,a,b,c):
        amp = emit(i,j,[(-q,tags[:,None,None,None]),(ps[a],pol[a][:,None,None]),
                        (ps[b],pol[b][:,None]),(ps[c],pol[c])])
        return (np.abs(amp)**2).reshape(6,-1).sum(1)/6
    def fourq(i,j,k,l,a):
        out = 0
        current = (-q,tags[:,None])
        photon = (ps[a],pol[a])
        P = ps[k]+ps[l]
        R = P+ps[a]
        for mu,g in enumerate(gs):
            sign = 1 if mu==0 else -1
            first = emit(i,j,[current,(P,g),photon])/dot(P,P)
            last = open_line(k,l,g)
            out = out + sign*first[...,None,None]*last
            first = emit(i,j,[current,(R,g)])/dot(R,R)
            last = emit(k,l,[(-R,g),photon])[:,None,None]
            out = out + sign*first[...,None,None]*last
        return out
    values = []
    ward = 0.
    for i,j,a,b,c in permutations(range(5)):
        if channel=='ggg':
            if i>j or not a<b<c:
                continue
            val = abelian(i,j,a,b,c)
            ward = max(ward,abs(val[-1]))
        else:
            if i>a:
                continue
            left = fourq(i,j,a,b,c)
            right = fourq(a,j,i,b,c).swapaxes(2,4)
            val = -2*(left*right.conj()).real.reshape(6,-1).sum(1)
            ward = max(ward,np.linalg.norm(left[-1])**2,np.linalg.norm(right[-1])**2)
        values.append(np.sum(val[:-1]/x))
    assert len(values)==(10 if channel=='ggg' else 60)
    return float(np.mean(values)*4/len(gs[0])),float(ward)


def verify(work):
    report = {}
    for channel in ('exchange','ggg'):
        file = work/(channel+'.json')
        data = json.loads(file.read_text())
        maps = json.loads((work/(channel+'.maps.json')).read_text())
        assert set(data)=={m[-1] for m in maps}
        checks = []
        for d in (4,6):
            ps = point(d)
            physical_value,ward = physical(channel,ps)
            form_value = scalar(data,ps)
            err = abs(physical_value-form_value)/max(1,abs(physical_value))
            print(channel,d,physical_value,form_value,err,ward,flush=True)
            assert err < 1e-9 and ward < 1e-15
            checks.append(dict(d=d,physical=physical_value,scalar=form_value,
                               relative_residual=err,max_squared_current_ward=ward))
        report[channel]=dict(tagged_products=len(maps),denominator_groups=len(data),
                             nonzero_groups=sum(v!='0' for v in data.values()),
                             sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
                             checks=checks)
    (work/'checks.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    verify(Path(sys.argv[1]))
