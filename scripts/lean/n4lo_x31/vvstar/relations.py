"""Generate integer relations from the NNLO colored double-shuffle code."""
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'nnlo_detector_rv_exact'))
from eulersums import words, comps, normsum, shuffle, gstuffle, addto, word
import json

def rows(n):
    for i in range(1,n//2+1):
        for a in words(i)+([(1,)] if i==1 else []):
            for b in words(n-i):
                D=dict(shuffle(a,b))
                for w,c in gstuffle(a,b).items():
                    addto(D,w,-c)
                yield normsum(D)
    for p in comps(n):
        if p[0]==1: continue
        D={}
        for c in product((-1,1),repeat=len(p)):
            addto(D,word(tuple(zip(p,c))),2**(n-len(p)))
        addto(D,word(tuple(zip(p,[1]*len(p)))),-1)
        yield D
    # path reversal after t -> (1-u)/(1+u)
    for w in words(n):
        D={w:1}
        for v in product(*[((1-a,-1) if a!=-1 else (-1,)) for a in reversed(w)]):
            addto(D,v,-(-1)**(n+v.count(-1)))
        yield D

def data(n):
    ww=sorted(words(n),key=lambda w:(w.count(0),-w.count(-1),w));idx={w:i+1 for i,w in enumerate(ww)}
    eqs=[[[idx[w],int(v)] for w,v in d.items() if v] for d in rows(n)]
    return [ww,eqs]

if __name__=='__main__':
    Path(sys.argv[1]).write_text(json.dumps([data(n) for n in range(2,7)]))
