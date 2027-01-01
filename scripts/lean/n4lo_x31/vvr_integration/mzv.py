"""Pure-MZV shuffle, stuffle and duality relations for the scaled inner boundary."""
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'vvstar'))
from relations import data as colored, words, normsum, shuffle, gstuffle, addto

def data(n):
    W={i:[w for w in words(i) if -1 not in w] for i in range(1,n+1)}
    ww=W[n];ix={w:i+1 for i,w in enumerate(ww)}
    eqs=[]
    for i in range(1,n//2+1):
        for a in W[i]+([(1,)] if i==1 else []):
            for b in W[n-i]:
                D=dict(shuffle(a,b))
                for w,c in gstuffle(a,b).items():
                    addto(D,w,-c)
                eqs.append([[ix[w],int(v)] for w,v in normsum(D).items() if v])
    for w in ww:
        v=tuple(1-a for a in reversed(w))
        if v>w:eqs.append([[ix[w],1],[ix[v],-(-1)**n]])
    return [ww,eqs]

if __name__=='__main__':
    Path(sys.argv[1]).write_text(json.dumps([data(n) for n in range(2,9)]))
    Path(sys.argv[2]).write_text(json.dumps([colored(n) for n in range(2,8)]))
