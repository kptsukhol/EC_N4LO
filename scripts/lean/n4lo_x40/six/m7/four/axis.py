"""Keep both simple masses by using their shared leg as a null axis."""
from pathlib import Path
import json
import subprocess
import sys
from prepare import partition,here,KERNEL


def mask(legs):
    return sum(1<<(int(i)-1) for i in legs)


def run(work):
    rows=json.loads((work/'input.json').read_text())
    jobs={}
    for k,(idx,a,b,_,_,rem) in rows.items():
        if rem=='0' and idx not in (132,416,421):
            continue
        children,_,_=partition(k)
        axis,=set(a)&set(b)
        parent,=[g for g in children if len(g)==3]
        assert '1' not in parent or axis=='1'
        swap=str.maketrans('1'+axis,axis+'1')
        # The original key remains the output index. Relabel the polynomial and all mass masks together.
        key=k.translate(swap)
        assert mask(a.translate(swap))&1
        jobs[k]=[idx,key,mask(a.translate(swap)),mask(parent.translate(swap)),mask(axis)]
    assert len(jobs)==13
    jobs=dict(sorted(jobs.items(),key=lambda x:(x[1][-1]!=8,x[1][0])))
    (work/'axis-input.json').write_text(json.dumps(jobs))
    text=(work/'prefix.wls').read_text()
    for old,new in [('one[key_,pole_,num_]','one[key_,pole_,num_,Q_,bit_]'),
                    ('ToExpression[num]]/.rules;','ToExpression[num]]/.rules/.s[i_,j_]:>s[swap[i,bit],swap[j,bit]];'),
                    ('vars=Join','p=Factor[p If[bit==1,zq[Q]/m[pole],1/m[Q]]]; vars=Join'),
                    ('moment[l,r,i,j,k,0]','moment[l,r,i,j,k,Boole[q==Q]]')]:
        assert text.count(old)==1,old
        text=text.replace(old,new)
    (work/'axis-prefix.wls').write_text(text)
    subprocess.run([KERNEL,'-noprompt','-script',here/'axis.wls'],cwd=work,check=True)


if __name__=='__main__':
    assert __debug__
    run(Path(sys.argv[1]))
