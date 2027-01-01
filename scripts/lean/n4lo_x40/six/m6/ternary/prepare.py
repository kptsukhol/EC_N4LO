"""Select the 15 ternary roots. Remove a simple pole whenever its numerator permits."""
from pathlib import Path
import json
import sys

here = Path(__file__).resolve().parent
six = here.parents[1]
sys.path.insert(0,str(six))
from m6.source import partition
from near.nested import driver, fmpq_mpoly, ctx, masses, pinch, v


def prepare(work):
    values=json.loads((work.parent/'source.json').read_text())
    tasks={}
    for i,(key,num) in enumerate(sorted(values.items())):
        nodes=partition(key)
        if num=='0' or len(nodes[-1][1])!=3:
            continue
        a,b=next(e for n,m,e in nodes[:-1] if len(m)==3)
        f=fmpq_mpoly(num,ctx)
        p,r=pinch(f,a,b)
        q,r=pinch(r,b,a)
        assert p*sum(v[j] for j in masses(a))+q*sum(v[j] for j in masses(b))+r==f
        tasks[key]=[i,a,b,str(p),str(q),str(r)]
    assert len(tasks)==15
    (work/'input.json').write_text(json.dumps(tasks))
    text=driver()
    rules=text.split('Factor[ToExpression[num]]/.{')[1].split('}')[0]
    prefix=text.split('integrate[')[0]+'rules={'+rules+'};\n'
    helper=(six/'near/central.wls').read_text()
    helper=helper[helper.index('tagmerge['):helper.index('Export[')]
    for src,tgt in [('one[key_]','one[key_,pole_,num_]'),
                    ('raw[key]','num'),('Keys[Select[masks,#==2&]]','Join[Keys[Select[masks,#==2&]],{pole}]'),
                    ('m[node[[1]]]^2','m[node[[1]]]^If[node[[1]]==pole,1,2]'),('ToString[out,InputForm]','out')]:
        assert helper.count(src)==1
        helper=helper.replace(src,tgt)
    (work/'prefix.wls').write_text(prefix+'arity=3;'+helper)

if __name__=='__main__':
    assert __debug__
    prepare(Path(sys.argv[1]))
