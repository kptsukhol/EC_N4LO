"""Reuse the four-body angular projection from the six-mass calculation."""
import json
from pathlib import Path
import sys

here=Path(__file__).resolve().parent
six=here.parents[1]
sys.path.insert(0,str(six))
from near.nested import driver


def prepare(work):
    raw=json.loads((work/'source.json').read_text())
    indices=json.loads((work/'indices.json').read_text())
    assert len(raw)==24 and raw.keys()==indices.keys()
    rows={k:[indices[k],v] for k,v in raw.items()}
    tag=[indices[k] for k,num in raw.items() if num!='0' and k.split(',').count('s3456')==2]
    assert tag==list(range(678,683))
    assert all(k.split(',').count('s1234')==2 or indices[k] in tag or v=='0' for k,v in raw.items())
    (work/'input.json').write_text(json.dumps(rows))
    text=driver()
    rules=text.split('Factor[ToExpression[num]]/.{')[1].split('}')[0]
    (work/'prefix.wls').write_text(text.split('integrate[')[0]+'rules={'+rules+'};\n')
    project=(six/'m6/ternary/project.wls').read_text()
    for old,new in [('../source.json','source.json'),('{146,147}',str(tag).replace('[','{').replace(']','}'))]:
        assert project.count(old)==1
        project=project.replace(old,new)
    (work/'project.wls').write_text(project)


if __name__=='__main__':
    assert __debug__
    prepare(Path(sys.argv[1]))
