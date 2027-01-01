"""Conditional decay averages at a four-child root, including isolated tags."""
import json
import subprocess
import sys
from pathlib import Path
six=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(six))
from m6.source import partition
from diagonal.compute import driver, KERNEL


def project(work):
    rows=json.loads((work.parent/'source.json').read_text())
    raw={k:v for k,v in rows.items() if v!='0' and len(partition(k)[-1][1])==4}
    assert len(raw)==78
    (work/'source.json').write_text(json.dumps(raw))
    text=driver()
    rules=text.split('Factor[ToExpression[num]]/.{')[1].split('}')[0]
    (work/'prefix.wls').write_text(text.split('integrate[')[0]+'rules={'+rules+'};\narity=4;\n')
    subprocess.run([KERNEL,'-noprompt','-script',six/'near/central.wls'],cwd=work,check=True)
    assert json.loads((work/'central.json').read_text()).keys()==raw.keys()


if __name__=='__main__':
    assert __debug__
    project(Path(sys.argv[1]))
