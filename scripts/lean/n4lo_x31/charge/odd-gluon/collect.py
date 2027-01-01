"""Sector export and exact rational orbit reconstruction for the odd gluon cut."""
import json,sys
from pathlib import Path
from source import ROOT
from tangent_color.source import assemble
from sectors import Sectors
if __name__=='__main__':
    work=Path(sys.argv[1])
    report={}
    for c in ('FFF','FFA','FAA'):
        file=work/(c+'.json.gz')
        _,report[c]=assemble(c,[file])
        s=Sectors(5)
        s.load(file)
        rows=list(s.collect())
        assert len(rows)==report[c]['groups']
        assert sum(len(row['terms']) for row in rows)==report[c]['terms']
        assert all(len(row['den'])+len(row['extra'])==9 for row in rows)
        (work/('O'+c+'.json')).write_text(json.dumps(rows,separators=(',',':'))+'\n')
    (work/'sector_checks.json').write_text(json.dumps(report,indent=1)+'\n')
