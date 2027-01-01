from source import *
from sectors import Sectors
work=Path(sys.argv[1])
for color in ('FFf','FAf'):
    s=Sectors(5)
    s.load(work/(color+'.json.gz'))
    result=list(s.collect())
    count=(len(result),sum(len(k['terms']) for k in result))
    assert count=={'FFf':(211,2290),'FAf':(313,3815)}[color]
    print(color,*count,flush=True)
    assert all(len(row['den'])+len(row['extra'])==9 for row in result)
    (work/('O'+color+'.json')).write_text(json.dumps(result,separators=(',',':'))+'\n')
