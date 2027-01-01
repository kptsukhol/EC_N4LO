"""Reflect ordered quark chains and exchange the insertion accordingly."""
from integrate import *
def test(data):
    rows={k:v for group in data['groups'].values() for k,v in group['rows'].items()}
    for i,j in [(2,7),(3,6),(4,5),(8,12),(9,13),(14,20),(15,19),(16,18),(17,21)]:
        for key in ['D','V']:
            a,b=(rows[f'v{k:03d}'][key] for k in [i,j])
            if a!=b:
                diff=unpack(a)
                for name,(p,q) in unpack(b).items():
                    add(diff,name,-p,q)
                assert not diff,(i,j,key,encode(diff))
    print('all nine reflection pairs agree before epsilon expansion')
if __name__=='__main__':
    test(json.loads(Path(sys.argv[1]).read_bytes()))
