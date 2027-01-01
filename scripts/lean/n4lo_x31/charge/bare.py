"""Get bare timelike charge cuts including the full d-dimensional Born divisor."""
from pathlib import Path
import sys,json,lzma
from constants import RESULTS,normalize,vvr,vvstar
from weight import evaluate,unpack,read

def bare(c,rrr,vrr):
    rs = RESULTS.parent/'n4lo_x40/dis/charge'
    path = rs/'vvr_FFf' if c=='FFf' else rs/'vvr'/c
    result = {'VVR':vvr(c,path/'series.wl')}
    if 'f' not in c:
        result['VVsR'] = vvstar(c,Path(__file__).resolve().parent/'vvstar/series.wl')
    five = read(rrr/f'{c}.json')
    with lzma.open(vrr/f'{c}.json.xz','rt') as f:
        four = json.load(f)
    replay = evaluate(unpack(four['weights']),'VRR')
    assert json.loads(json.dumps(replay)) == {k:four[k] for k in replay}
    for name,data in (('VRR',four),('RRR',five)):
        assert not data['unresolved']
        result[name] = {int(j):normalize(v) for j,v in data['evaluated_part'].items()}
    return result

if __name__=='__main__':
    assert __debug__
    rrr,vrr,*colors = sys.argv[1:]
    print(json.dumps({c:bare(c,Path(rrr),Path(vrr)) for c in colors},default=str,indent=1))
