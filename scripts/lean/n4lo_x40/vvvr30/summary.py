"""Combine only the disjoint evaluated words and list literal outstanding targets."""
from reducible import *
import gzip

def main():
    wd=RESULTS/'n4lo_x40/vvvr30'
    a=json.loads((wd/'reducible.json').read_text())
    b=json.loads((wd/'triangle.json').read_text())
    vertex=json.loads(gzip.decompress((wd/'vertex.json.gz').read_bytes()))
    done=sum(a['words'].values(),[])+sum((b[k]['words'] for k in ('02','11','20')),[])
    assert len(done)==len(set(done))==62
    rest=all_words()-set(done)
    pending=sorted(w for w in rest if w[-1]=='J')
    two_scale=sorted(w for w in rest if w[-1]!='J' and w[0]!='J')
    assert len(pending)==43 and len(two_scale)==444
    assert set(vertex)=={w for w in all_words() if w[-1]=='J'}
    counts={}
    for k in ('T','W'):
        counts[k]=sum(len(vertex[w][k]) for w in pending)
    # Each entry is a separate Laurent coefficient. No pole projection is used.
    partial={j:str(s.sympify(v)+s.sympify(b['sum'][j])) for j,v in a['sum'].items()}
    return dict(cut='VVVR30 CF^4',scope='partial, 62 of 592 words',
                bare=partial,vertex_indices=counts,
                outstanding_vertex_before_charge_doubling=pending,
                outstanding_internal_current=two_scale)


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
