from clifford import verify,direct,setup,np
from cubic import *

def check():
    graphs=vgraphs()
    assert len(graphs)==16
    verify('cubic.json',graphs)
    for n in (4,6):
        mom=setup(n)
        for g in graphs:
            w=g[0].split('_')[1]
            rev=vgraph(reverse(w))
            p1,p2,k,l,m=mom
            other=np.array([p2,p1,-k-l,l,-m])
            assert rev[-1]==g[-1] and np.array_equal(direct(g,mom),direct(rev,other)),g[0]
        print('cubic reflection',n,len(graphs),'passed',flush=True)
if __name__=='__main__':check()
