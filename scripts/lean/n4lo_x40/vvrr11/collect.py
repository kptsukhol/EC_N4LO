"""Use both virtual vectors in the x31 exact propagator basis conversion."""
from source import basis,q,X,canonical
from check import pairs,names
from sectors import Sectors, fmpq_mpoly_ctx, fmpq_mpoly, plus


class Double(Sectors):
    def __init__(self):
        self.n=4
        self.pairs=pairs
        self.ctx=fmpq_mpoly_ctx.get(names)
        self.v=self.ctx.gens()
        self.q=q
        self.coords=tuple(plus(basis[i],basis[j]) if i!=j else basis[i] for i,j in pairs)

    def sq(self,v):
        if v==X: return tuple(int(i==0 and j<4) for i,j in self.pairs)
        return tuple(v[i]*v[j] for i,j in self.pairs)
