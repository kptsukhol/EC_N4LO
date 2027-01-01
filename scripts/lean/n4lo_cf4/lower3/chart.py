"""Three-loop shifted IBP in the mixed square and dot coordinates of grouped.py."""
from itertools import product
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'dressed2'))
from solve import gfam,placements,serialize


class Chart(gfam.Family):
    def __init__(self,item):
        self.basis = b = item['basis']
        shifts = item['shifts']
        n = len(shifts)
        assert 4<=n<=8 and len(b['physical'])==n and len(b['matrix'])==9
        self.preferred,masks = placements(b['physical'],shifts,9-n)
        zero = dict(nonzero_subsectors_present_line_slots=[[i+1 for i in range(n) if mask>>i&1] for mask in masks],
                    subsectors_tested=1<<(n-sum(x!=0 for x in shifts)))
        slots = [dict(kind='line',w=row,k=k) for row,k in zip(b['physical'],shifts)]
        slots += [dict(kind='isp',w=[0]*4,k=0) for _ in range(9-n)]
        super().__init__(dict(loops=3,slots=slots,zero_sectors=zero))

    def _sp_table(self):
        # M maps (l_i²,2 l_i.l_j,p²) to slots plus the unit affine column.
        b = self.basis
        c = b['coordinates']
        self.M = np.array(b['matrix']+[[0]*9+[1]],dtype=np.int64)
        self.J = np.rint(np.linalg.inv(self.M)).astype(np.int64)
        assert np.array_equal(self.M@self.J,np.eye(10))
        for row,vec in zip(self.M,b['physical']):
            assert row.tolist()==[vec[i]*vec[j] for i,j in c]+[vec[-1]**2]
        self.twodot = np.zeros((4,4,10),np.int64)
        for k,(i,j) in enumerate(c):
            self.twodot[i,j,k] = self.twodot[j,i,k] = 1+(i==j)
        self.twodot[3,3,9] = 2

    def _templates(self):
        self.templates = []
        for a,v in product(range(3),range(4)):
            # DELTA l_a = l_v. The dot ISPs are differentiated in full.
            delta = [self.twodot[v,j]*(i==a) + self.twodot[v,i]*(j==a and i!=j)
                     for i,j in self.basis['coordinates']]
            change = self.M[:9,:9]@delta@self.J
            zero,shift = [],[]
            for i,j in zip(*change.nonzero()):
                f = 2*int(change[i,j])
                if i==j:
                    zero.append((int(i),f))
                else:
                    shift.append((int(i),int(j) if j!=9 else -1,f))
            self.templates.append(dict(a=a,v=v,s=2,dterm=a==v,zero=zero,shift=shift))

    def corner(self):
        return (1,)*len(self.basis['physical'])+(0,)*len(self.isps)

    def seeds_for(self,targets,margin=(1,1,0,1)):
        bounds = self.corners([self.corner()],margin)
        windows = [targets]+[self.seeds(s,c) for s,c in bounds.items()]
        return np.unique(np.concatenate(windows),axis=0)
