"""Apply the two four-particle daughter kernels to the 19 seven-mass roots."""
from integrate import common,read,reference,d,m,s,e,expand,sp,json,mp
from cross.roots import grid,project
from pathlib import Path
import numpy as np
import sys


def integrate(work):
    rows=read('m7/ternary/integrated.json')
    test=read('m7/ternary/sample.json')
    assert len(rows)==19 and test['groups'].keys()==rows.keys()
    masters=test['masters']
    cross=read('cross/summary.json')
    name,base=reference()[('12345','56')]
    c=project()[0][1][name]
    assert sp.expand(sp.cancel(base*m(15)**3/c)).coeff(s(1,16),1).coeff(s(1,32),1).coeff(m(15),1)==-4
    _,simple,avg=common()[('12','13456')]
    volume={True:cross['d12'][name]/float(c.subs(d,12)),False:avg}
    depth=2-min(int(i) for row in rows.values() if row['tag_inside'] for i in row['series'])
    assert depth==5
    kernels={n:grid(n,p,depth=depth,unit=True)['unit'] for n,p in [(122,5),(152,4),(168,5)]}
    # Reconstruct the previously integrated crossing from the unit kernel.
    fac=sp.series(e**2*c.subs(d,4-2*e),e,0,4).removeO().expand()
    ref=np.convolve([float(fac.coeff(e,i)) for i in range(4)],kernels[122])[:4]
    assert max(abs(ref-cross['crossings'][name]))<1.e-8
    out={}
    sums={n:np.zeros(5) for n in kernels}
    for key,row in rows.items():
        tag=row['tag_inside']
        weights={k:sp.sympify(v) for k,v in row['coefficients'].items()}
        avg12=volume[tag]*sum(float(v.subs(d,12))*masters[k]['value'] for k,v in weights.items())
        error=abs(volume[tag])*sum(abs(float(v.subs(d,12)))*masters[k]['se'] for k,v in weights.items())
        sample=test['groups'][key]
        assert abs(sample['raw']-avg12)<5*(sample['raw_se']+error), (key,sample,avg12)
        if tag:
            subst={sp.Symbol('z'+str(i)):sp.zeta(i) for i in range(2,9)}
            inner={int(i):sp.sympify(v).subs(subst) for i,v in row['series'].items()}
            assert min(inner)>=-3 and max(inner)==1
            values=[float(inner.get(i,0)) for i in range(-3,2)]
            for n in kernels:
                ans=np.convolve(values,kernels[n])[:5]
                sums[n]+=ans
            b4={i-4:str(t) for i,t in enumerate(ans)}
        else:
            _,result=expand({k:simple*v for k,v in weights.items()})
            assert min(result)>=-4
            b4={i:str(result.get(i,0)) for i in range(-4,1)}
            for vals in sums.values():
                vals+=np.array([float(result.get(i,0)) for i in range(-4,1)])
        out[key]=dict(index=row['index'],average12=avg12,master_se_bound12=error,B4=b4)
    print(sums)
    assert all(np.allclose(x,sums[168],rtol=1e-7,atol=1e-6) for x in sums.values())
    result=dict(unit_kernel=kernels,groups=out,grid_sums={n:x.tolist() for n,x in sums.items()},B4=sums[168].tolist())
    (work/'integrated.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    assert __debug__
    mp.mp.dps=40
    integrate(Path(sys.argv[1]))
