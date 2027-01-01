"""Seven-dimensional scrambled Sobol integration of the 45 finite terms."""
import ctypes
from pathlib import Path
import sys
import json
import numpy as np
from scipy.stats import qmc

def estimate(lib,power,seed):
    integrate=ctypes.CDLL(str(lib.resolve())).integrate
    vector=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    integrate.argtypes=[vector,ctypes.c_size_t,vector]
    integrate.restype=None
    gen=qmc.Sobol(7, scramble=True,bits=50,seed=seed)
    n=2**min(15,power)
    result=np.zeros(15)
    value=np.zeros(15)
    for _ in range(2**power//n):
        pts=gen.random(n)+2.**-51  # use centers of the 50-bit cells
        integrate(pts,n,value)
        result+=value
    return result/(2**power//n)

if __name__=='__main__':
    assert __debug__
    lib,power,first,last=sys.argv[1:]
    for i in range(int(first),int(last)):
        result=estimate(Path(lib),int(power),i)
        assert np.all(np.isfinite(result))
        print(json.dumps([i,int(power),*result]),flush=True)
