"""Decompose both 3+3 roots into four exactly nested pinches each."""
from collections import Counter
from pathlib import Path
import json
import subprocess
import sys

from reduce import select
from nested import ctx, fmpq_mpoly, driver, KERNEL, pinch, prepare, v, PAIRS


def divide(poly,a,b):
    p,r = pinch(poly,a,b)
    q,r = pinch(r,b,a)
    assert not r and p and q and poly==p*v[PAIRS.index(a)]+q*v[PAIRS.index(b)]
    return [(a,p),(b,q)]


def main(src,work):
    _,g = select(src)
    rows = []
    for key,num in g['three'].items():
        den = Counter(item[1:] for item in key.split(',')[1:])
        for i,p in divide(fmpq_mpoly(num,ctx),'45','46'):
            for j,q in divide(p,'12','13' if '13' in den else '23'):
                assert den[i]==den[j]==1
                rows.append(prepare(den-Counter([i,j]),q))
    assert len(rows)==8
    (work/'input.json').write_text(json.dumps(rows))
    (work/'three.wls').write_text(driver())
    subprocess.run([KERNEL,'-noprompt','-script','three.wls'],cwd=work,check=True)


if __name__=='__main__':
    assert __debug__
    main(*map(Path,sys.argv[1:]))
