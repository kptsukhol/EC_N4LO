"""Dotted 1->3 basis of arXiv:1910.07522, figures of Sec. 4.2, in fixed.py routing."""
from pathlib import Path
import sys,shutil

basis={
'pa':"""0100101 0011001 1100011 1100101 1100111 2100111 0101001 0101011 1101010
        1011010 1010101 0101111 0111101 1101011 1110101 1101111 1111111 1121111""",
'na':"""0100110 0101001 0101010 0011010 1100101 1100110 1101001 1010110 0101111 0111011
        0111110 1100111 1101101 1110110 1111001 2100111 2101101 1101111 1011111 2101111
        1111111 1121111""",
'nb':"""0110010 1001010 0110100 0101100 1101100 1110010 1101010 1011011 0111110 1110011
        1101110 2110011 1201110 0110101 1100101 1001111 0110111 1101101 1111010 1211010
        1110111 1111110 1111101 1101111 1111011 2111110 1211011 1111111 1211111"""}

if __name__=='__main__':
    src=Path(sys.argv[1])
    work=Path(sys.argv[2])
    shutil.copytree(src/'config',work/'config')
    text=(src/'jobs.yaml').read_text()
    lines=[]
    for line in text.splitlines():
        if any('['+f in line for f in ['pc','pd','pe']):
            continue
        lines.append(line.replace('s: 4','s: 2'))
    (work/'jobs.yaml').write_text('\n'.join(lines)+'\n')
    for f,nus in basis.items():
        (work/f'{f}.txt').write_text(''.join(f+'['+','.join(nu+'00')+']\n' for nu in nus.split()))
