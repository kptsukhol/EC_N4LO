"""Generate one deterministic binary coefficient map per virtual word."""
from source import *
from concurrent.futures import ProcessPoolExecutor
import json, gzip, sys, subprocess
import struct, hashlib


def nonzero(word,tree,tag):
    return not ((tree=='JG' or word[0]=='J') and tag==1 or
                (tree=='GJ' or word[-1]=='J') and tag==2)


def buffer(word):
    lines = []
    for tree,tag in JOBS:
        if nonzero(word,tree,tag):
            den=route(word)+route(tree)
            lines.append(f'{word} {tree} {tag} '+' '.join(str(x) for v in den for x in v))
    return ('\n'.join(lines)+'\n').encode()


def rows(word,data):
    off=0
    for tree,tag in JOBS:
        if nonzero(word,tree,tag):
            n,=struct.unpack_from('<I',data,off)
            off+=4
            if not n: continue
            yield tree,tag,memoryview(data)[off:off+8*n]
            off+=8*n
    assert off==len(data)


def work(args):
    wd,word=args
    dest=wd/f'{word}.bin.gz'
    if not dest.exists():
        data=subprocess.run([wd/'trace'],input=buffer(word),stdout=subprocess.PIPE,check=True).stdout
        raw=gzip.compress(data,compresslevel=2,mtime=0)
        dest.with_suffix('.part').write_bytes(raw)
        dest.with_suffix('.part').replace(dest)
    data=gzip.decompress(dest.read_bytes())
    return Counter(tag for t,tag,b in rows(word,data)),len(data),hashlib.sha256(data).hexdigest()


def main(wd,n):
    keep=[w for w in words() if not set(route(w)).intersection(EXTERNAL)]
    assert len(keep)==592
    counts,total,hashes=Counter(),0,{}
    with ProcessPoolExecutor(n) as pool:
        for word,(c,size,h) in zip(keep,pool.map(work,[(wd,w) for w in keep])):
            counts.update(c)
            total+=size
            hashes[word]=h
            if len(hashes)%25==0 or len(hashes)==592:
                print(len(hashes),counts,total,flush=True)
    (wd/'hashes.json').write_text(json.dumps(hashes,indent=1)+'\n')


if __name__=='__main__':
    main(Path(sys.argv[1]).resolve(),int(sys.argv[2]))
