#!/usr/bin/env python3
"""Derive all pure-colour weights of ordered four-exchange graphs with Wolfram 15."""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[4] / 'results/lean/n4lo_cf4'
KERNEL = os.environ.get('WOLFRAM_KERNEL', '/home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel')
BASIS = ['CF^4', 'CF^3 CA', 'CF^2 CA^2', 'CF CA^3', 'dF4.dA4/NF']

# The two strands of a generator have indices i and nxt[i]. For SO(n) the
# second term is a twisted ribbon rather than an SU(n) singlet subtraction.
WL = r'''
$HistoryLength=0;
check[x_, msg_] := If[!TrueQ[x], Print["FAIL ",msg]; Exit[1]];
check[Floor[$VersionNumber]==15,$Version];
words=Import["words.json","RawJSON"];
c8=RotateLeft[Range[8]];
c44=Join[RotateLeft[Range[4]], RotateLeft[Range[5,8]]];
flow[w_, nxt_] := Module[{pairs,terms, i,j,k,l, ss, z, loops, vectors},
  pairs=GatherBy[Range[8],w[[#]]&];
  terms=Table[
    {i,k}=pair; {j,l}=nxt[[pair]];
    {{{i,l},{j,k}}, {{i,j},{k,l}}, {{i,k},{j,l}}}, {pair,pairs}];
  vectors=Table[
    Sum[
      z=Flatten[MapThread[Part,{terms,1+t ss}],1];
      loops=Length[ConnectedComponents[Graph[Range[8],UndirectedEdge@@@z]]];
      (-1)^Total[ss] n^(loops-1-If[t==1,Total[ss],0]), {ss,Tuples[{0,1},4]}],
    {t,2}];
  Expand[vectors/16]];
(* Symmetrize the second fundamental trace. The first may stay ordered. *)
ff=Factor[Mean[flow[Join[Range[4],{1},#],c44]& /@ Permutations[Range[2,4]]]];
cf={(n^2-1)/(2 n),(n-1)/2}; ca={n,n-2}; tf={1/2,1};
fa=Factor[{2 n,n-8} ff + {6,3} tf^2 cf (cf-ca/6)];
check[Together[fa[[1]]-(n^2-1)(n^2+6)/48]===0,fa];
basis={cf^4,cf^3 ca,cf^2 ca^2,cf ca^3,fa};
vec[p_] := Flatten[PadRight[CoefficientList[Expand[16 n^4 #],n],9]& /@ p];
m=Transpose[vec /@ basis];
ranks=MatrixRank /@ {Take[m,9],Take[m,-9],m};
check[ranks=={4,4,5}, ranks];
left=LinearSolve[Transpose[m].m, Transpose[m]];
check[left.m===IdentityMatrix[5],"left inverse"];
fmt[x_] := ToString[x,InputForm];
solve[word_] := Module[{v,b},
  v=flow[Characters[word],c8]; b=left.vec[v];
  check[(Together /@ (v-b.basis))==={0,0},word];
  b];
(* Independent system of universal Lie-algebra relations. *)
relations=Import["relations.json","RawJSON"];
coeff=AssociationMap[solve,words];
a=relations[[All,1;;Length[words]]]; rhs=relations[[All,Length[words]+1;;]];
check[24 a.Values[coeff]===rhs,"universal equations"];
r=MatrixRank[a];
check[r==105,"universal rank"];
report=<|"universal_rank"->r, "relations"->Length[a],"ranks"->ranks, "dF4_dF4_per_NF"->(fmt /@ ff),
         "dF4_dA4_per_NF"->(fmt /@ fa), "words"->Map[(fmt /@ #)&,coeff]|>;
check[Export["table.json",report,"RawJSON"]=="table.json","export"];
'''


def solve(words):
    with TemporaryDirectory() as tmp:
        p = Path(tmp)
        (p/'words.json').write_text(json.dumps(words))
        (p/'relations.json').write_text(json.dumps(relations(words)))
        (p/'derive.wls').write_text(WL)
        subprocess.run([KERNEL, '-noprompt', '-script', str(p/'derive.wls')], cwd=p,
                       env=dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                                MKL_NUM_THREADS='1'), check=True)
        return json.loads((p/'table.json').read_bytes())


def canon(word):
    lookup = dict(zip(dict.fromkeys(word), 'abcd'))
    return ''.join(map(lookup.get, word))


def encode(p):
    labels = {v:k for k, pair in enumerate(p['chords']) for v in pair}
    assert sorted(labels)==sorted(set(range(10)) - {0,p['j']}) and len(p['chords'])==4
    return canon([labels[i] for i in sorted(labels)])


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b,strict=True))


def relations(words):
    # Form rows for exact Wolfram verification, including a 24-scaled RHS.
    index = {w:i for i,w in enumerate(words)}
    rows = set()
    def row(terms, rhs=(0,0,0,0,0)):
        a = [0]*len(words)
        for word,c in terms:
            a[index[canon(word)]]+=c
        if any(a):
            rows.add(tuple(a)+rhs)
    for w in words:
        row([(w,1),(w[1:]+w[0],-1)])
        for i in range(8):
            s = w[i:]+w[:i]
            a,b = s[:2]
            rest = s[2:]
            if a==b:
                continue
            if rest.index(b)<rest.index(a):
                a,b = b,a
            u,v = rest.split(a)
            # tr([a,b] U a V b W) = tr(a U [b,a] V b W)
            row([(a+b+rest,1),(b+a+rest,-1),(a+u+b+a+v,-1),(a+u+a+b+v,1)])
    # aa = CF and aba = (CF - CA/2)b, with repeated a summed.
    for w,r in [('aabbccdd',(24,0,0,0,0)), ('aabbcdcd',(24,-12,0,0,0)),
                ('aabcbdcd',(24,-24,6,0,0)), ('abacbdcd',(24,-36,18,-3,0)),
                ('ababcdcd',(24,-24,6,0,0))]:
        row([(w,1)],r)
    # Six times dF.dA/NF as a sum of trace words of four commutators.
    terms = []
    for others in permutations(['bc','cd','da']):
        for signs in product([1,-1],repeat=4):
            w=''.join(pair[::sign] for pair,sign in zip(('ab',*others),signs))
            terms.append((w,(-1)**signs.count(-1)))
    row(terms,(0,0,0,0,144))
    return sorted(rows)


def crossing(chords):
    return sum(a<c<b<d or c<a<d<b for (a,b),(c,d) in combinations(chords,2))


def fmt(row):
    return list(map(str,row))


def build():
    hashes = {}
    def read(name, expected=None):
        data = (ROOT/name).read_bytes()
        hashes[name] = sha256(data).hexdigest()
        if expected is not None:
            assert hashes[name] == expected
        return json.loads(data)

    prev = read('reuse/chord.json')
    def linked(name):
        return read(name,prev['inputs'][name])

    parents = linked('census/registry.json')['parents']
    routing = linked('families/registry.json')['parents']
    reps = linked('census/feynman.json')['representatives']
    skeleton = linked('dressed/skeleton.json')['groups']
    words = {k:encode(p) for k,p in parents.items()}
    assert len(words)==945 and Counter(words.values())==dict.fromkeys(set(words.values()),9)
    assert len(set(words.values()))==105
    algebra = solve(sorted(set(words.values())))
    table = {k:tuple(map(Fraction,row)) for k,row in algebra['words'].items()}
    assert all(table[canon(w[::-1])]==v for w,v in table.items())
    by_parent = {k:table[w] for k,w in words.items()}
    assert set(by_parent)==set(prev['parent_crossings'])
    for k,p in parents.items():
        assert all(p[v]==routing[k][v] for v in ('chords','j'))
        assert (p['raw_sign'],p['symmetry_factor'],p['relative_weight'])==('-','1',1)
        assert by_parent[k][0]==1
        assert -2*by_parent[k][1]==crossing(p['chords'])==prev['parent_crossings'][k]
    orbit = {}
    marks = set()
    for sid,g in reps.items():
        orbit[sid] = by_parent[sid.split(':')[0]]
        assert len(g['members'])==g['multiplicity']
        for member in g['members']:
            p,m = member.split(':')
            assert member not in marks and parents[p]['marks'][m]['representative']==sid
            assert by_parent[p]==orbit[sid]
            marks.add(member)
    assert Counter(m.split(':')[0] for m in marks)==dict.fromkeys(parents,22)

    stats = {}
    seen = set()
    by_family = defaultdict(lambda:defaultdict(dict))
    for rank,groups in skeleton.items():
        mixed, count, n = [], Counter(), Counter()
        for i,g in enumerate(groups):
            weights = g['weights']
            assert seen.isdisjoint(weights)
            seen.update(weights)
            if len({orbit[s] for s in weights})>1:
                mixed.append(i)
            for s,w in weights.items():
                assert w==reps[s]['multiplicity']
                for j,c in enumerate(orbit[s]):
                    if c:
                        count[j]+=w
                        n[j]+=1
                if rank=='4':
                    fid = routing[s.split(':')[0]]['family']
                    by_family[fid][orbit[s]][s]=w
        stats[rank]=dict(nonzero_marks=[count[i] for i in range(5)],
            nonzero_reps=[n[i] for i in range(5)], mixed_group_ids=mixed)
        assert count[1]==prev['ranks'][rank]['nonzero_ordered']
    assert seen==set(reps) and set(by_family)==set(prev['four']) and len(by_family)==63

    four = {}
    for fid,classes in by_family.items():
        old = prev['four'][fid]
        assert {str(int(-2*r[1])):sum(ws.values()) for r,ws in classes.items()}==old['marks_by_crossings']
        base, = [r for r in classes if -2*r[1]==old['base']]
        result = dict(base=fmt(base))
        if len(classes)>1:
            delta, = [r for r in classes if r!=base]
            assert classes[delta]==old['correction_reps']
            assert sha256((ROOT/'reuse'/old['input']).read_bytes()).hexdigest()==old['sha256']
            result.update(delta=fmt(sub(delta,base)), correction_input=old['input'])
        else:
            assert 'correction_reps' not in old
        four[fid] = result
    summary = dict(nonzero_families=[sum(any(v[i] for v in c) for c in by_family.values())
                                     for i in range(5)],
                   mixed_families=[sum(len({v[i] for v in c})>1 for c in by_family.values())
                                   for i in range(5)])
    assert sum(len(c)>1 for c in by_family.values())==4

    subset = linked('dressed3/subset.json')
    shapes,folds = {},{}
    for k,idx in subset['shapes'].items():
        v, = {orbit[r] for i in idx for r in skeleton['3'][i]['weights']}
        assert -2*v[1]==prev['three']['shape_crossings'][k]
        shapes[k]=v
    for filename,digest in subset['inputs'].items():
        keys = read('dressed3/'+filename,digest)['shapes']
        fid = Path(filename).stem
        old = prev['three']['folds'][fid]
        base, = {shapes[k] for k in keys if -2*shapes[k][1]==old['base']}
        delta = {k:fmt(sub(shapes[k],base)) for k in keys if shapes[k]!=base}
        assert set(delta)==set(old['delta'])
        folds[fid]=dict(base=fmt(base),delta=delta)
    hist = Counter(by_parent.values())
    return dict(basis=BASIS, algebra=algebra, parent_word=words, inputs=hashes,
        hist=[dict(weights=fmt(row),parents=hist[row]) for row in sorted(hist,reverse=True)],
        by_rank=stats, four=four, four_counts=summary, three=folds,
        scope='Bare nonsinglet four-exchange term. Multiply signed source sums with existing multiplicities by these weights. No other topologies included.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    json.dump(build(),sys.stdout,sort_keys=True,indent=1)
    print()
