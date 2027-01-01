"""Single-adjoint weights for the DIS generator's one-fermion-line subset.

In tr_F/N_F the C_F^L entry is 1 and the C_F^(L-1) C_A entry is
-1/2 per crossed chord pair. For a gluon the external pair is a chord
too. Averaging its trace gives n_f N_F/N_A = f/C_F, so these are the
same two numerical entries in the gluon basis after stripping f.
Keep quartic traces independent. This omits non-Abelian interaction
graphs, additional fermion loops, subtraction and operator mixing.
"""
from fractions import Fraction
from itertools import combinations_with_replacement


def _crossings(word):
    opened = []
    count = 0
    for tag in word:
        if tag in opened:
            # More recently opened chords still open at this end cross it.
            i = opened.index(tag)
            count += len(opened) - i - 1
            opened.pop(i)
        else:
            opened.append(tag)
    if opened:
        raise ValueError('unpaired generator')
    return count


def _word(row, key, spin):
    _, seq, _, photons = row
    if len(key) != 2 or key[0] not in '1234' or key[1] not in 'qg':
        raise ValueError(key)
    n, closed = int(key[0]), key[1] == 'g'
    labels = tuple(x for x in seq if isinstance(x, int))
    expected = [i for i in range(1+closed, n+1) for _ in range(2)]
    if len(photons) != n-closed or sorted(labels) != expected:
        raise ValueError('inconsistent DIS word and target')
    if not closed:
        return labels
    if spin is None:
        if n == 1:
            return (1,1)
        raise ValueError('gluon insertions have different weights, supply spin from forward.diagrams')
    vertices = tuple(x for x in spin if isinstance(x, str))
    base = tuple(f'b{x}' if isinstance(x,int) else x for x in seq)
    if vertices.count('ext') != 2 or tuple(v for v in vertices if v != 'ext') != base:
        raise ValueError('gluon spin and parent have different vertices')
    return tuple(1 if v == 'ext' else int(v[1:]) for v in vertices if v not in ('mu','nu'))


def weight(row, key, spin=None):
    """Return the coefficient relative to the pure term of this signed diagram."""
    return Fraction(-_crossings(_word(row,key,spin)), 2)


def weights(row, key):
    """Yield one weight per forward.diagrams entry, including coincident gluons."""
    if key.endswith('q'):
        yield weight(row,key)
        return
    _, seq, _, _ = row
    base = tuple(f'b{x}' if isinstance(x,int) else x for x in seq)
    for i,j in combinations_with_replacement(range(len(base)), 2):
        yield weight(row,key,base[:i+1]+('ext',)+base[i+1:j+1]+('ext',)+base[j+1:])


if __name__ == '__main__':
    import json
    import sys
    from pathlib import Path
    here = Path(__file__).resolve()
    sys.path.insert(0, str(here.parents[1]))
    from forward import base, diagrams

    assert __debug__
    assert [_crossings(w) for w in ('aa', 'aabb', 'abba', 'abab', 'abcabc')] == [0,0,0,1,3]
    # The same closed skeleton has adjacent and separated external gluons.
    parent = next(base(2,'g'))
    assert set(weights(parent,'2g')) == {0,Fraction(-1,2)}
    try:
        weight(parent,'2g')
    except ValueError:
        pass
    else:
        raise AssertionError('gluon weight cannot be assigned before insertion')
    report = json.loads((here.parents[5]/'results/lean/n4lo_cf4/reuse/all_chords.json').read_bytes())
    assert report['basis'][:2] == ['CF^4','CF^3 CA']
    table = report['algebra']['words']
    assert len(table) == 105
    for w,entry in table.items():
        assert Fraction(entry[0]) == 1 and Fraction(entry[1]) == Fraction(-_crossings(w),2)
    for tag,counts in [('q',(4,30,296,3530)),('g',(3,30,315,3780))]:
        for n,expected in enumerate(counts,1):
            key = f'{n}{tag}'
            total = nonzero = 0
            for row in base(n,tag):
                spins = diagrams(row[1],row[2],tag=='g')
                for (spin,_), c in zip(spins, weights(row,key), strict=True):
                    assert c == weight(row,key,spin)
                    # Adjacent dummy pairs supply one C_F each for lower orders.
                    word = _word(row,key,spin)
                    lookup = dict(zip(dict.fromkeys(word),'abcd'))
                    padded = ''.join(map(lookup.get,word))+''.join(2*x for x in 'abcd'[n:])
                    assert Fraction(table[padded][1]) == c
                    total += 1
                    nonzero += bool(c)
            assert total == expected
            print(key,nonzero,'of',total,'nonzero')
