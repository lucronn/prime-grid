"""Difference, ratio and progression reuse on small integer models."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearruns import segments


def label(b, p):
    return (1+(b << p))**2-2


def structure(p):
    values = [label(b, p) for b in range(1, 33)]
    gaps = Counter(x-y for x, y in permutations(values, 2))
    ratios = Counter(Fraction(x-y, x-z) for x, y, z in permutations(values, 3))
    repeated = [sum(v-1 for v in freq.values()) for freq in (gaps, ratios)]
    assert (repeated == [0, 0]) == (p == 26)
    print("exponent, gap and ratio repeats", p, repeated)
    if p == 26:
        subset = values[:8]
        tests = 0
        for n in range(1, 9):
            for offsets in combinations(subset, n):
                coeff = Counter(x+d for x in subset for d in offsets)
                singletons = sum(v == 1 for v in coeff.values())
                assert singletons == n*(len(subset)-n+1)
                tests += 1
        print("sharp translated supports", tests)


def runs():
    stats = Counter()
    mod = 101
    for n in (9, 16, 32):
        for c in range(mod):
            for a in range(mod):
                pieces = list(segments(n, a, c, mod))
                _, h, _, delta, _ = pieces[0]
                def length(u):
                    return 1+16*(5+6*u)

                actual = {}
                tails = set()
                residues = set()
                step = 96*delta
                for i, hop, u, change, size in pieces:
                    assert hop == h and change == delta
                    base = length(u)
                    if step:
                        residue = base % abs(step)
                        assert -base % abs(step) not in residues
                        if residue in residues:
                            stats["shared residue"] += 1
                            assert abs(delta) <= 2*h
                        residues.add(residue)
                    # Each tail uses its original weight and its translated index.
                    for j in range(size+2):
                        value = base**2-2+2*base*step*j+step**2*j*j
                        assert value == length(u+j*delta)**2-2
                        tag = pow(3, i+j*h, 257)
                        if j >= size:
                            t = j-size
                            assert value == (base+size*step+t*step)**2-2
                            assert tag == pow(3, i+size*h, 257)*pow(3, t*h, 257) % 257
                            tails.add(value)
                            stats["tail terms"] += 1
                            continue
                        actual[i+j*h] = value, tag
                expected = {i: (length((a+i*c) % mod)**2-2, pow(3, i, 257)) for i in range(n)}
                assert actual == expected
                assert bool(tails.intersection(v for v, _ in expected.values())) == (c == 0)
                stats["rows"] += 1
                stats["large step"] += abs(delta) > 2*h
                stats["zero step"] += not delta
    assert stats["large step"] and stats["shared residue"]
    print("step and tail controls", dict(stats))


def interpolate(indices, values, position):
    a, b, c = indices
    x, y, z = values
    scale = (b-a)*(c-a)*(c-b)
    value = (x*(position-b)*(position-c)*(c-b)
             -y*(position-a)*(position-c)*(c-a)
             +z*(position-a)*(position-b)*(b-a))
    return value//scale if value % scale == 0 else None


def quadratics():
    trials = matched = 0
    for a in (0, 50):
        for c in (1, 2, 17, 33, 50, 51, 100):
            row = [(a+c*i) % 101 for i in range(7)]
            labels = [label(5+6*u, 26) for u in row]
            inverse = {value: i for i, value in enumerate(labels)}
            for indices in combinations(range(5), 3):
                for slots in permutations(range(7), 3):
                    trials += 1
                    values = [labels[i] for i in slots]
                    rest = [(j, inverse[value]) for j in range(indices[-1]+1, 7)
                            if (value := interpolate(indices, values, j)) in inverse]
                    for (j, i), (k, t) in combinations(rest, 2):
                        if len(set(slots+(i, t))) < 5:
                            continue
                        for u, v in zip(indices, slots):
                            assert (j-u)*(row[t]-row[v]) == (k-u)*(row[i]-row[v])
                            assert (j-u)*(t-v) == (k-u)*(i-v)
                        matched += 1
    assert matched
    indices = (0, 1, 2, 4)
    source = [2*j*j-7*j+10 for j in indices]
    targets = [label(5+6*u, 26) for u in source]
    assert interpolate(indices[:3], targets[:3], 4) == targets[3]
    assert source[0]+source[2] != 2*source[1]
    print("quadratic fits, five-point matches, four-point control", trials, matched, source)


if __name__ == "__main__":
    structure(26)
    structure(1)
    runs()
    quadratics()
