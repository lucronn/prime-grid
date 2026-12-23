"""Check necessary short projections for linear decoders of the prime-test transform."""
from functools import cache
from itertools import combinations
from math import factorial, gcd
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

import numpy as np
from flint import nmod_mat
from gmpy2 import iroot

from gfn_discovery_byte_shared import BASE, FIELDS, RADIUS, allowed, staged
from gfn_discovery_tiles_fields import root

HERE = Path(__file__).resolve().parent
EXPONENTS = range(1, 16, 2)


def threshold(q, d, r):
    volume = factorial(r)*q**(r-d)
    radius = int(iroot(volume, r)[0])
    assert radius**r <= volume < (radius+1)**r and radius < q
    return RADIUS*radius


def centered(x, q):
    return (x+q//2) % q-q//2


def filter_word(pool, factor, q, cap):
    """Keep inputs whose image fits at all four byte positions."""
    for _ in range(4):
        residues = pool*factor % q
        pool = pool[(residues <= cap) | (residues >= q-cap)]
        if not len(pool):
            break
        factor = BASE*factor % q
    return pool


def check_single(q, rho, cap):
    """Start with the top shift, lifting each nearest multiple to a short interval."""
    top = BASE**3
    last = (top+1)*cap//q
    count = 0
    for start in range(0, last+1, 1 << 14):
        multiples = np.arange(start, min(start+(1 << 14), last+1), dtype=np.int64)*q
        low = np.maximum(1, (multiples-cap+top-1)//top)
        high = np.minimum(cap, (multiples+cap)//top)
        # Discard the whole interval if either intermediate shift misses it.
        for shift in (BASE, BASE**2):
            valid = (low*shift-cap+q-1)//q <= (high*shift+cap)//q
            low, high = low[valid], high[valid]
        widths = high-low+1
        index = np.cumsum(widths)
        if not len(index):
            continue
        words = np.repeat(low-index+widths, widths)+np.arange(index[-1])
        for shift in (BASE, BASE**2):
            words = words[abs(centered(words*shift, q)) <= cap]
        for e in (4, 2, 6, 1, 3, 5, 7):
            words = filter_word(words, pow(rho, e, q), q, cap)
            if not len(words):
                break
        count += len(words)
    return count


def directions(q, rho, a, b, i):
    """Express every word as a multiple of word 0 plus a multiple of word i."""
    row1 = [pow(rho, j*a, q) for j in range(8)]
    row2 = [pow(rho, j*b, q) for j in range(8)]
    inv = pow(row2[i]-row1[i], -1, q)
    return [((u*row2[i]-v*row1[i])*inv % q, (v-u)*inv % q) for u, v in zip(row1, row2, strict=True)]


def split_by_parity(pool, multiplier, q, cap):
    # Each of the two signed combinations must be divisible by 2
    # as an ordinary integer, since its absolute value is bounded by 2*cap.
    reduced = filter_word(pool, multiplier, q, 2*cap)
    parity = np.zeros(len(reduced), dtype=np.uint8)
    for j in range(4):
        value = centered(reduced*(multiplier*BASE**j % q), q)
        parity += ((value & 1) << j).astype(np.uint8)
    return [reduced[parity == i] for i in range(16)]


def anchored(q, rho, a, b, cap, pool):
    period = 16//gcd(16, b-a)
    if period < 8:
        coefficients = directions(q, rho, a, b, 1)
        powers = [pow(rho, a*j, q) for j in range(period, 8, period)]
        candidates = pool
        for factor in powers:
            candidates = filter_word(candidates, factor, q, cap)
        return coefficients, [candidates]

    coefficients = directions(q, rho, a, b, 4)
    x, y = coefficients[2]
    u, v = coefficients[6]
    assert x and (x-y)*(x+y) % q == 0
    assert (x-u)*(x+u) % q == 0 and (x*v+y*u) % q == 0
    assert 4*cap < q
    return coefficients, split_by_parity(pool, 2*x % q, q, cap)


def check_pair(q, rho, a, b, cap, pool):
    coefficients, buckets = anchored(q, rho, a, b, cap, pool)
    passed = 0
    # Test odd words early. Check every byte of each remaining pair exactly.
    for values in buckets:
        for first in range(0, len(values), 128):
            part = values[first:first+128]
            left = np.repeat(part, len(values))
            right = np.tile(values, len(part))
            for i in (1, 3, 5, 7, 2, 6, 0, 4):
                if not len(left):
                    break
                u, v = coefficients[i]
                # Both coordinates lie in the original pool and already fit.
                if (u, v) in ((1, 0), (0, 1)):
                    continue
                z = (u*left+v*right) % q
                for j in range(4):
                    accept = (z <= cap) | (z >= q-cap)
                    left, right = left[accept], right[accept]
                    if not len(left):
                        break
                    if j < 3:
                        z = BASE*z[accept] % q
            passed += len(left)
    return sum(map(len, buckets)), sum(len(b)**2 for b in buckets), passed-1


def representative(a, b):
    ratio = b*pow(a, -1, 16) % 16
    return min(ratio, pow(ratio, -1, 16))


def orbit(subset):
    return min(tuple(sorted(i*a % 16 for a in subset)) for i in EXPONENTS)


def recurrence(q, rho, subset):
    """Ascending coefficients of the polynomial with the requested roots."""
    coeff = [1]
    for a in subset:
        x = pow(rho, a, q)
        coeff = [(u-x*v) % q for u, v in zip([0]+coeff, coeff+[0], strict=True)]
    assert coeff[-1] == 1
    return [int(centered(u, q)) for u in coeff]


def matches(left, right):
    """Positions of all equalities, including repeated values on either side."""
    order = np.argsort(left)
    values = left[order]
    # When probing millions of values most residues have no match.
    if len(right) > 100_000:
        mask = (1 << 21)-1
        present = np.zeros(mask+1, dtype=bool)
        present[left & mask] = True
        hit = np.flatnonzero(present[right & mask])
    else:
        hit = np.arange(len(right))
    start = values.searchsorted(right[hit])
    end = values.searchsorted(right[hit], side="right")
    keep = start < end
    widths = end[keep]-start[keep]
    offsets = np.cumsum(widths)-widths
    positions = np.repeat(start[keep]-offsets, widths)+np.arange(widths.sum())
    return order[positions], np.repeat(hit[keep], widths)


def missing_counts(q, rho, pool, subsets):
    """Even and odd subsequences each lack the same order-eight frequency."""
    counts = {}
    for m in (1, 3, 5, 7):
        groups = [s for s in subsets if m == next((a for a in (1, 3, 5, 7)
                                                    if a not in {v % 8 for v in s}), None)]
        if not groups:
            continue
        factor = pow(rho, -2*m, q)
        half = np.add.outer(pool, pool*factor).ravel() % q
        i, j = matches(half, -half*pow(factor, 2, q) % q)
        n = len(pool)
        seq = np.array([pool[i//n], pool[i % n], pool[j//n], pool[j % n]])
        # For each absent row, the even and odd parts must cancel.
        spectra = {}
        for a in EXPONENTS:
            powers = np.array([pow(rho, -2*k*a, q) for k in range(4)])
            spectra[a] = (powers @ seq) % q
        assert not spectra[m].any()
        for subset in groups:
            keep = np.ones((len(i),len(i)), dtype=bool)
            for a in EXPONENTS:
                if a in subset or a % 8 == m:
                    continue
                even = spectra[a]
                odd = -pow(rho, -a, q)*even % q
                keep &= even[:, None] == odd
            counts[subset] = int(keep.sum())-1
    return counts


def full_count(q, rho, pool, subset):
    """Five-term recurrence. Compress the two endpoints into their sum or difference."""
    c0, c1, c2, c3, _ = recurrence(q, rho, subset)
    assert abs(c0) == 1
    n = len(pool)
    ends = np.add.outer(c0*pool, pool).ravel()
    sums = np.unique(ends)
    odd = np.add.outer(c1*pool, c3*pool).ravel() % q
    middle = -np.add.outer(sums, c2*pool).ravel() % q
    i, j = matches(odd, middle)
    del odd, middle
    endpoint, choice = matches(ends, sums[j//n])
    words = [pool[endpoint//n], pool[i[choice]//n], pool[j[choice] % n],
             pool[i[choice] % n], pool[endpoint % n]]
    initial = len(endpoint)
    del endpoint, choice, i, j
    for _ in range(3):
        a,b,c,d = words[-4:]
        value = centered(-c0*a-c1*b-c2*c-c3*d, q)
        good = np.isin(value, pool, kind="sort")
        words = [x[good] for x in words[1:]]+[value[good]]
    return len(words[0])-1, initial


def larger_groups(q, rho, d):
    cap = threshold(q, d, 2*d)
    pool = allowed(q, cap)
    subsets = list(combinations(EXPONENTS, d))
    counts = missing_counts(q, rho, pool, subsets)
    full = {}
    for subset in subsets:
        if subset in counts:
            continue
        assert len({x % 8 for x in subset}) == d == 4
        key = orbit(subset)
        if key not in full:
            full[key] = full_count(q, rho, pool, key)
        counts[subset] = full[key][0]
    assert set(counts) == set(subsets)
    print("Group", d, "cap", cap, "pool", len(pool), "all projections", sum(counts.values()), "full", full)
    return counts


def representations(n, length):
    if length == 0:
        if not n:
            yield ()
        return
    first = (n+128) % 256-128
    for v in range(first, 129, 256):
        for tail in representations((n-v)//256, length-1):
            yield (v,*tail)


@cache
def digit_options(q, residue):
    bound = 128*sum(256**j for j in range(4))
    lo = -((bound+residue)//q)
    hi = (bound-residue)//q
    choices = [row for k in range(lo, hi+1) for row in representations(residue+k*q,4)]
    assert choices
    for row in choices:
        assert sum(x*256**i for i,x in enumerate(row))%q == residue
    return tuple(frozenset(values) for values in zip(*choices, strict=True))


def overlaps(q, matrix):
    supports = {}
    for i, row in enumerate(matrix):
        digits = [digit_options(q, m*256**j % q) for m in row for j in range(4)]
        for j, column in enumerate(zip(*digits, strict=True)):
            assert not all(0 in el for el in column)
            supports[i, j] = column
    pairs = []
    for left, right in combinations(supports, 2):
        factors = None
        for a,b in zip(supports[left], supports[right], strict=True):
            if 0 in a and 0 in b:
                continue
            compatible = {u*pow(v, -1, q) % q for u in a for v in b if u and v}
            factors = compatible if factors is None else factors & compatible
            if not factors:
                break
        assert factors is not None
        if factors:
            pairs.append((left, right, factors))
    return pairs


def physical_forward(q, rho):
    return [[pow(rho, e*(j-int(i >= 4)), q) for j in (0,4,1,5,2,6,3,7)]
            for i,e in enumerate((1,9,5,13,3,11,7,15))]


def inverse_controls(q, rho):
    """Give actual bounded projections in the inverse where the forward test is empty."""
    matrix = staged(q, rho)
    cap = threshold(q, 1, 3)
    for row in matrix:
        for start in range(1, 10000001, 100000):
            candidates = np.arange(start, start+100000, dtype=np.int64)
            for value in set(row):
                candidates = filter_word(candidates, value, q, cap)
            if len(candidates):
                break
        assert len(candidates)

    cap = threshold(q, 2, 5)
    words = allowed(q, cap)
    pair_counts = []
    for i in range(0, 8, 2):
        # Cancel the second lane by subtracting a multiple of its paired row.
        scale = matrix[i][4]*pow(matrix[i+1][4], -1, q) % q
        image = [(a-scale*b) % q for a,b in zip(matrix[i], matrix[i+1], strict=True)]
        assert image[0] and not any(image[4:])
        candidates = words[words > 0]
        for entry in image[:4]:
            candidates = filter_word(candidates, entry*pow(image[0], -1, q) % q, q, cap)
        assert len(candidates)
        pair_counts.append(len(candidates))

    cap = threshold(q, 4, 8)
    words = allowed(q, cap)
    # Rows 0, 1, 4, 5 span all values with columns equal up to the indicated signs.
    group = [matrix[i] for i in (0,1,4,5)]
    assert nmod_mat(group,q).rank() == 4
    for row in group:
        assert all((row[j]-sign*row[j+1]) % q == 0 for j,sign in zip((0,2,4,6),(1,-1,1,-1)))
    assert len(words) > 1
    print("Inverse controls, paired projections up to sign", pair_counts, "four-row projections", len(words)**4-1)


def controls():
    q, rho, cap = 17, 3, 4
    # All 256 shifts are identical at 17. Compare full weight enumeration
    # against every reduced row subset, including the missing-frequency code.
    pool = np.arange(-cap,cap+1,dtype=np.int64)
    for d in (2, 3, 4):
        subsets = list(combinations(EXPONENTS,d))
        missing = missing_counts(q, rho, pool, subsets) if d > 2 else {}
        weights = np.indices((q,)*d).reshape(d,-1).T
        positive = 0
        for subset in subsets:
            matrix = np.array([[pow(rho,a*i,q) for i in range(8)] for a in subset])
            expected = (abs(centered(weights @ matrix,q)).max(axis=1) <= cap).sum()-1
            if d == 2:
                result = check_pair(q,rho,*subset,cap,pool)[-1]
            elif subset in missing:
                result = missing[subset]
            else:
                result = full_count(q,rho,pool,subset)[0]
            assert result == expected
            positive += int(result > 0)
        print("Reduced dimension", d, "checked", len(subsets), "positive", positive)
    q = FIELDS[0]
    sample = physical_forward(q,root(q,16))[0]
    found = overlaps(q,[sample,sample])
    assert len(found) == 4 and all(1 in scales for _,_,scales in found)


def binary(folder, stem):
    exe = folder/stem
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror", HERE/(stem+".cpp"),
         "-o", exe], check=True)
    print(check_output([exe,"--self-test"],text=True).strip())
    return exe


def main(folder):
    controls()
    first = binary(folder,"gfn_discovery_byte_projection_check")
    print(check_output([first,"--pair-test"],text=True).strip())
    singles = [tuple(map(int,line.split())) for line in check_output([first],text=True).splitlines()]
    pairs = [tuple(map(int,line.split())) for line in check_output([first,"--pairs"],text=True).splitlines()]
    assert pairs == [(q,a,b,0) for q in FIELDS for a,b in combinations(EXPONENTS,2)]
    fourth = binary(folder,"gfn_discovery_byte_four_check")
    inputs = "".join(f"{q} {root(q,16)} {threshold(q,4,8)}\n" for q in FIELDS)
    replay = check_output([fourth],input=inputs,text=True).splitlines()
    expected = {(q,*s,0) for q in FIELDS for s in combinations(EXPONENTS,4)
                if len({a % 8 for a in s}) == 4}
    assert len(replay) == len(expected) and {tuple(map(int,s.split())) for s in replay} == expected
    for q, single in zip(FIELDS,singles,strict=True):
        rho = root(q,16)
        cap = threshold(q,1,3)
        assert single == (q,rho,cap,0,0,0) and check_single(q,rho,cap) == 0
        pair_cap = threshold(q,2,5)
        pool = allowed(q,pair_cap)
        enlarged = 128*int(iroot(3*factorial(5)*q**3,5)[0])
        print("q",q,"single, pair, weighted pair bounds",cap,pair_cap,enlarged)
        sizes = []
        for b in sorted({representative(a,b) for a,b in combinations(EXPONENTS,2)}):
            size, queries, count = check_pair(q,rho,1,b,pair_cap,pool)
            assert count == 0
            sizes.append((b,size,queries))
            weighted = int(check_output([first,"--pair",*map(str,(q,rho,enlarged,1,b))]))
            assert weighted == 0
        print("Pair classes, retained anchors, tested pairs",sizes)
        for d in (3,4):
            assert all(n == 0 for n in larger_groups(q,rho,d).values())
        inverse_controls(q,rho)
        for matrix in (physical_forward(q,rho),staged(q,rho)):
            assert not overlaps(q,matrix)
        print("Both four-byte decoders have 32 distinct coefficient columns up to scale")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    with TemporaryDirectory() as tmp:
        main(Path(tmp))
