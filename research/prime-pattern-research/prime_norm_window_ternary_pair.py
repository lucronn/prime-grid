"""Exact miniature of the symmetric ternary norm and its aggregate line rank."""

from collections import Counter
from math import isqrt

from quadratic_line_radius_strip_ternary_line import log_interval, positive


def signed_pairs(n):
    """Take one sign per absolute coordinate and one order per pair."""
    assert n % 24 == 13
    radius = isqrt(2*n)
    for u in range(1-3*((radius+1)//3), radius+1, 3):
        square = 2*n-u*u
        v = isqrt(square)
        if v*v == square:
            if v % 3 == 2:
                v = -v
            assert v % 3 == 1 and u % 2 and v % 2 and abs(u) != abs(v)
            if u < v:
                yield u, v


def symmetric(n):
    return sum(1 for _ in signed_pairs(n)) % 2


def children(n, q, i, j):
    """Lift one oriented pair, removing transposes only at a fixed pair."""
    carry, rem = divmod(2*n-i*i-j*j, q)
    assert not rem and i % 3 == j % 3 == 1
    for a in range(3):
        b = (2*carry-a) % 3
        if i != j or a <= b:
            yield i+q*a, j+q*b


def clipped(n, stats):
    """Lift until each signed interval contains at most one point per class."""
    radius = isqrt(2*n)

    def visit(q, i, j):
        u = (i+radius) % q-radius
        v = (j+radius) % q-radius
        if u > radius or v > radius:
            stats["empty"] += 1
            return 0
        if q > 2*radius:
            stats["leaves"] += 1
            return int(i != j and u*u+v*v == 2*n)
        stats["fixed" if i == j else "distinct"] += 1
        return sum(visit(3*q, x, y) for x, y in children(n, q, i, j))

    return visit(3, 1, 1)


def involution(n, q):
    roots = {j*j % q: j for j in range(1, q, 3)}
    assert len(roots) == q//3
    mates = {i: roots[(2*n-i*i) % q] for i in range(1, q, 3)}
    assert all(mates[j] == i for i, j in mates.items())
    fixed, = (i for i, j in mates.items() if i == j)
    return mates, fixed


def turns(mates, fixed, q, start, length):
    """Count distinct unordered integer pairs, charging the shorter residual arc."""
    m, r = divmod(length, q)
    edges = (q//3-1)//2
    total = m*m*edges+m*(m-1)//2
    complement = 2*r > q
    if complement:
        start += r
        r = q-r
    small = {(start+i) % q for i in range(r) if (start+i) % 3 == 1}
    pairs = sum(i < mates[i] and mates[i] in small for i in small)
    if complement:
        pairs += edges-len(small)+(fixed in small)
        return total+m*(q//3-len(small))+pairs
    return total+m*len(small)+pairs


def binary_rank(rows):
    pivots = {}
    for mask in rows:
        while mask:
            index = mask.bit_length()
            if index not in pivots:
                pivots[index] = mask
                break
            mask ^= pivots[index]
    return len(pivots)


def fourier_support(rows, q, stats):
    """Direct evaluation at powers of a primitive root modulo Phi_q over F2."""
    sites = [(a, b) for b, mask in enumerate(rows) for a in range(q) if mask >> a & 1]
    size = q//3
    high_mask = (1 << size)-1
    support = []
    for alpha in range(1, q, 3):
        mask = 0
        for beta in range(1, q, 3):
            word = 0
            for a, b in sites:
                word ^= 1 << ((a*alpha+b*beta) % q)
            upper = (word >> (2*size)) & high_mask
            word ^= upper ^ (upper << size) ^ (upper << (2*size))
            if word:
                mask |= 1 << (beta//3)
            stats["direct Fourier"] += 1
        support.append(mask)
    return support


def aggregate(n, q, mates, stats):
    """Orient each nonfixed edge by the first half of the powers of four."""
    half = (q//3-1)//2
    powers = [pow(4, i, q) for i in range(half+1)]
    slopes = set(powers[1:])
    lines = {}
    for i, j in mates.items():
        slope = j*pow(i, -1, q) % q
        if i == j or slope not in slopes:
            continue
        assert pow(slope, -1, q) not in slopes
        offset = ((2*n-i*i-j*j)//q)*pow(2*i, -1, q) % q
        lines[slope] = offset
    assert len(lines) == len(slopes) == half
    # The primitive Fourier support in both diagonal sign blocks is triangular.
    for i, alpha in enumerate(powers[:-1]):
        inverse = pow(alpha, -1, q)
        for j, beta in enumerate(powers[1:]):
            assert (beta*inverse % q in lines) == (i <= j)
            assert -beta*inverse % q not in lines
            stats["frequency pairs"] += 1
    rows = [0]*q
    for slope, offset in lines.items():
        for b in range(q):
            rows[b] ^= 1 << ((offset-slope*b) % q)
    # Independently reconstruct the matrix from all high-precision roots.
    direct = [0]*q
    alternate = [0]*q
    polarized = [0]*q
    full, _ = involution(n, q*q)
    for u, v in full.items():
        a, i = divmod(u, q)
        b, j = divmod(v, q)
        if j*pow(i, -1, q) % q in slopes:
            direct[b] ^= 1 << a
        if i < j:
            alternate[b] ^= 1 << a
        if i != j:
            polarized[b] ^= 1 << a
    assert direct == rows
    rank = binary_rank(rows)
    assert rank >= 2*half
    alt_rank = binary_rank(alternate)
    polar_rank = binary_rank(polarized)
    assert alt_rank**2 >= half and polar_rank**2 >= 2*half
    if q <= 27:
        support = fourier_support(alternate, q, stats)
        polar = fourier_support(polarized, q, stats)
        for i, mask in enumerate(support):
            transpose = sum(((row >> i) & 1) << j for j, row in enumerate(support))
            assert not mask & transpose
            assert mask ^ transpose == polar[i] == ((1 << (q//3))-1) ^ (1 << i)
        assert half <= binary_rank(support) <= alt_rank**2
        assert binary_rank(polar) == 2*half
    stats["matrices"] += 1
    return rank, alt_rank, polar_rank


def pair_controls():
    stats = Counter()
    for n in range(13, 25_001, 24):
        expected = positive(n, 4)
        pairs = list(signed_pairs(n))
        assert len(pairs) == expected == clipped(n, stats)
        assert symmetric(n) == expected % 2
        recovered = set()
        for u, v in pairs:
            x, z = abs(u+v)//2, abs(u-v)//2
            if not x % 2:
                x, z = z, x
            assert x % 2 and z % 4 == 2 and x*x+z*z == n
            recovered.add((x, z//2))
            stats["same low nine"] += (u-v) % 9 == 0
        assert len(recovered) == expected
        stats["pairs"] += expected
        stats["labels"] += 1
    assert stats["same low nine"] and stats["empty"]
    print("signed pairs", dict(stats))


def block_controls():
    stats = Counter()
    minima = {}
    for q in (3, 9, 27, 81, 243):
        for n in range(13, 501, 24):
            mates, fixed = involution(n, q)
            for depth in (1, 2, 3):
                width = 3**depth
                high, _ = involution(n, q*width)
                counts = Counter()
                for x, y in high.items():
                    if x < y:
                        counts[tuple(sorted((x % q, y % q)))] += 1
                for i, j in mates.items():
                    if i <= j:
                        assert counts[i, j] == (width if i != j else (width-1)//2)
                        stats["blocks"] += 1
                        if depth == 1:
                            lifts = list(children(n, q, i, j))
                            assert len(lifts) == (3 if i != j else 2)
                            assert all(high[x] == y for x, y in lifts)
                            stats["child pairs"] += len(lifts)
            for start in (-q-2, -1, fixed, q+2):
                for length in (0, 1, q//2, q//2+1, q-1, q, q+1, 3*q-1, 4*q+2):
                    values = range(start+(1-start) % 3, start+length, 3)
                    direct = sum((2*n-i*i-j*j) % q == 0
                                 for i in values for j in range(i+3, start+length, 3))
                    assert turns(mates, fixed, q, start, length) == direct
                    stats["intervals"] += 1
            if q > 3:
                ranks = aggregate(n, q, mates, stats)
                minima[q] = tuple(map(min, minima.get(q, ranks), ranks))
    print("cylinders", dict(stats), "minimum ranks", minima)


def fixed_controls():
    stats = Counter()
    for g, d in ((81, 3), (729, 9), (6561, 81)):
        radius = isqrt(32*g)
        labels = range(8*g+1+4*d, 16*g, 8*d)
        assert len(labels) == g//d
        for q in (3, 9, 27, 81, 243):
            shifts = Counter()
            for n in labels:
                for u, v in signed_pairs(n):
                    shift, rem = divmod(u-v, q)
                    if not rem:
                        shifts[shift] += 1
                        stats["fixed sites"] += 1
                        assert abs(shift)*q <= 2*radius
                stats["slot checks"] += 1
            assert len(shifts) <= 4*radius//q+1
            assert max(shifts.values(), default=0) <= 2*radius//d+1
            stats["shift groups"] += len(shifts)
    assert stats["fixed sites"]
    print("fixed exclusion", dict(stats))


def physical():
    k = 52_397_582
    assert 4*k == 209_590_327+1 and 2*k <= 2*69_863_310
    low3, high3 = log_interval(2)
    low2, high2 = log_interval(3)
    # The slack in log2(q/3) absorbs the subtraction of one.
    assert 128*((k-1)*low3-83_048_201*high2) > 1
    assert (k-1)*high3 < 83_048_202*low2
    assert 209_590_327 > 2*max(k, 69_863_450)+10
    assert (4*6+1)*(2*6+1) < 2**9
    assert 28+9-83_048_202 == -83_048_165
    print("log2(q/3)", float((k-1)*low3/high2))


if __name__ == "__main__":
    physical()
    pair_controls()
    block_controls()
    fixed_controls()
