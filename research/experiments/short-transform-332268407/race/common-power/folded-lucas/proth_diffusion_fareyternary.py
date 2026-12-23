"""Three-triangular parity reduced to two binary products for an entire batch."""

from math import isqrt, prod
from random import Random
from time import process_time

from flint import ctx, fmpz, nmod_poly

from proth_diffusion_fareypool import FIRST, SIZE, U


def triangular(t):
    return t*(t+1)//2


def pentagonal(t):
    return t*(3*t+1)//2


def support(limit):
    """Two factor pairs for the raw parity. The order within each is immaterial."""
    length = isqrt(limit)+1
    tri = {triangular(t) for t in range(2*length) if triangular(t) <= limit}
    squares = {a*a for a in range(1, length)}
    odd = {pentagonal(j) for j in range(-length, length+1)
           if j % 2 and pentagonal(j) <= limit}
    even = {2*pentagonal(j) for j in range(-length, length+1)
            if 2*pentagonal(j) <= limit}
    return tri, squares, odd, even


def group(ks, words, left, right):
    """One constant term, with a packed binary vector as the coefficient."""
    value = 0
    for k, word in zip(ks, words, strict=True):
        if word:
            for e in left:
                if k-e in right:
                    value ^= word
    return value


def translation(ks, words, left, right):
    """Reverse the batch first, then extract the common coefficient."""
    final = max(ks)
    shifted = {}
    for k, word in zip(ks, words, strict=True):
        for e in left:
            if e <= k:
                j = final-k+e
                shifted[j] = shifted.get(j, 0) ^ word
    result = 0
    for e in right:
        result ^= shifted.get(final-e, 0)
    return result


def bit_by_factors(n):
    return (prod(e+1 for _, e in fmpz(n).factor())//2) % 2


def triangular_checks(limit=8192):
    def series(indices, bound, modulus):
        coeffs = [0]*(bound+1)
        for i in indices:
            coeffs[i] = 1
        return nmod_poly(coeffs, modulus)

    inputs = support(limit)
    psi = series(support(3*limit)[0], 3*limit, 4)
    first = psi**3
    tri, squares, odd, even = [series(s, limit, 2) for s in inputs]
    a, b = tri*squares, odd*even
    total = prime = false_hits = mismatch_raw = 0
    for k in range(2, limit+1, 3):
        n = 8*k+1
        actual = bit_by_factors(n)
        assert int(first[3*k]) == 2*actual
        assert int(a[k]) == int(b[k]) == actual
        primality = bool(fmpz(n).is_prime())
        primitive = 0
        for d in range(1, isqrt(n)+1, 2):
            if n % (d*d) == 0 and fmpz(d).moebius_mu():
                primitive ^= int(a[(n//(d*d)-1)//8])
        assert primitive == (len(fmpz(n).factor()) == 1)
        total += 1
        prime += primality
        false_hits += actual and not primality
        mismatch_raw += actual != primitive
    print("k checked, prime, raw composite, primitive changes",
          total, prime, false_hits, mismatch_raw)
    assert bit_by_factors(425) == 1
    assert bit_by_factors(17**3) == 0


def group_checks():
    rng = Random(2026121781)
    checks = 0
    for u in (1, 2, 3, 4):
        ks = [29*(s << (u-1))**2 for s in range(1, 62, 6)]
        tri, squares, odd, even = support(max(ks))
        bits = [bit_by_factors(8*k+1) for k in ks]
        for _ in range(8):
            codes = [rng.getrandbits(18) for k in ks]
            expected = 0
            for bit, word in zip(bits, codes):
                if bit:
                    expected ^= word
            assert group(ks, codes, squares, tri) == expected
            assert group(ks, codes, odd, even) == expected
            assert translation(ks, codes, even, odd) == expected
            assert translation(ks, codes, tri, squares) == expected
            checks += 1
    print("18-bit batches checked via both multiplication orders", checks)


def supports_at_cut(width):
    yield {pentagonal(2*j+1) for j in range(width, 2*width)}
    yield {2*pentagonal(j) for j in range(width, 2*width, 2)}
    yield {triangular(j) for j in range(2*width, 3*width)}
    yield {j*j for j in range(width+1, 2*width, 2)}


def rank_checks():
    minors = 0
    for log_width in range(4, 11):
        width = 1 << log_width
        period = (8*width)**2
        tri, squares, odd, even = support(period-1)
        for sparse, subset, target in zip((odd, even, tri, squares), supports_at_cut(width),
                                          (width, width//2, width, width//8), strict=True):
            assert subset <= sparse
            columns = {}
            for n in sparse:
                high, low = divmod(n, width)
                columns.setdefault(high, set()).add(low)
            lows = set()
            for n in subset:
                high, low = divmod(n, width)
                assert columns[high] == {low}
                lows.add(low)
            assert len(lows) == target
            minors += 1
    print("Identity minors", minors)


def disjoint_checks():
    # C=64 dominates sqrt(29)*7. The two test labels have multipliers 1 and 7.
    r = 22
    # Check the proof's valuation logic without enumerating target-scale supports.
    cases = 0
    for h in (r, U-1):
        c = 6 if h == r else 32
        assert 29*(7 if h == r else FIRST+6*(SIZE-1))**2 < 1 << (2*c)
        assert h > 3*c+2 and h > c+4
        for t in range(h-c-1, h):
            assert 2*t > h+c
            cases += 1
    # Brute force all four rows at smaller scales using the actual zero-triangle rule.
    for r in range(8, 12):
        period = 4**r
        ks = [29*s*s*period for s in (1, 7)]
        for row, values in enumerate(support(max(ks))):
            if row == 1:
                # Remove only squares that cannot leave a positive triangle at either label.
                cutoff = 1 << (isqrt(2*max(ks))+1).bit_length()
                values = {v for v in values if v % cutoff}
            left, right = ({v-k for v in values if v <= k} for k in ks)
            assert left.isdisjoint(right)
            cases += 1
    print("Valuation ranges and disjoint translations", cases)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    triangular_checks()
    group_checks()
    rank_checks()
    disjoint_checks()
    print("Internal CPU", process_time()-start)
