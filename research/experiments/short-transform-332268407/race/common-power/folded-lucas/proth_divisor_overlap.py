"""Bound the size of deterministic binary readers for one power-map coefficient."""

from itertools import combinations, combinations_with_replacement
from math import comb

from flint import nmod_mat, nmod_poly

from proth_divisor_order import M, family


def parameters(e, k, length):
    """Independence and vanishing bounds for a simplex of exponent vectors."""
    t = comb(length+k, k)
    a = 1+(e*length-1-(k-1)*comb(t-1, 2))//(t-1)
    assert a > 0 and (t-1)*(a-1)+(k-1)*comb(t-1, 2) < e*length
    low, high = 0, t
    while high-low > 1:
        d = (low+high)//2
        if a*d+(k-1)*comb(d, 2) < a*t:
            low = d
        else:
            high = d
    assert low > 0
    return a, low


def sizes(e, hits, k, length, a, d, bits):
    overlap = (a-1+e*length)//d
    divisor = (k-1)*overlap
    states = (hits-overlap+divisor-1)//divisor
    return overlap, states, (states+bits-1)//bits


def rank_check(r, e, shifts, length):
    """Construct the actual integer monomial matrix over the small prime field."""
    k = len(shifts)
    a, d = parameters(e, k, length)
    degree = a-1+e*length
    assert degree < r and d < r
    factors = [nmod_poly([shift, 1], r)**e for shift in shifts]
    rows = []
    for count in range(length+1):
        for indices in combinations_with_replacement(range(k), count):
            term = nmod_poly([1], r)
            for i in indices:
                term *= factors[i]
            coeff = term.coeffs()
            for j in range(a):
                rows.append([0]*j+coeff+[0]*(degree+1-j-len(coeff)))
    rank = nmod_mat(rows, r).rank()
    assert rank == len(rows) == a*comb(length+k, k)
    h = {x for x in range(1, r) if pow(x, e, r) == 1}
    common = sum(all((x+c) % r in h for c in shifts) for x in h)
    assert len(h) == e and common <= degree//d
    print("Field, order, rank, common, upper:", r, e, rank, common, degree//d)


def small_checks():
    rank_check(193, 64, (0, 2, 12), 2)
    rank_check(769, 192, (0, 474, 341, 674), 2)
    rank_check(3329, 256, (0, 2143, 2017), 3)
    r = 193
    group = {x for x in range(1, r) if pow(x, 64, r) == 1}
    shifted = [sum(1 << x for x in group if (x+j) % r in group) for j in range(1, r)]
    maximum = max((a & b).bit_count() for a, b in combinations(shifted, 2))
    assert maximum == 11
    print("Exhaustive shift triples including zero, maximum:", comb(r-1, 2), maximum)


def main():
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    small_checks()
    anchors = family()[:2]
    for s, k, length in ((0, 12, 204), (46, 16, 287), (58, 17, 310),
                         (116, 22, 413), (118, 22, 427)):
        a, d = parameters(1 << (124+s), k, length)
        for p in anchors:
            e = p << s
            assert max(a-1+e*length, d).bit_length() < M
            hits = (p-1) << s
            if s == 118:
                hits //= 2
            overlap, states, width = sizes(e, hits, k, length, a, d, M+3225)
            if s == 46:
                assert states > 24*10**21
                assert states > 8*10**12*365*86400
            if s == 58:
                assert states > 1 << 80
            if s >= 116:
                assert width > 1 << 80
            print("s, k, length, overlap upper, states lower, peak lower:",
                  s, k, length, overlap, states, width)


if __name__ == "__main__":
    main()
