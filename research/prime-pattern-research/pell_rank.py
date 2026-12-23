"""Affine continuations and high words of the unfiltered map in pell.md."""

from collections import Counter
from math import isqrt

from smooth import row_rank


TARGET = 332_192_807
BOUND = 64


def permutation(modulus):
    """Invert u -> 2u²+u by enumeration on the smaller controls."""
    inverse = [-1]*modulus
    for u in range(modulus):
        residue = (2*u*u+u) % modulus
        assert inverse[residue] == -1
        inverse[residue] = u
    return inverse


def root(b, modulus, inverse):
    square = b*b % modulus
    if inverse is not None:
        return inverse[square]
    # At bit j, adding 2^j toggles exactly that bit modulo 2^(j+1).
    u = 0
    for j in range(modulus.bit_length()-1):
        bit = 1 << j
        if (2*u*u+u-square) & bit:
            u += bit
    assert (2*u*u+u) % modulus == square
    return u


def centered(a, q):
    return (a+q//2) % q - q//2


def norm_check(b, v, c, q):
    """For a fixed high word c, reduce the congruence to small Pell norms."""
    limit = isqrt(q)
    for scale in range(1, limit+1):
        residue = centered(4*scale*c, q)
        if abs(residue) <= limit:
            break
    else:
        raise AssertionError("Dirichlet approximation failed")
    t = centered(scale*c, q)
    a = scale+q*residue
    k, remainder = divmod(scale*(2*v*v-b*b)+a*v+q*t, q*q)
    assert not remainder and k*k <= 25*q
    x, y = 4*scale*v+a, 2*scale*b
    norm = a*a+8*scale*(q*q*k-q*t)
    assert x*x-2*y*y == norm
    assert x*x <= 36*q**3 and y*y <= 4*q**3 and abs(norm) < 64*q**3


def control(n):
    q = 1 << ((n-3)//2)
    modulus = q*q
    upper = isqrt(2*BOUND*modulus)
    inverse = permutation(modulus) if n <= 19 else None
    slopes = []
    high_words = Counter()
    rows = []
    for b in range(q):
        c, v = divmod(root(b, modulus, inverse), q)
        norm_check(b, v, c, q)
        high_words[c] += 1
        slope = 2*b*pow(4*v+1, -1, q) % q
        for other, previous in enumerate(slopes):
            change = slope-previous
            difference = b-other
            assert (change & -change) == 2*(difference & -difference) % q
        slopes.append(slope)
        row = 0
        for x in range((upper-b)//q+1):
            y = (c+slope*x) % q
            assert root(b+q*x, modulus, inverse) == v+q*y
            row |= 1 << (q*x+y)
        rows.append(row)
    assert Counter(slopes) == Counter({s: 2 for s in range(0, q, 2)})
    # At high input x=0 the rows are singletons, one pivot per high word.
    assert row_rank(1 << c for c in high_words.elements()) == len(high_words)
    # At x=0,1 each row is an edge in a simple bipartite graph. A spanning
    # forest gives rank R with at most (R+1)^2/4 edges in the original graph.
    two_slices = [row & ((1 << (2*q))-1) for row in rows]
    assert len(set(two_slices)) == q and all(edge.bit_count() == 2 for edge in two_slices)
    forest = row_rank(two_slices)
    assert (forest+1)**2 >= 4*q
    rank = row_rank(rows)
    assert len(high_words) <= forest <= rank <= q
    print(n, upper+1, q, len(set(slopes)), len(high_words), max(high_words.values()),
          forest, rank)


def target_bounds():
    r = (TARGET-3)//2
    assert 2*r == TARGET-3 and r % 2 == 0
    norm_bits = 3*r+6
    # Each split prime with exponent e gives at most e+1 ideals. Below
    # 2^17 count two and all odd possibilities, above it count multiplicity.
    divisor_bits = (1 << 16)*norm_bits.bit_length() + norm_bits//17
    # Both embeddings are below 2^(4+3r/2). Their product has magnitude
    # at least one. Consecutive unit magnitudes differ by a factor > 2.
    unit_bits = (2*(3*r+10)).bit_length()
    # |k| <= 5 sqrt(Q), including the possible zero norm.
    carry_bits = r//2+4
    rank_bits = r-divisor_bits-unit_bits-carry_bits
    assert (divisor_bits, unit_bits, rank_bits) == (31_211_674, 30, 51_836_493)
    print("target exponents: slopes, ideals, unit choices, carries, one-slice rank",
          r-1, divisor_bits, unit_bits, carry_bits, rank_bits)
    print("two-slice rank at least 2^%d - 1" % (r//2+1))


if __name__ == "__main__":
    print("n, affine checks, prefixes, slopes, high words, max multiplicity, "
          "two-slice rank, binary rank")
    for exponent in range(9, 26, 2):
        control(exponent)
    target_bounds()
