"""Check a block of attainable degrees and a point-evaluation ambiguity."""

from fractions import Fraction
from math import factorial, gcd, isqrt, prod
from time import process_time

from flint import nmod_mat, nmod_poly

from proth_eta_erasure import EXPONENT, LIMIT, PRIME, UPPER, trial_support, verified_tile


def bounds():
    # The tail and rounding error in the elementary rough-value sieve.
    assert UPPER == 2**30 and PRIME < UPPER
    assert sum(Fraction(7, 10)**j/factorial(j) for j in range(5)) > 2
    assert 3*30*Fraction(7, 10) == 63
    assert 63**512*2**512 < factorial(512)
    assert 512*(4*UPPER)**511 == 2**16_361
    assert 2**(32_760-90)-2**(32_760-512) > 2**16_361
    assert 2**(32_768-5)//6 >= 2**32_760

    shift = (EXPONENT+2)//3
    low = shift+32_768
    high = EXPONENT//2-3
    assert 3*shift >= EXPONENT
    assert 2*(high+1) <= EXPONENT-5
    assert 2**27 < 3*LIMIT and 16*3*LIMIT < 15*2**28
    assert (low, high, high-low+1) == (110_763_704, 166_096_400, 55_332_697)
    stop = (EXPONENT+29)//2
    assert EXPONENT+27-stop > 32_768
    assert stop-32_768 == 166_063_650
    print("High degrees", low, "through", high, "off-graph rank", stop-32_768)

    a, t = 1_073_743_397, 40_543_234
    assert (a, t) in verified_tile(trial_support())
    assert a >> 25 == 32 and a % 3 == 2
    h = 2+3*t
    assert UPPER*(h+1) < 3*LIMIT*a < 2*UPPER*h
    print("Degree-27 pair", a, t)


def floor_log_ratio(a, b):
    if a >= b:
        return (a//b).bit_length()-1
    return -((b-1)//a).bit_length()


def small_graph():
    m, bits, p = 33, 8, 17
    w = 1 << m
    cap = 3*w*(32*(1 << bits)//33)
    y = 1 << (bits+4)
    rough = prod(q for q in range(2, y) if all(q % d for d in range(2, isqrt(q)+1)))
    support = {}
    edges = []
    rows, cols = [], []
    for i in range(bits+4, (m+bits+3)//2):
        start = 1 << i
        stop = start+start//32
        candidates = [a for a in range(start+1, stop, 2) if a % 3 == 2 and gcd(a, rough) == 1]
        rows.append(start)
        assert candidates
        cols.append(next(b for b in range(cap//(2*start)+1, cap//start+1)
                         if b % 6 == 1 and gcd(b, rough) == 1))
        for a in candidates:
            b = pow(a, -1, w)
            if b <= y or b % 3 != 1 or gcd(b, rough) != 1:
                continue
            e = bits+1-floor_log_ratio(cap, start*b)
            assert e == i+bits+1-floor_log_ratio(cap, b)
            assert e >= 1 and (e <= bits+1) == (start*b <= cap)
            edges.append((a, b, e, start*b <= cap))
            support[e] = a, b
    mask = [[int(0 <= bits+1-floor_log_ratio(cap, a*b) <= bits+1)
             for b in cols] for a in rows]
    assert nmod_mat(mask, p).rank() == len(rows)
    assert set(support) == set(range(9, 22))
    for j in (0, 1, 13):
        polynomial = [0]*22
        for a, b, e, keep in edges:
            polynomial[e] += pow(a*b, j, p)
        expected = sum(pow(a*b, j, p) for a, b, e, keep in edges if keep)
        assert (sum(polynomial[:10])-expected) % p == 0

    # Degree 9 plus 12 higher degrees can hide from 10 base-field points
    # and a point of degree two. Assign the coefficients to actual edges.
    z = nmod_poly([0, 1], p)
    quadratic = z*z-3
    assert pow(3, (p-1)//2, p) == p-1
    hidden = quadratic.left_shift(9)
    for x in range(1, 11):
        hidden *= z-x
    assert all(hidden(x) == 0 for x in range(11)) and (hidden % quadratic).is_zero()
    assert hidden.degree() == 21 and hidden[9] != 0
    weights = {a: int(hidden[e]) for e, (a, b) in support.items()}
    rebuilt = [0]*22
    for a, b, e, keep in edges:
        rebuilt[e] += weights.get(a, 0)
    assert nmod_poly(rebuilt, p) == hidden
    assert sum(weights.get(a, 0) for a, b, e, keep in edges if keep) % p == hidden[9]
    print("Small rough edges", len(edges), "degrees", sorted(support), "hidden sum", int(hidden[9]))


if __name__ == "__main__":
    start = process_time()
    bounds()
    small_graph()
    print("CPU seconds", round(process_time()-start, 3))
