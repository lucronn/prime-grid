"""Exact square-radius Gram cosets, both factor orders and signed bins."""

from collections import Counter
from functools import cache
from itertools import product
from math import gcd, isqrt
from time import process_time

from cycle_bit import SQUARE_SECONDS
from quadratic_fraction import four_squares, mul, rotate
from quadratic_gaussian import bilinear, rotation
from quadratic_neighbors import star, two_squares
from quadratic_reverse import norm
from quadratic_single_bounds import M, N
from quadratic_small_gram import add, dot, gram_passes, inner, reconstruct, scale, sigma


UNITS = tuple(four_squares(two_squares(1), 1))
ZERO = (0, 0, 0, 0)


def divide(point, n):
    assert all(x % n == 0 for x in point)
    return tuple(x//n for x in point)


@cache
def divisors(n):
    """One representative of each right-unit class of possible left factors."""
    return [a for a in four_squares(two_squares(n), n)
            if a == min(mul(a, e) for e in UNITS)]


def split(point, left_norm, counts):
    assert norm(point) % left_norm == 0
    assert gcd(left_norm, norm(point)//left_norm) == 1
    for a in divisors(left_norm):
        counts["divisor trials"] += 1
        numerator = mul(star(a), point)
        if all(x % left_norm == 0 for x in numerator):
            b = divide(numerator, left_norm)
            assert mul(a, b) == point
            return a, b
    raise AssertionError((point, left_norm))


def oriented_shell(rows, n):
    """Choose the twice-odd coordinate first and all four signs positive."""
    assert n % 8 == 7
    for point in four_squares(rows, n):
        if point[0] % 4 == 2 and min(point) > 0:
            yield point


def cosets(s, c, counts):
    """Yield (L,U,V,Z) from the norm sphere, independently of lambda."""
    a = c*c-1
    if s == c:
        ell = (1, 0, 0, 0, 0)
        counts["directions"] += 1
        for r in oriented_shell(two_squares(a), a):
            counts["lifts"] += 1
            yield ell, (0,)+r, (-1,)+r, ell
        return

    # The 9/16 pilot has L²=576, U=18V+L, Z=(L-7V)/32.
    assert 4*c == 3*s and s % 64 == 0
    rows = two_squares(576)
    bound = isqrt(576*a)
    modulus = 1152
    inverse = pow(7, -1, 64)
    for first in range(1, 24, 2):
        for tail in oriented_shell(rows, 576-first*first):
            ell = (first,)+tail
            counts["directions"] += 1
            ranges = []
            for i, x in enumerate(ell):
                residue = 18*inverse*(x-(32 if i == 0 else 0))+x
                start = (residue+bound) % modulus-bound
                ranges.append(range(start, bound+1, modulus))
            for u in product(*ranges):
                counts["lifts"] += 1
                if dot(u, ell) != 0 or norm(u) != 576*a:
                    continue
                v = divide(add(u, scale(ell, -1)), 18)
                z = divide(add(ell, scale(v, -7)), 32)
                assert norm(v) == s*s and dot(v, ell) == -32
                assert gram_passes(v, s, 7*s//32) == z
                yield ell, u, v, z
    assert counts["directions"] == 800


def basis(row, ell, k, inverse=False):
    """Right multiplication by B or B*, without normalizing its columns."""
    a, b = row
    v, r = ell[0], ell[1:]
    if inverse:
        r = scale(r, -1)
    return (add(scale(a, k+v), mul(b, star(r))),
            add(scale(b, k+v), scale(mul(a, r), -1)))


def hermitian(v, row):
    a, b = row
    return (add(scale(a, v[0]), mul(b, star(v[1:]))),
            add(mul(a, v[1:]), scale(b, -v[0])))


def rational_coordinate(ell, u, k, h):
    # The off-diagonal of B*H(U)B divided by hK is the norm coordinate x.
    one = (1, 0, 0, 0)
    left = basis((one, ZERO), ell, k, inverse=True)
    right = basis((ZERO, one), ell, k, inverse=True)
    assert inner(hermitian(ell, left), left) == scale(one, h*k)
    assert inner(hermitian(ell, right), right) == scale(one, -h*k)
    assert inner(hermitian(ell, left), right) == ZERO
    numerator = inner(hermitian(u, left), right)
    assert norm(numerator) == h*h*norm(u)
    # Recover every entry of H(U) from the off-diagonal alone.
    first = basis((one, ZERO), ell, k)
    second = basis((ZERO, one), ell, k)
    off = (0,)+numerator
    recovered = (inner(hermitian(off, first), first)[0],)+inner(hermitian(off, first), second)
    assert divide(recovered, h*h) == u
    return numerator


def recover(ell, u, v, z, s, c, counts):
    k = isqrt(norm(ell))
    h = 2*k*(k+ell[0])
    m = 1 if s == c else 32
    kappa = h*m//k
    direction = rational_coordinate(ell, u, k, h)
    left_norm = s+v[0]
    pa, pb = split(v[1:], left_norm, counts)
    qb, qa = split(scale(star(v[1:]), -1), left_norm, counts)
    p, q = (star(pa), pb), (qa, star(qb))
    assert inner(p, q) == ZERO
    point = reconstruct(p, q, z, s, (s*s-c*c)//(2*s))
    a, b = basis(p, ell, k)
    f, d = basis(q, ell, k)
    r, t = c-1, c+1
    assert norm(a) == norm(d) == kappa*r
    assert norm(f) == norm(b) == kappa*t
    num = mul(star(a), b)
    assert scale(num, h*k) == scale(direction, kappa)
    assert num == scale(mul(star(f), d), -1)
    assert scale(point, kappa) == scale(mul(f, star(a)), -1) == mul(d, star(b))

    # Undo the bounded rotations using the two factorizations of lambda.
    q_left, p_bar = split(scale(point, -1), t, counts)
    q_right, p2_bar = split(point, r, counts)
    delta = divide(mul(p_bar, a), r)
    delta2 = divide(mul(p2_bar, b), t)
    assert norm(delta) == norm(delta2) == kappa
    assert mul(q_left, delta) == f and mul(q_right, delta2) == d
    raw = divide(mul(mul(delta, num), star(delta2)), kappa*kappa)
    assert raw == mul(p_bar, star(p2_bar))
    assert raw == scale(mul(star(q_left), q_right), -1)

    # Invert raw with independent unit choices; the labels must agree as a set.
    e, g = split(raw, r, counts)
    e2, g2 = split(scale(raw, -1), t, counts)
    diag_p = mul(star(e), delta), mul(g, delta2)
    diag_q = mul(star(e2), delta), mul(g2, delta2)
    p2, q2 = (tuple(divide(x, h) for x in basis(row, ell, k, inverse=True))
              for row in (diag_p, diag_q))
    assert mul(star(p2[0]), p2[1]) == v[1:]
    assert norm(p2[0]) == left_norm and inner(p2, q2) == ZERO
    other = reconstruct(p2, q2, z, s, (s*s-c*c)//(2*s))
    assert other == scale(mul(star(e2), e), -1)
    assert point in {mul(mul(left, other), right) for left, right in product(UNITS, repeat=2)}
    assert gcd(*point) == gcd(*q_left)*gcd(*p_bar) == gcd(*q_right)*gcd(*p2_bar)
    return point, num, kappa


def magnitudes(point):
    a, b, c, d = point
    return tuple(sorted((abs(bilinear(point)), abs(a*(b+d)-c*(b-d)))))


def signed_bin(point):
    a, b, c, d = point
    z = bilinear(point)
    x = a*a-b*b+c*c-d*d
    y = (b*c-a*d-a*b-c*d)//2
    assert x*x+8*y*y+2*z*z == norm(point)**2
    return z, gcd(*point), gcd(x, y)


def add_orbit_bins(actual, point):
    # Four formal sign choices, each with weight 16 even at coincident labels.
    scalar, twice_i, x, twice_k = rotate(star(point), (0, 0, 1, 0))
    assert scalar == 0 and twice_i % 4 == twice_k % 4 == 2
    for left, right in product((-1, 1), repeat=2):
        i, k = left*twice_i//2, right*twice_k//2
        actual[i+k, gcd(*point), gcd(x, (i-k)//2)] += 16


def replay(t, c):
    s = t//2
    a = c*c-1
    counts = Counter()
    expected = set(four_squares(two_squares(a), a))
    assert len(expected) == 8*sigma(a)
    reference = Counter(map(signed_bin, expected))
    actual = Counter()
    first_error = None
    for ell, u, v, z in cosets(s, c, counts):
        point, numerator, denominator = recover(ell, u, v, z, s, c, counts)
        counts["reduced"] += 1
        counts["fractional x"] += any(x % denominator for x in numerator)
        if magnitudes(numerator) != scale(magnitudes(point), denominator**2):
            counts["wrong magnitudes"] += 1
            if first_error is None:
                first_error = (v, point, magnitudes(point), magnitudes(numerator), denominator**2)
        orbit = {mul(mul(left, point), right) for left, right in product(UNITS, repeat=2)}
        assert len(orbit) == 32
        orbit |= {rotation(w) for w in orbit}
        assert len(orbit) == 64 and orbit <= expected
        expected.difference_update(orbit)
        add_orbit_bins(actual, point)
    assert not expected and actual == reference
    assert counts["reduced"]*64 == 8*sigma(a)
    print("T, C, A", t, c, a, dict(counts))
    print("Signed bins, content bins, points, nonprimitive vectors, nonprimitive pairs",
          len({key[0] for key in actual}), len(actual), sum(actual.values()),
          sum(n for (_, content, _), n in actual.items() if content > 1),
          sum(n for (_, _, content), n in actual.items() if content > 1))
    if first_error is not None:
        print("First differing V, lambda, true pair, numerator pair, denominator", first_error)
    return counts


if __name__ == "__main__":
    start = process_time()
    total = Counter()
    for size in (8, 16, 32, 64):
        total.update(replay(size, size//2))
        assert (3*size//8)**2 % (2*size) != 0
    print("Skipped 9/16 at T=8,16,32,64; first valid T=128")
    total.update(replay(128, 48))
    assert total["fractional x"] and total["wrong magnitudes"]
    print("All controls", dict(total))
    path = (2*N-2)*SQUARE_SECONDS+(2*N-M-1)/1000
    allowance = (365-75)*86400-2*path-2**24/1000
    print("Seconds available for one direction or each of 800", allowance, allowance/800)
    print("CPU seconds", process_time()-start)
