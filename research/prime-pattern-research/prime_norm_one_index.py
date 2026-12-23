"""One changed Euler index, truncated circle reads and worst-projection checks."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations
from math import comb, isqrt
from operator import xor

from overlap_check import factor
from prime_norm_deleted_pairs import WIDTH, columns, tag_power
from prime_norm_half_rounds import L, PAIR, U, V
from prime_norm_shared_phase import net
from primitive import divide, multiply
from structure import primes_through


P = (2**23+1)//3
Q = 2**22
EXTRA_ERROR = F(".004")


def reciprocal_factor(half, order):
    """Sparse reciprocal search with the exact order and the Rabin tests."""
    d = 2*half
    primes = [p for p, _ in factor(order, primes_through(isqrt(order)))]
    for count in range(half):
        for taps in combinations(range(1, half), count):
            f = 1+(1 << half)+(1 << d)+sum((1 << i)+(1 << (d-i)) for i in taps)
            if tag_power(order, f) != 1 or any(tag_power(order//p, f) == 1 for p in primes):
                continue
            assert tag_power(2**d, f) == 2
            for p, _ in factor(d, primes_through(isqrt(d))):
                a, b = f, tag_power(2**(d//p), f) ^ 2
                while b:
                    a, b = b, divide(a, b)[1]
                if a != 1:
                    break
            else:
                return f
    raise AssertionError("no reciprocal factor")


def series(poly, numerator, length):
    result = numerator
    for j in range(length):
        if result >> j & 1:
            result ^= (poly ^ 1) << j
    return result & ((1 << length)-1)


def verify_basis(poly, length):
    degree = poly.bit_length()-1
    tape = series(poly, 1, length)
    expected = columns(poly, length)
    for t, word in enumerate(expected):
        recovered = reduce(xor, (poly >> (degree-j) for j in range(min(degree, t+1))
                                 if tape >> (t-j) & 1), 0)
        assert word == recovered


def lift_losses(repeated, m):
    period = 1 << (m-2).bit_length()
    base, rem = divmod(repeated, period)
    return sum(max(0, (base+(j < rem))**2-1) for j in range(period))


def folded_net(n, p, m):
    assert p <= n < 2*p
    lost = lift_losses(n-p, m)
    return net(n, 2, 2)-EXTRA_ERROR-(2-n*U/L)*lost*PAIR/L**2


def folds():
    cases = lost = collisions = 0
    for half, period in ((2, 5), (3, 9), (4, 17), (5, 11)):
        f = reciprocal_factor(half, period)
        for m in (2, 3, 4):
            poly = multiply(f, (5, 15, 17)[m-2])
            verify_basis(poly, 2*period)
            tags = columns(poly, 2*period-1)
            for n in range(period, 2*period):
                active = tags[:n]
                assert len(set(active)) == n and 0 not in active
                pairs = {a ^ b for a, b in combinations(active, 2)}
                assert 0 not in pairs and not pairs.intersection(active)
                missing = comb(n, 2)-len(pairs)
                assert missing == lift_losses(n-period, m)
                cases += 1
                lost += missing
                low = columns(f, n)
                collisions += n-len(set(low))
    assert lost and collisions
    print("fold cases, missed pairs, singletons without lift", cases, lost, collisions)
    for half, period, m in ((23, P, 2), (21, L+1, 3), (21, L+1, 4)):
        f = reciprocal_factor(half, period)
        poly = multiply(f, (5, 15, 17)[m-2])
        verify_basis(poly, 170)
        term = tag_power(period, poly) ^ 1
        rem = 1
        for _ in range(m):
            rem = divide(multiply(rem, term), poly)[1]
        assert not rem
        assert all(tag_power(t, poly) != tag_power(t+period, poly)
                   for t in (0, 1, WIDTH-period-1))
        full = folded_net(WIDTH, period, m)
        assert full > F(".51")
        print("fold", half, hex(f), hex(poly), period, m, lift_losses(WIDTH-period, m), float(full))
    # The first differences of the m=2 cubic are decreasing on [P+1, WIDTH].
    def value(n):
        return folded_net(n, P, 2)

    assert value(P) < F(".5") < value(WIDTH)
    for j in (P+1, WIDTH-2):
        assert value(j)+value(j+2) < 2*value(j+1)
    lo, hi = P+1, WIDTH
    while lo < hi:
        mid = (lo+hi)//2
        if value(mid+1) > value(mid):
            lo = mid+1
        else:
            hi = mid
    assert value(lo-1) < value(lo) > value(lo+1)
    print("best m=2", lo, float(value(lo)))


def random_numerator():
    f = reciprocal_factor(2, 5)
    poly = multiply(f, f)
    length, bits = 9, 4
    outcomes = [series(poly, h, length) for h in range(256)]
    checked = 0
    for size in range(1, 5):
        for ages in combinations(range(bits-1, length), size):
            hist = Counter(reduce(xor, ((t >> (age-bits+1)) % 2**bits for age in ages))
                           for t in outcomes)
            assert len(hist) == 2**bits and set(hist.values()) == {16}
            checked += 1
    assert len({t & 1 for t in outcomes}) == 2 < 2**bits
    print("numerator", checked, "uniform differences", len(outcomes), "seeds")
    n = WIDTH
    usable = n-43
    p = F(1, 2**44)
    endpoint = 2*43*V/L
    singleton = 2*usable**2*V/L*p
    pair_error = (usable+1+F(comb(usable, 2)-1, 2))*p
    mean = n*U/L
    pairs = n*(n-1)*PAIR/L**2
    price = endpoint+singleton+(2-mean)*pair_error*pairs/2
    result = net(n, 2, 2)-EXTRA_ERROR-price
    assert result > F(".518")
    print("44 random", *(float(x) for x in (endpoint, singleton, pair_error, price, result)))


def additive_fourier(support, size):
    return [sum((-1)**((s & t).bit_count() & 1) for t in support) for s in range(size)]


def verify_projection():
    for half in (2, 4):
        q = 2**half
        size = q*q
        modulus = reciprocal_factor(half, q+1)
        circle = set(columns(modulus, q+1))
        pairs = {x ^ y for x, y in combinations(circle, 2)}
        assert len(pairs) == comb(q+1, 2) and not pairs.intersection(circle)
        fourier = additive_fourier(circle, size)
        pair_transform = additive_fourier(pairs, size)
        assert all(2*y == x*x-len(circle) for x, y in zip(fourier, pair_transform))
        assert sum(x**4 for x in fourier) == size*(3*(q+1)**2-2*(q+1))
        worst = 0
        for z in range(1, size):
            overlap = sum((x ^ z) in pairs for x in pairs)
            # In a polynomial basis the dual action is transposed. Check in primal space.
            orbit = {divide(multiply(z, tag), modulus)[1] for tag in circle}
            assert all(sum((x ^ shift) in pairs for x in pairs) == overlap for shift in orbit)
            assert overlap*size <= len(pairs)**2+max(fourier[1:])*len(pairs)*(size-len(pairs))//(q+1)
            quotient = lambda t: min(t, t ^ z)
            reserved = {quotient(x) for x in circle | {0}}
            surviving = {quotient(x) for x in pairs}-reserved
            assert len(circle)+1-len(reserved) <= 1
            assert len(pairs)-len(surviving) <= overlap//2+q+2
            worst = max(worst, overlap)
        print("all projection shifts", half, size-1, worst)


def deterministic():
    q, g, n = Q, Q+1, WIDTH
    f = reciprocal_factor(22, g)
    verify_basis(f, 256)
    # Bound the largest orbit transform using both available moments.
    second = q*q-q-1
    fourth = 2*q**3-2*q**2-3*q-1
    assert fourth*g == q*q*(3*g*g-2*g)-g**4
    k = 92_705
    assert k*k*(q-1) > second
    assert k**4*(q-2)+(second-k*k)**2 > fourth*(q-2)
    assert k % 4 == g % 4 == 1
    top = k-4
    hits = comb(g, 2)
    overlap = (hits**2*g+top*hits*(q*q-hits))//(g*q*q)
    lost = overlap//2+g+1
    debit = V/L+lost*PAIR/L**2
    result = net(n, 2, 2)-EXTRA_ERROR-(2-n*U/L)*debit
    weak = net(n, 2, 2)-EXTRA_ERROR-(2-n*U/L)*comb(n, 2)*PAIR/L**2
    assert weak < F(".50") < F(".51") < result
    print("43 fixed", hex(f), top, overlap, lost, float(debit), float(result), float(weak))
    for reads in (86, 88, 90, 92, 96):
        times = []
        for ms in range(2):
            path = 546_863_877*F(".0066899224")+761_534_917*F(ms, 1000)
            free = 290*86400-10800-60-F(2*n, 1000)-4-2*path
            times.append(float(free/(reads*3600)))
        print("coefficients", reads, *times)


if __name__ == "__main__":
    folds()
    random_numerator()
    verify_projection()
    deterministic()
