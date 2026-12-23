"""Directed arithmetic and finite controls for the truncated prime screen."""

from bisect import bisect_left
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, gcd, isqrt, prod


K_BITS = 166_096_420
SLOTS = 5_352_000
V_LO = F(".03240017066179")
FLOOR = F(".50394147014")
GOAL = F(".502")
H = F(1, 2**24)
ETA = F(1, 2**100)


def log_two_interval():
    terms = 24
    lower = sum(F(2, (2*j + 1) * 3**(2*j + 1)) for j in range(terms))
    upper = lower + F(2, (2*terms + 1) * 3**(2*terms + 1)) * F(9, 8)
    return lower, upper


LOG_LO, LOG_HI = log_two_interval()


def upper(b, average=False):
    saving = F(".49999") if average else 0
    axis_length = b * LOG_HI + 3 * H - saving
    weight = (K_BITS - b) * (K_BITS + b - 27) * LOG_LO**2
    return (1 + F(1, 2**38)) * axis_length / (V_LO * weight) + F(1, 2**100)


def decimal_out(value, places, up):
    scaled = value * 10**places
    rounded = -(-scaled // 1) if up else scaled // 1
    whole, fraction = divmod(rounded, 10**places)
    return f"{whole}.{fraction:0{places}d}"


def costs():
    widths = (2_676_000, 1_338_000, 1_338_000)
    unit = F(".2811038975") / 2**21
    pair = F(".0790194197") / 2**42
    empty = prod(1 - n * unit + comb(n, 2) * pair for n in widths)
    base = 1 - empty - F(".000020731") - F(".002002") - F(1, 2**60)
    assert sum(widths) == SLOTS and base > FLOOR
    print("base lower", decimal_out(base, 15, False))
    low, high = 14, 225_000
    assert FLOOR - SLOTS * upper(low) > GOAL > FLOOR - SLOTS * upper(high)
    while high - low > 1:
        mid = (low + high) // 2
        if FLOOR - SLOTS * upper(mid) >= GOAL:
            low = mid
        else:
            high = mid
    for b in (14, 100_000, 200_000, low, high, 225_000):
        risk = upper(b)
        cost = SLOTS * risk
        print(b, decimal_out(risk, 23, True), decimal_out(cost, 16, True),
              decimal_out(FLOOR - cost, 16, False), K_BITS - b - 95)
    # Additional refinement from each slot's upper endpoint.
    for n in widths:
        assert F(n, 2**26) < 1 and F(255, 256) + F(n, 2**88) < 1
        assert n < 2**22 and (1 - (1 + 22 * LOG_HI) / n) / 2 > F(".49999")
    for b in (14, 100_000, 200_000, high, high + 1):
        cost = SLOTS * upper(b, average=True)
        print("averaged", b, decimal_out(cost, 16, True),
              decimal_out(FLOOR - cost, 16, False))
    assert FLOOR - SLOTS * upper(high, average=True) > GOAL
    assert FLOOR - SLOTS * upper(high + 1, average=True) < GOAL
    assert F(49, 100) * 2**28 > K_BITS * LOG_HI
    assert 320 * 10**9 * 8 * 31_557_600 < 2**67


def constants():
    assert F(69, 100) < LOG_LO < LOG_HI < F(70, 100)
    assert K_BITS > 3 * 225_000
    assert (K_BITS - 225_000) * LOG_LO > 2**26
    assert 225_000 * LOG_HI / H + 2 < 2**42
    assert F(1, 2**29) + 4 * H + 4 * ETA < 5 * H
    assert 6 * 2**42 < 2**45
    # Split the Mellin integral at |t| = 2/h.
    assert F(4 * 18 + 4 * 19, 3) < 64
    assert 26 * LOG_HI < 19 and 25 * LOG_HI + F(4, 2**25) < 18
    assert 36 * 2**56 * (4 * 2**27 + 64) + 6 * 2**28 < 2**92
    assert 36 * 2**56 * 4 < 2**66
    scale = F(1, 2**26)
    head = 1 + 102 * scale
    assert head**2 < 2
    assert F(2, 3) * (head**2 + 2 * head * scale + 2 * scale**2) < 2
    assert 2 * 92 + 102 + 1 + 45 - 400 - 52 == -120
    assert 8 * ETA * 2**58 == F(1, 2**39)
    assert ((1 + F(1, 2**39) + F(1, 2**440)) *
            (1 + F(1, 2**478))) < 1 + F(1, 2**38)
    print("analytic constants passed")


def tents():
    def cdf(x):
        if x <= -1:
            return F(0)
        if x <= 0:
            return (1 + x)**2 / 2
        if x <= 1:
            return 1 - (1 - x)**2 / 2
        return F(1)

    wrong = 0
    for i in range(-48, 129):
        t = F(i, 16)
        full = sum(max(0, 1 - abs(t - j)) for j in range(-4, 10))
        clipped = sum(max(0, 1 - abs(t - j)) for j in range(6))
        assert full == 1 and 0 <= clipped <= 1
        if 0 <= t <= 5:
            assert clipped == 1
        window = cdf(t + 1) - cdf(t - 6)
        assert 0 <= window <= 1
        if 0 <= t <= 5:
            assert window == 1
            wrong += cdf(t) - cdf(t - 5) < 1
        if t <= -2 or t >= 7:
            assert window == 0
    assert wrong > 0
    print("tent positions, omitted shoulder failures", 177, wrong)


def primes_through(limit):
    flags = bytearray([1]) * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if flags[p]:
            flags[p*p::p] = bytes((limit - p*p) // p + 1)
    return [p for p in range(2, limit + 1) if flags[p]]


def finite_projection(histogram, target):
    # Unit group modulo 3360. Accumulate exact characters as polynomials
    # in a primitive 24th root, then reduce modulo X^8 - X^4 + 1.
    exponents = {(-1)**a * 5**b % 32: (a, b) for a in range(2) for b in range(8)}
    log5 = {2**j % 5: j for j in range(4)}
    log7 = {3**j % 7: j for j in range(6)}
    characters = list(product(range(2), range(8), range(2), range(4), range(6)))
    polynomial = [0] * 24
    for residue, count in histogram.items():
        u = residue * pow(target, -1, 3360) % 3360
        assert gcd(u, 3360) == 1
        a, b = exponents[u % 32]
        c, d, e = u % 3 - 1, log5[u % 5], log7[u % 7]
        for i, j, k, ell, r in characters:
            power = (12*a*i + 3*b*j + 12*c*k + 6*d*ell + 4*e*r) % 24
            polynomial[power] += count
    principal = sum(histogram.values())
    polynomial[0] -= principal
    for i in reversed(range(8, 24)):
        polynomial[i - 4] += polynomial[i]
        polynomial[i - 8] -= polynomial[i]
    expected = len(characters) * histogram[target] - principal
    assert polynomial[:8] == [expected] + [0] * 7
    print("characters, occupied classes, principal, remainder, projected",
          len(characters), len(histogram), principal, polynomial[0], histogram[target])


def progression():
    modulus, target = 3360, 2047
    k, b = 12, 3
    limit = 2**(k - b)
    first = 2**23 + (target - 2**23) % modulus
    stop = first + 128 * modulus
    assert stop < 2**(2*k) < limit**3
    primes = primes_through(2**(k + b))
    screen = [p for p in primes if p <= limit]
    check = [p for p in primes if p <= 2**k]
    labels = set(range(first, stop, modulus))
    survivors = {n for n in labels if all(n % p for p in screen)}
    exact = {n for n in labels if all(n % p for p in check)}
    assert exact <= survivors
    histogram = Counter()
    ordered = Counter()
    both = Counter()
    for p in primes:
        if p <= limit:
            continue
        left = bisect_left(primes, max(limit + 1, (first + p - 1) // p))
        right = bisect_left(primes, (stop + p - 1) // p)
        for q in primes[left:right]:
            n = p * q
            assert first <= n < stop
            if p <= 2**k:
                histogram[n % modulus] += 1
            if n % modulus == target:
                both[n] += 1
                if p < q:
                    ordered[n] += 1
    assert ordered == Counter(survivors - exact) and len(ordered) > 0
    assert both == ordered + ordered
    assert histogram[target] >= sum(ordered.values())
    print("toy first, stop, raw, survivors, primes, missed, two orders",
          first, stop, len(labels), len(survivors), len(exact), len(ordered), sum(both.values()))
    finite_projection(histogram, target)

    # This constructed triple is rejected by the prime screen. A shortened
    # signed divisor sum drops 29*43 and reports a nonzero mark.
    p, q, r = 29, 43, 13121
    assert all(t in primes for t in (p, q, r))
    assert p*q*r % modulus == target and q <= limit < p*q < r
    assert p*q*r < 2**(2*k) and p % 7 == q % 7 == 1
    values = ((1, 1), (p, -1), (q, -1), (p*q, 1))
    marks = [sum(sign for d, sign in values if d <= cap)**2 % 6 for cap in (limit, p*q)]
    assert marks == [1, 0]
    print("truncated and complete marks", marks)


if __name__ == "__main__":
    constants()
    costs()
    tents()
    progression()
