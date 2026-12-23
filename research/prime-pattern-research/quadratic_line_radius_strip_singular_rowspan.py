"""Finite bounds and small controls for recurrences on the actual address row."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, factorial, gcd

from flint import fmpz

from quadratic_line_radius_strip_anchored import marker, symbol
from quadratic_line_radius_strip_cofactor import combine
from quadratic_line_radius_strip_singular_budget import (
    A, EPS, HEIGHT, LEVEL, LOG2_HIGH, LOG2_LOW, MAX_BITS, MIN_BITS, N, SQUARE, Y,
)
from quadratic_line_radius_strip_singular_memory import complexity, consistent
from structure import primes_through


def upper(value, scale=10**24):
    return F(ceil(value*scale), scale)


def rates():
    scale = 2**80
    lo = hi = scale
    for p in primes_through(Y):
        lo = lo*p//(p-1)
        hi = (hi*p+p-2)//(p-1)
    assert lo == 28_360_539_890_937_716_947_481_438
    assert hi == 28_360_539_890_937_716_947_529_227
    lower = F(lo, scale*MAX_BITS)/LOG2_HIGH*(1-EPS)
    higher = F(hi, scale*MIN_BITS)/LOG2_LOW*(1+EPS)
    per_factor = upper(F(hi, scale*LEVEL)/LOG2_LOW)
    small_squares = 48*(F(1, Y**2) + F(1, 210*Y))
    false = 48*(1+EPS)*small_squares/((HEIGHT-120)*LOG2_LOW) + F(1, 2**60) + EPS
    return -upper(-lower), upper(higher), upper(false), per_factor


def campaign(rate):
    return 1-(1-min(upper(rate), 1))**50


def largest(predicate, cap):
    left, right = 0, cap+1
    while right-left > 1:
        mid = (left+right)//2
        if predicate(mid):
            left = mid
        else:
            right = mid
    return left


def joint_bound(t, per_factor):
    # The tuple error must be retained before summing over all choices of t.
    assert 1 + LEVEL*LOG2_HIGH < 2**27
    exponent = HEIGHT-2*LEVEL-54*(t-1)
    assert exponent >= 120
    return factorial(t)*per_factor**t + F(1, 2**exponent)


def estimates():
    low, high, false, factor = rates()
    pair = joint_bound(2, factor)
    mark = high+false
    singleton = low-(N-1)*pair
    print("marginal low high false, pair, singleton", *(float(t) for t in
          (low, high, false, pair, singleton)))

    def odds(d, any_prime=False):
        m = 2*d
        interior = N-m
        good = interior*singleton-N*false
        if any_prime:
            good += comb(interior, 2)*pair
        edge = m*mark
        return good/(edge+good)

    max_fail = largest(lambda m: campaign(m*mark) < F(1, 2), N)
    print("one/either side exclusions", max_fail, max_fail//2, "adjacent caps",
          *(float(campaign(2*d*mark)) for d in (max_fail//2, max_fail//2+1)))
    print("majority thresholds odd, any",
          *(largest(lambda d: odds(d, any_prime) > F(1, 2), N//2-1)
            for any_prime in (False, True)))
    for d in (1024, N//16, N//8, N//4):
        print("span, cap, conditional long odds odd/any", d,
              float(campaign(2*d*mark)), float(odds(d)), float(odds(d, True)))
    for t in (4, 12):
        event = comb(N, t)*joint_bound(t, factor)
        cheap = event + N*false
        d = N//(t+4)
        print("required primes, per-row tail, cyclic cap, open span and cap", t, float(event),
              float(campaign(cheap)), d, float(campaign(cheap+2*d*high)))
    print("arbitrary misses and four earlier mistakes, span cutoff", max_fail//10)
    for ratio in (1, 2):
        b = MAX_BITS-110_730_943-2
        f = MAX_BITS-3
        primary = (2*b+A-1+ratio*(A-1))*SQUARE
        repeat = min(2*f, b+A+1+ratio*(b+A-2))*SQUARE
        planned = (max_fail//2+1)*50
        full = (max_fail+1)*50
        print("price ratio, primary days, extra failures, seed seconds, literal-test years",
              ratio, float(primary/86400), (289*86400-repeat)//primary-1,
              float((289*86400-primary-repeat-F(50*N, 1000))/planned),
              *(float((t*(primary+F(1, 1000))+repeat+75*86400)/(365*86400))
                for t in (planned, full)))


def rank(words):
    pivots = {}
    for row in words:
        while row:
            i = row.bit_length()
            if i not in pivots:
                pivots[i] = row
                break
            row ^= pivots[i]
    return len(pivots)


def check(bits):
    n = len(bits)
    mask = sum(b << i for i, b in enumerate(bits))
    cyclic = rank(((mask << j) | (mask >> (n-j))) & ((1 << n)-1) for j in range(n))
    xor = rank(sum(bits[i ^ j] << i for i in range(n)) for j in range(n))
    # Multiplicity of X+1 from the first live coefficient of W(1+X).
    order = next((j for j in range(n)
                  if sum(bits[i] for i in range(n) if i & j == j) % 2), n)
    assert cyclic == n-order
    assert (cyclic == n) == (xor == n) == (sum(bits) % 2 == 1)
    for seq in (bits, bits[::-1]):
        span = complexity(seq)
        assert consistent(seq, span) and (not span or not consistent(seq, span-1))
        for d in range(max(1, span), n+1):
            if any(seq[d:]):
                assert all(any(seq[i:i+d]) for i in range(n+1-d))
                assert sum(seq) >= n//d
    return cyclic


def exhaustive():
    count = 0
    for n in (1, 2, 4, 8):
        minima = [n+1]*(n+1)
        for bits in product(range(2), repeat=n):
            cyclic = check(bits)
            count += 1
            if cyclic:
                for d in range(cyclic, n+1):
                    minima[d] = min(minima[d], sum(bits))
        assert all(minima[d] == n >> (d.bit_length()-1) for d in range(1, n+1))
    print("all binary strings", count)


def forcing():
    n = 4
    words = range(1 << n)
    checks = 0
    for a, b in product(words, repeat=2):
        space = {0, a, b, a ^ b}
        dimension = len(space).bit_length()-1
        for d in range(n):
            permitted = (1 << d)-1
            for hits in range(1, n+1):
                if hits > 1:
                    permitted = sum(1 << i for i in range(n)
                                    if any((permitted >> j) & 1 for j in range(max(i-d, 0), i+1)))
                pivots = {f & ~permitted for f in space}
                for pivot in pivots:
                    permitted |= pivot & -pivot
                cap = hits*d+dimension*(hits+d*hits*(hits-1)//2)
                assert permitted.bit_count() <= cap
                for y in words:
                    if y.bit_count() != hits:
                        continue
                    forced = sum(1 << j for j in range(d, n)
                                 if not (y >> (j-d)) & ((1 << d)-1))
                    if any(not (y ^ f) & forced for f in space):
                        assert not y & ~permitted
                        checks += 1
    print("time-dependent forcing tests", checks)


def miniatures(heights):
    stats = Counter()
    n = 8
    wheel = primes_through(2*n)
    for h in heights:
        B, X = 3**h, 3**(h+3)
        residue, modulus = 0, 32
        for q in [3**(h//3)] + wheel[2:]:
            value = 1 if q == 7 or q % 3 == 0 else next(a for a in range(1, q) if symbol(3*a, q) == -1)
            residue = combine(residue, modulus, value, q)
            modulus *= q
        left = B*(2*n-1)**2
        start = left+X//2+1
        centers = range(start + (residue-start) % modulus, left+X, modulus)
        assert centers
        for center in centers:
            labels = [center-B*t*t for t in range(1, 2*n, 2)]
            assert all(z % 24 == 13 and gcd(z, modulus) == 1 for z in labels)
            assert center < B*(2*n+1)**2
            bits = [marker(z) for z in labels]
            primes = [int(fmpz(z).is_prime()) for z in labels]
            assert all(p <= y for p, y in zip(primes, bits))
            check(bits)
            d = min(complexity(bits), complexity(bits[::-1]))
            if sum(bits) == 1:
                i = bits.index(1)
                assert d == min(i+1, n-i)
            stats["rows"] += 1
            stats["positions"] += n
            stats["primes"] += sum(primes)
            stats["false"] += sum(bits)-sum(primes)
            stats["singletons"] += sum(bits) == 1
            stats["odd"] += sum(bits) % 2
            stats["odd long"] += bool(sum(bits) % 2 and d > n//8)
    print("tiny", heights, dict(stats))


if __name__ == "__main__":
    estimates()
    exhaustive()
    forcing()
    miniatures((13, 15))
    miniatures((17, 19))
