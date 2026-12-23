"""Conditional bounds and miniature controls for supplied center factors."""

from collections import Counter
from fractions import Fraction as F
from math import isqrt

from flint import fmpz

from quadratic_line_radius_strip_anchored import marker, symbol
from quadratic_line_radius_strip_cofactor import combine
from quadratic_line_radius_strip_cubic_proof import log_bounds
from quadratic_line_radius_strip_singular_budget import (
    A, EPS, LOG2_LOW, MAX_BITS, MIN_BITS, N, Y, rates,
)
from quadratic_line_radius_strip_ternary_line import SQUARE, median
from quadratic_line_radius_strip_third import clear_gap, difference_replay, sum_trace
from structure import primes_through


EXTRA = 54_590_000
HEIGHT = 166_096_900
LEVEL = 83_048_000
LOW_LABEL = MIN_BITS-38
T = Y-1


def depth(p):
    power, exponent = 1, 0
    while power*p <= T:
        power *= p
        exponent += 1
    return exponent


def supply():
    primes = primes_through(Y+100)
    large = next(p for p in primes if p > Y)
    wheel = [p for p in primes if 5 <= p < Y and p != 7]
    extra = sum(2*depth(p)*p.bit_length() for p in wheel)
    assert extra < EXTRA
    assert depth(43) == 3 and depth(large) == 0
    powers = sorted(3**i*7**j for i in range(13) for j in range(7)
                    if 3**i*7**j <= T)
    assert 3**13 > T and 7**7 > T
    count = sum(1 for t in range(1, Y, 2) if t % 43)
    assert count == N-(T//43+1)//2 == 256_048
    counts = []
    for q in (43, large):
        low, high = log_bounds(F(q, 2**(q.bit_length()-1)))
        low = q.bit_length()-1+low/log_bounds(F(2))[1]
        high = q.bit_length()-1+high/LOG2_LOW
        # Prescribe A = q^k mod q^(k+1), including q once in the wheel.
        k = EXTRA//high-int(q > Y)
        assert (k+int(q > Y))*high < EXTRA < (k+int(q > Y)+1)*low
        counts.append((q, k))
    print("Exact valuation ceilings", counts)
    print("Wheel primes, saturation bit cap, primitive support at 43 and all",
          len(wheel), extra, count, len(powers))
    for k in range(1, 8):
        inactive = (T//43**((k+1)//2)+1)//2 if k % 2 else 0
        print("43 exponent, forced zero, active", k, inactive, N-inactive)


def estimates():
    assert 332_192_809-111_505_853-EXTRA > HEIGHT+1
    assert HEIGHT > (MAX_BITS+1)//2+29+120+25
    assert HEIGHT-121 > 2*LEVEL+2*27+120
    assert 1+LEVEL < 2**27 and 2**60 < Y**4
    assert 47_662*11 <= Y
    # Product over a new radical, split at 2^25.
    tail = F(EXTRA, 25*2**25)
    ratio = F(25, 19)*(1+1/(2*(25*LOG2_LOW)**2))
    ratio /= (1-1/(2*(19*LOG2_LOW)**2))*(1-tail)
    x0, x1 = rates()
    print("General radical multiplier and full odds ratio",
          float(ratio), float(ratio*MAX_BITS/LOW_LABEL*(1+EPS)/(1-EPS)))
    assert ratio*MAX_BITS/LOW_LABEL*(1+EPS)/(1-EPS) < F("1.415")
    prices(x1*ratio*(1+EPS)*MAX_BITS/MIN_BITS)
    for multiplier in (1, F("1.1")):
        high = x1*multiplier
        prime = high*(1+EPS)*MAX_BITS/LOW_LABEL
        rho = (1+F(1, Y))**3
        u = rho*high*MAX_BITS/LEVEL
        false = (1+EPS)*(u+EPS)/Y+F(1, 2**60)+EPS
        mixed = (1+EPS)*(2*u*u+EPS)/Y+F(1, 2**60)+EPS
        zero = 1-N*(prime+false)
        bound = min(x*(1-EPS)-(N-1)*(2*(x*MAX_BITS/LEVEL)**2+EPS+mixed)
                    for x in (x0, high))
        assert bound > F("5e-9") and zero > F(".97")
        print("Multiplier, prime cap, false, mixed, zero, singleton, any singleton",
              float(multiplier), float(prime), float(false), float(mixed),
              float(zero), float(bound), float(N*bound))
        print("Transcript-zero conditional odds vs wheel",
              float(multiplier*MAX_BITS/MIN_BITS*(1+EPS)/((1-EPS)*zero)))
        if multiplier == 1:
            both = 2*(x1*MAX_BITS/LEVEL)**2+EPS+mixed
            picked = prime+7*6096*both
            print("43 one test per draw, a priori ceiling and ratio",
                  float(picked), float(picked/(x0*(1-EPS))))
            print("Primitive singleton probability at 43, all saturated",
                  float(256_048*bound), float(50*bound))
            prices(picked)
            odd_powers(x0, x1, prime, zero, bound)


def odd_powers(low, high, prime, zero, singleton):
    assert HEIGHT > (MAX_BITS+1)//2+19+120
    sizes = [(isqrt(((Y+1)**2-1)//43**j)+1)//2 for j in range(1, 9)]
    assert sizes[-2:] == [1, 0] and sizes[0] < 40_000
    assert 2*Y+1 < 524_309**2-Y**2
    rho = (1+F(1, Y))**4
    rate = rho*high*MAX_BITS/LEVEL
    tail = F(1, 2**59)+2*EPS
    scale = (1+EPS)*(1+F(1, Y))
    upper = scale*(rate+EPS)+tail
    joint = scale*(2*rate**2+EPS)+tail
    good = singleton-sizes[0]*joint
    empty = zero-sizes[0]*upper
    assert good > F("1e-9") and empty > F(".95")
    count = sum(2**i*s for i, s in enumerate(sizes))
    picked = prime+count*joint
    print("Lower powers, weighted count, upper and joint", sizes, count, float(upper), float(joint))
    print("Simultaneous empty, singleton and 43 selection ceiling, ratio",
          float(empty), float(good), float(picked), float(picked/(low*(1-EPS))))
    prices(picked)


def prices(probability):
    draws = median(probability)
    k = MAX_BITS-110_730_943-2
    f = MAX_BITS-3
    days = []
    for ratio in (1, 2):
        primary = (2*k+A-1+ratio*(A-1))*SQUARE
        replay = min(2*f, k+A+1+ratio*(k+A-2))*SQUARE
        seconds = (primary+F(1, 1000))*draws+replay+75*86400
        days.append(seconds//(365*86400))
    print("Optimistic median draws and priced years", draws, days)


def short_powers():
    p = 43
    assert symbol(3, p) == -1
    step = 147
    checks = 0
    for k in range(1, 11):
        q = p**k
        modulus = 16*3*7
        center = combine(combine(8, 16, 1, 3), 48, 2, 7)
        cofactor = combine(1, p, center*pow(q, -1, modulus), modulus)
        start = step*T*T//q+1
        cofactor = start+(cofactor-start) % (p*modulus)
        center = q*cofactor
        assert center % (q*p) == q and center % 24 == 16
        for w in range(4):
            for u in (1, 3, 5):
                t = u*p**w
                assert t < Y
                raw = center-step*t*t
                exponent = min(2*w, k)
                reduced, residue = divmod(raw, p**exponent)
                assert residue == 0 and reduced % p
                expected = 0 if exponent % 2 else marker(reduced)
                for j in range(exponent//2+1):
                    assert marker(raw//p**(2*j)) == expected
                    checks += 1
    print("43 lower marker comparisons", checks)


def small(height, n):
    X = 3**(3*height-1)
    B = 147
    while 8*n*B < X:
        B *= 9
    base = (2*n-1)**2*B
    D, a = 3, 1
    while D**3 <= base+X:
        D *= 3
        a += 1
    assert B % D == 0 and 5 < 2*n < 25
    r, m = combine(8, 16, 1, D), 16*D
    for q in primes_through(2*n)[2:]:
        modulus = q
        if q == 5:
            value, modulus = 125, 625
        elif q == 7:
            value = 2
        else:
            value = next(i for i in range(1, q) if symbol(3*i, q) == -1)
        r = combine(r, m, value, modulus)
        m *= modulus
    start = base+X//2+1
    sample = range(start+(r-start) % m, base+X, m)
    assert 0 < len(sample) < 2000
    stats = Counter()
    witness = {}
    for center in sample:
        assert center < B*(2*n+1)**2 and center % 625 == 125
        mask, actual = 0, 0
        for i in range(n):
            t = 2*i+1
            raw = center-B*t*t
            d = 5 if t % 5 == 0 else 1
            normalized = raw//(d*d)
            assert raw == d*d*normalized and normalized % 5
            assert X//2 < raw < D**3 and raw % D == 1
            assert all(normalized % q for q in primes_through(2*n))
            bit = marker(raw)
            assert bit == marker(normalized)
            mask |= bit << i
            prime = bool(fmpz(normalized).is_prime())
            stats["normalized prime"] += prime
            assert bit >= prime
            if d == 1:
                K = (raw-1)//(4*D)
                c, shifted = divmod(K+D//2, D)
                trace = sum_trace(a, K, raw)
                assert trace == difference_replay(raw)
                assert prime == (trace == raw-1 and clear_gap(shifted-D//2, c))
                actual |= prime << i
                stats["candidate"] += 1
                stats["prime"] += prime
            else:
                assert not fmpz(raw).is_prime()
        lower = center//25
        below = sum(marker(lower-B*t*t) for t in range(1, isqrt((lower-1)//B)+1, 2)) % 2
        assert below == sum((mask >> i) & 1 for i in range(2, n, 5)) % 2
        if mask == 0 or mask.bit_count() == 1:
            witness.setdefault(mask, center)
            if actual == mask == 1:
                witness.setdefault("prime at one", center)
        stats["zero"] += mask == 0
        stats["single"] += mask.bit_count() == 1
    print("Toy height, width, centers, counts", height, n, len(sample), dict(stats))
    print("Toy zero, first prime, number of distinct singleton codes",
          witness.get(0), witness.get("prime at one"), sum((1 << i) in witness for i in range(n)))
    assert 0 in witness and "prime at one" in witness
    assert all((1 << i) in witness for i in range(n))


if __name__ == "__main__":
    supply()
    estimates()
    short_powers()
    small(9, 4)
    small(11, 8)
