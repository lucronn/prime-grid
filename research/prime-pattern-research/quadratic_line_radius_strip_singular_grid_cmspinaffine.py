"""Finite-start progression ceilings including every prime dividing the step."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial, gcd, prod

from structure import strong_prime_check
from quadratic_line_radius_strip_singular_grid_cmspinupper import ACTIVE


def small(steps):
    stats = Counter()
    primes = (7, 17, 23, 31)
    for stride, initial, length in product(steps, range(-103, 104, 4), (11, 37)):
        height = 2*max(12, (abs(initial)+stride*length).bit_length())+3
        labels = [(1 << height)-(initial+i*stride)**2 for i in range(length)]
        assert min(labels) > max(primes)
        forbidden = []
        for p in primes:
            bad = [i for i in range(p) if ((1 << height)-(initial+i*stride)**2) % p == 0]
            size = 2 if stride % p else p*int(labels[0] % p == 0)
            assert len(bad) == size
            stats["local checks"] += 1
            stats["two-root failures"] += size != 2
            forbidden.append(size)
        for flags in product((False, True), repeat=len(primes)):
            modulus = prod(p for p, flag in zip(primes, flags) if flag)
            roots = prod(c for c, flag in zip(forbidden, flags) if flag)
            actual = sum(n % modulus == 0 for n in labels)
            assert abs(actual*modulus-length*roots) <= roots*modulus
            stats["CRT comparisons"] += 1
        for split in (2, 3, 4):
            wheel = prod(primes[:split])
            alive = [n for n in labels if gcd(n, wheel) == 1]
            if any(c == p for c, p in zip(forbidden[:split], primes[:split])):
                assert not alive
                stats["excluded"] += 1
            else:
                expected = prod(1-F(c, p) for c, p in zip(forbidden[:split], primes[:split]))
                usual = prod(1-F(2, p) for p in primes[:split])
                multiplier = prod(F(p, p-2) for p in primes[:split] if stride % p == 0)
                assert expected == usual*multiplier
                stats["cancellation checks"] += 1
            stats["survivors"] += len(alive)
        stats["primes"] += sum(strong_prime_check(n) for n in labels)
        stats["progressions"] += 1
    print("Steps", steps, dict(stats))


def physical():
    k = 166490646
    exponent = 1516
    harmonic = F(6232, 10000)*exponent*F(6931, 10000)-3
    inactive = 2*F(31416, 10000)**2/8*prod(1-F(1, p*p) for p in ACTIVE)
    assert inactive < F(2398, 1000)
    endpoint = (1+exponent*F(7, 10))**2/(1 << (3072-2*exponent))
    assert 40*47+159 < 3072
    assert F(277, 100)**40/factorial(40)+F(1, 1 << 159) < F(1, 10**29)
    for b, survival, target in ((40, 7480, 4428), (42, 7125, 4649), (45, 6658, 4975)):
        log_extra = F(2*(k+3), b*((1 << b)-1))
        assert 1/(1-log_extra) < F(100001, 100000)
        cap = (F(2398, 1000)*F(100001, 100000)/harmonic+endpoint)/F(survival, 100000)
        assert 9*cap < F(target, 10000)
        print("Bits, single draw, nine attempts", b, float(cap), float(9*cap))
    for p in ACTIVE:
        assert F(p, p-1)**2 <= F(p, p-2)


if __name__ == "__main__":
    small((4, 28, 68))
    small((92, 124, 476))
    physical()
