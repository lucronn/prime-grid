"""Measure small wheel constants and price independent anchor groups."""

from fractions import Fraction as F
from math import comb, exp, fsum, isqrt, log, log1p

from structure import primes_through


def wheel():
    z = 1 << 23
    scale = 1 << 96
    small = primes_through(isqrt(z))
    survival = scale
    count = 0
    size = 0
    inverse_logs = []
    logs = []
    for base in range(0, z, 65536):
        stop = min(z, base+65536)
        flags = bytearray([1])*(stop-base)
        for p in small:
            offset = max(p*p-base, -base % p)
            if offset < len(flags):
                flags[offset::p] = bytes(len(range(offset, len(flags), p)))
        primes = [base+i for i, mark in enumerate(flags) if mark and base+i >= 2]
        logs.append(fsum(log(p, 2) for p in primes))
        inverse_logs.append(fsum(-log1p(-1/p) for p in primes))
        for p in primes:
            survival = survival*(p-1)//p
            count += 1
            size += p.bit_length()
    lower = F(scale, survival+count)
    upper = F(scale, survival)
    numerical = exp(fsum(inverse_logs))
    assert abs(float(lower)-numerical) < 1e-12
    assert F("28.39") < lower <= upper < F("28.41")
    print("Wheel", count, "bits upper", size, "log2", fsum(logs), "Mertens", numerical)
    k = 166490646
    assert F("28.39506469") < lower <= upper < F("28.39506470")
    for tolerance in (.005001, .000501, 0):
        print("Rates", tolerance, float(lower)*exp(-tolerance)/(2*k*log(2)),
              float(upper)*exp(tolerance)/((2*k-4)*log(2)))


def lower(n, a, b, order):
    # The signed binomial expansion stopped after an even term is a lower bound.
    return sum((-2)**(r-1)*comb(n, r)*(a if r % 2 else b)**r
               for r in range(1, order+1))


def price(a, b, loss, order):
    a, b = F(a)/10**7, F(b)/10**7
    risk = F(loss)+F(".002002")
    failure = F(1)
    best = None
    for j in range(22, -1, -1):
        n = 1 << j
        odd = lower(n, a, b, order)
        assert 0 < odd < F(1, 2)
        failure *= 1-odd
        current = 1-failure-risk
        if best is None and current >= F(1, 2):
            best = 23-j, j, (1 << 23)-n, float(previous), float(current)
        previous = current
    print(float(a), float(b), order, loss, "minimum groups", best, "full", float(current))


def single_price(a, b, loss, order):
    # All subset lengths are s*step, exactly once for 0 <= s < 2^groups.
    # Sum a polynomial on these integers in the Newton basis.
    a, b = F(a)/10**7, F(b)/10**7
    risk = F(loss)+F(".002002")
    best = None
    previous = -risk
    for groups in range(1, 24):
        count = 1 << groups
        step = 1 << (23-groups)
        differences = [lower(s*step, a, b, order) for s in range(order+1)]
        total = 0
        for r in range(order+1):
            total += differences[0]*comb(count, r+1)
            differences = [y-x for x, y in zip(differences, differences[1:])]
        if groups <= 6:
            assert total == sum(lower(s*step, a, b, order) for s in range(count))
        current = 2*total/count-risk
        if best is None and current >= F(1, 2):
            best = groups, (1 << 23)-step, float(previous), float(current)
        previous = current
    print("Single", order, "first", best, "full", float(current))


def check_polynomial():
    for order in (2, 4, 6, 8):
        for k in range(129):
            bound = lower(k, F(1), F(1), order)
            assert bound <= k % 2
            if k <= order:
                assert bound == k % 2
    print("Odd lower valid through 128")


if __name__ == "__main__":
    wheel()
    check_polynomial()
    for a, b, loss in (("1.20", "1.26", ".0014"), ("1.215", "1.24", ".005"),
                       ("1.22", "1.24", ".005"), ("1.22", "1.22", ".005")):
        for order in (2, 4):
            price(a, b, loss, order)
    for a, b, loss, maximum in (("1.229", "1.231", ".000003", 6),
                                ("1.22", "1.24", "0", 8),
                                ("1.229", "1.232", "0", 8)):
        for order in range(2, maximum+1, 2):
            price(a, b, loss, order)
            single_price(a, b, loss, order)
