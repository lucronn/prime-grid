"""Support certificates for fixed histories plus adaptive sparse prime observations."""

from fractions import Fraction as F
from itertools import compress
from math import exp, isqrt, log, prod

from prime_norm_window_wheel_quarticcondition import NOMINAL, TOP, cap
from prime_norm_window_wheel_quarticprefixlaw import sieve


SCALE = cap.SCALE
CORE = F(341714, 10000)
GATE = F(504, 10000)
LIMITS = (22, 23, 24, 25)
PADDING = 1 << 16


def first_depth(q, prime):
    for p in range(2*q+1, len(prime), 2*q):
        if prime[p]:
            return p.bit_length()
    return 100


def small():
    for bits in (9, 11, 13, 15):
        prime = sieve(1 << bits)
        projected = {q for q in range(3, len(prime)//2, 2)
                     if prime[q] and first_depth(q, prime) <= bits}
        direct = set()
        for p in range(3, len(prime), 2):
            if any(p%q == 0 for q in range(3, isqrt(p)+1, 2)):
                continue
            n = p-1
            while n%2 == 0:
                n //= 2
            for q in range(3, isqrt(n)+1, 2):
                while n%q == 0:
                    direct.add(q)
                    n //= q
            if n > 1:
                direct.add(n)
        assert direct == projected
    print("direct support controls", 4)


def update(bounds, q):
    low, high = bounds
    return low*(q-2)//(q-1), (high*(q-2)+q-2)//(q-1)


def support():
    prime = sieve(1 << max(LIMITS))
    products = {bits: (SCALE, SCALE) for bits in LIMITS}
    count = {bits: 0 for bits in LIMITS}
    padded = {bits: 0 for bits in LIMITS}
    missing = []
    for q in compress(range(len(prime)//2), prime):
        if q == 2:
            continue
        depth = first_depth(q, prime)
        if q <= 1 << 22 and depth > 24:
            missing.append(q)
        if depth > max(LIMITS) and q > PADDING:
            continue
        for bits in LIMITS:
            if depth <= bits:
                count[bits] += 1
            elif q <= PADDING:
                padded[bits] += 1
            else:
                continue
            products[bits] = update(products[bits], q)
    assert count[24] == 156981 and missing[0] == 170167
    for bits in LIMITS:
        low, high = products[bits]
        # Three unseen odd bases for U, charging the smallest possible ones.
        lower = F(low, SCALE)*(1-F(3, PADDING))
        score = 3*float(NOMINAL)*TOP/log(cap.LIMIT)*exp(.029-float(CORE*lower))
        print("TF, odd bases, padding, product, guaranteed with U, integral, union", bits,
              count[bits], padded[bits], low/SCALE, float(lower), float(CORE*lower), score)
        assert lower >= GATE or F(high, SCALE) < GATE
    return products[24], missing


def core_check():
    # Independently bound the wheel normalizer in the TF22 certificate.
    # Its directed result divided by the upper normalizer bounds the
    # integral before inserting the odd-prime support for each new wheel.
    from prime_norm_window_wheel_quarticexactmass import Q, odd_primes

    upper = ((Q-4)*SCALE+Q-2)//(Q-1)
    for q in odd_primes(Q):
        upper = (upper*(q-2)+q-2)//(q-1)
    integral_lower = F(17401874, 10**7)
    assert integral_lower*SCALE > CORE*upper
    assert cap.exp_lower(F(3))*GATE > 1
    multiplier = 1827000
    assert 17*cap.LOG_TWO*multiplier*cap.exp_lower(CORE*GATE-F(29, 1000)) > TOP*SCALE
    print("TF22 normalizer upper, core, minimum integral, union cap",
          upper/SCALE, float(CORE), float(CORE*GATE), float(3*NOMINAL*multiplier))
    assert 3*NOMINAL*multiplier < F(1, 2)


def capacity(initial, missing):
    bounds = initial
    for i, q in enumerate(missing):
        next_bounds = update(bounds, q)
        if F(next_bounds[0], SCALE) < GATE:
            assert F(next_bounds[1], SCALE) < GATE and F(bounds[0], SCALE) >= GATE
            print("new bases, last and next q, passing floor, failing ceiling", i,
                  missing[i-1], q, bounds[0]/SCALE, next_bounds[1]/SCALE)
            return i
        bounds = next_bounds
    raise AssertionError("missing-prime list exhausted")


def balanced_product(values):
    layer = [prod(values[i:i+32]) for i in range(0, len(values), 32)]
    while len(layer) > 1:
        layer = [prod(layer[i:i+2]) for i in range(0, len(layer), 2)]
    return layer[0]


def packing(missing, budget):
    print("padding j, consumed bases, U allowance, per query, quota")
    quotas = []
    for j in range(16, 22):
        consumed = sum(q < 1 << j for q in missing)
        quota = (budget-consumed-63//j)//(59//j)
        quotas.append((quota, j))
        print(j, consumed, 63//j, 59//j, quota if quota >= 0 else "padding exceeds gate")

    # Locate an approximate crossing by logarithms, then certify both
    # adjacent integers exactly. The average of the ordered logs increases.
    margin = 0.
    for i, q in enumerate(missing):
        margin += log(q, 2)-20
        if (i+1)%3 == 0 and margin >= 0:
            break
    t = (i+1)//3-1
    assert 0 < 3*t < budget
    before = balanced_product(missing[:3*t])
    after = before*prod(missing[3*t:3*t+3])
    assert before < 1 << (60*t) and after >= 1 << (60*(t+1))
    single = sum(q < 1 << 20 for q in missing)
    assert missing[0]**4 > 1 << 64 and t <= single
    quota = (budget-3-t)//2
    assert 3+2*quota+t <= budget and quota >= max(quotas)[0]
    print("triples by counting, by product, before and after bit lengths, quota",
          single, t, before.bit_length(), after.bit_length(), quota)


def clip(missing, budget):
    top = 1446000
    lower = (1 << 60)//top**2
    assert lower == 551395
    assert (lower-1)*top**2 < 1 << 60 < (lower+1)*top**2
    # Clipping is increasing. Take the least possible product over 3t
    # distinct bases, and check that the preceding t fails this criterion.
    t = 8555
    values = [min(top, max(lower, q)) for q in missing[:3*t]]
    product = balanced_product(values)
    previous = product//prod(values[-3:])
    assert product > 1 << (60*t)
    assert previous < 1 << (60*(t-1))
    assert all(q >= top for q in missing[-3*t:])
    assert top**(3*(t-1)) > 1 << (60*(t-1))
    quota = (budget-3-(t-1))//2
    assert 3+2*quota+(t-1) == budget
    print("lower and upper clips, product bits, improved quota",
          values.count(lower), values.count(top), product.bit_length(), quota)


def adaptive():
    from math import lcm

    period = lcm(4, 6, 10, 12, 16, 18)
    tested = failed = 0
    for seed in range(8):
        paths = {}
        for z in range(period):
            initial = z%2
            p = (5, 7)[initial ^ (seed%2)]
            first = pow(-2, z, p)
            q = (11, 13, 17, 19)[(first+seed)%4]
            paths[z] = (initial, p, first, q, pow(-2, z, q))
        for z, row in paths.items():
            _, p, first, q, second = row
            prefix = lcm(2, p-1)
            leaf = lcm(prefix, q-1)
            assert paths[(z+leaf)%period] == row
            failed += paths[(z+prefix)%period] != row
            tested += 1
    assert 0 < failed <= tested
    print("full adaptive leaves, incorrect short periods", tested, failed)


if __name__ == "__main__":
    core_check()
    small()
    initial, missing = support()
    budget = capacity(initial, missing)
    packing(missing, budget)
    clip(missing, budget)
    adaptive()
