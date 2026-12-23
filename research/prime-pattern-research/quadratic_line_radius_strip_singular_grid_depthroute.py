"""Small checks for the dependency rank and the two signed sibling masks."""

from fractions import Fraction as F
from math import factorial, gcd, isqrt, prod


def add_row(basis, row):
    while row:
        lead = row.bit_length()-1
        if lead not in basis:
            basis[lead] = row
            return True
        row ^= basis[lead]
    return False


def rank_case(Q, k, j):
    # At each height use the coefficients of z^(1-t) U_t through Q-k.
    # Give the two auxiliary later rows the entire same range of lags.
    depth = Q-k+1
    eta = 1 + (1 << 2) + (1 << 4) + (1 << 7)
    rows = list(range(j, k+9, 4))
    mask = (1 << depth)-1
    powers = [1]
    for _ in range(len(rows)):
        value = powers[-1]
        powers.append(sum_xor(value << (2*b) for b in range(8) if (eta >> b) & 1) & mask)
    basis = {}
    for r in range(depth):
        add_row(basis, 1 << r)
    for a, t in enumerate(rows):
        for b in range(a+1, len(rows)):
            for r in range(min(2*t, depth)):
                source = sum(1 << (r-i) for i in range(r+1) if (powers[b-a] >> i) & 1)
                add_row(basis, (source << (a*depth)) ^ (1 << (b*depth+r)))
    start = rows.index(k)*depth
    expected = max(0, depth-2*j)
    if expected:
        for i in range(Q):
            # [Y^i] of U_k after z=1+Y.
            query = sum(1 << (start+r) for r in range(depth) if (k-1+r) & i == i)
            assert add_row(basis.copy(), query)
    gain = sum(add_row(basis, 1 << (start+r)) for r in range(depth))
    assert gain == expected
    return int(gain > 0)


def sum_xor(bits):
    value = 0
    for term in bits:
        value ^= term
    return value


def rank_control():
    for Q in (16, 32, 64):
        cases = [(k, j) for k in range(Q//2, Q) for j in (k % 4+4, k % 4+8) if j < k]
        failures = sum(rank_case(Q, k, j) for k, j in cases)
        assert failures
        print("Width, rank checks, optimistic failures", Q, len(cases), failures)


def paired_supply():
    primes = [p for p in range(2, 4096) if all(p % i for i in range(2, isqrt(p)+1))]
    near = [p for p in primes if p >= 5 and p % 8 in (1, 7)]
    assert sum(F(4, p) for p in near) < F(28, 10)
    assert prod(F(p-4, p) for p in near) > F(4, 100)
    assert prod(F(p-1, p) for p in primes) < F(68, 1000)
    ratio = F(68, 1000)/F(175, 10000)
    assert sum(F(136, 100)**j/factorial(j) for j in range(9)) > ratio
    assert (1-F(7, 4095))/ratio**4 > F(4, 1000)
    a, b = F(28, 10), F(544, 100)
    first = F(4, 100)-a**12/factorial(12)
    second = F(4, 1000)-b**18/factorial(18)
    assert min(first, second) > 0
    rate = first*second-a**11*b**17/(factorial(11)*factorial(17))
    bound = ((1 << 1023)//18)*rate-(1 << 957)
    assert bound > 1 << 990
    print("Near primes, lower rate, certified supply exponent", len(near), float(rate),
          (bound.numerator//bound.denominator).bit_length()-1)


def four_supply():
    # Scaled integers give directed bounds at every operation.
    scale = 10**10
    whole = scale
    sums = [0, 0]
    products = [scale, scale]
    primes = bytearray([1])*(1 << 16)
    offsets = [3*t*pow(4, -1, 7) % 7 for t in (0, -4, 3, -1)]
    bad = {x for x in range(7) for u in offsets if ((x+u)**2-8) % 7 == 0}
    assert len(bad) == 6
    for p in range(2, len(primes)):
        if not primes[p]:
            continue
        if p*p < len(primes):
            primes[p*p::p] = bytes(len(primes[p*p::p]))
        whole = (whole*(p-1)+p-1)//p
        if p % 8 in (1, 7):
            tier = int(p >= 256)
            roots = 6 if p == 7 else 8
            sums[tier] += (roots*scale+p-1)//p
            products[tier] = products[tier]*(p-roots)//p
    assert F(whole, scale) < F(51, 1000)
    # At 2^25 the Rosser--Schoenfeld lower bound exceeds .032.
    assert sum(F(38, 80)**j/factorial(j) for j in range(8)) > F(51, 32)
    assert F(32, 51)**8*(1-F(29, 65535)) > F(2, 100)
    values = [F(v, scale) for v in sums]+[F(38, 10)]
    lower = [F(v, scale) for v in products]+[F(2, 100)]
    error = sum(s**m/(factorial(m)*p) for s, m, p in zip(values, (19, 13, 17), lower))
    rate = prod(lower)*(1-error)
    bound = ((1 << 1023)//18)*rate-(1 << 938)
    print("Four-mask sums, products, lower rate, supply exponent",
          [float(x) for x in values], [float(x) for x in lower], float(rate),
          (bound.numerator//bound.denominator).bit_length()-1)
    assert bound > 1 << 980


def small_pairs(lower):
    def tag(w):
        return (w if w % 4 == 1 else -w) % 36

    wheel = prod((5, 7, 11, 13, 17, 19, 23, 29, 31))
    counts = [0, 0, 0, 0]
    for k in range(lower, lower+3):
        center = 1 << (2*k+3)
        for b in range(257, 512, 2):
            w = 1+(b << (k-10))
            if not w % 3:
                continue
            counts[0] += 1
            for i, (step, same) in enumerate(((9 << (k-2), k-1), (3 << k, k+1)), 1):
                other = step-w
                assert 0 < w < other and other**2 < center
                assert tag(other) % 3 == tag(w) % 3
                assert (tag(other) == tag(w)) == (i == 1)
                delta = other**2-w**2
                assert delta & -delta == 1 << same
                if all(gcd(center-x*x, wheel) == 1 for x in (w, other)):
                    counts[i] += 1
            group = [abs(w+t*(3 << (k-2))) for t in (0, -4, 3, -1)]
            assert len(set(group)) == 4 and all(0 < x*x < center for x in group)
            for depth, colored in ((k+1, False), (k-1, True)):
                seen = set()
                for x in group:
                    seen.symmetric_difference_update([(x*x % (1 << depth), tag(x) % (36 if colored else 3))])
                assert not seen
            assert sum(x % (1 << (k-10)) == 1 and x < 1 << (k-1) for x in group) == 1
            counts[3] += all(gcd(center-x*x, wheel) == 1 for x in group)
    assert min(counts) > 0
    print("First k, eligible prefixes, two pair counts and four-mask count", lower, counts)


if __name__ == "__main__":
    paired_supply()
    four_supply()
    rank_control()
    for lower in (37, 40):
        small_pairs(lower)
