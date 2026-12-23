"""Check prime generation by signed multiquadratic norms."""

from collections import Counter
from itertools import combinations
from time import process_time

from flint import arb, ctx, fmpz

from grid_strip_holdout import small_primes


def norm(radicands, coefficients, modulus=None):
    """Take successive relative norms in the basis of square-root products."""
    products = [1]
    values = {0: 1}
    for d, c in zip(radicands, coefficients, strict=True):
        values[len(products)] = c
        products += [d*p for p in products]
    for j in reversed(range(len(radicands))):
        bit = 1 << j
        result = Counter()
        for mask, a in values.items():
            for other, b in values.items():
                if (mask ^ other) & bit:
                    continue
                sign = -1 if mask & bit else 1
                result[mask ^ other] += sign*a*b*products[mask & other]
        if modulus:
            values = {m: v % modulus for m, v in result.items() if v % modulus}
        else:
            values = {m: v for m, v in result.items() if v}
    return values.get(0, 0)


def sign_counts(weights, q):
    counts = [1]+[0]*(q-1)
    for r in weights:
        counts = [counts[(k-r) % q]+counts[(k+r) % q] for k in range(q)]
    return counts


def five_minimum(t):
    primes = list(small_primes(97))[:t]
    split = [p for p in primes if p % 5 in (1, 4)]
    inert = [p for p in primes if p % 5 in (2, 3)]

    def best(n, residue):
        return min((sign_counts([2]*j+[1]*(n-j), 5)[residue], j)
                   for j in range(n+1))

    real, twos = best(len(split), 1)
    imag, more = best(len(inert), 0)
    signed = [5]
    for group, n, unit in ((split, twos, 1), (inert, more, 2)):
        for i, prime in enumerate(group):
            desired = unit*(4 if i < n else 1) % 5
            signed.append(prime if prime % 5 == desired else -prime)
    # Coefficient four is -1 modulo five, so it preserves both root types.
    amount = real*imag
    if t <= 10:
        value = norm(signed, [4]*t, 5**(amount+1))
        assert value and value % 5**amount == 0
    print("Radicals, real and imaginary group sizes, counts and minimum v5",
          t, len(split), len(inert), real, imag, amount)
    return amount


def height_obstruction():
    assert [five_minimum(t) for t in (9, 10, 22)] == [0, 10, 71_610]
    primes = list(small_primes(97))
    five_inert = [p for p in primes if p % 5 in (2, 3)]
    assert len(primes) == 25 and len(five_inert) == 14
    core = [p if p % 3 == 1 else -p for p in five_inert if p not in (3, 7)]
    assert Counter(p % 7 for p in core) == Counter({i: 2 for i in range(1, 7)})
    for weights in set(combinations([1, 1, 2, 2, 3, 3], 4)):
        assert min(sign_counts(weights, 7)) >= 1
    for weights in set(combinations([1]*4+[2]*4, 3)):
        assert min(sign_counts(weights, 5)[1:]) >= 1
    for weights in set(combinations([1]*4+[2]*4, 4)):
        assert min(sign_counts(weights, 5)) >= 1
    for j in range(7):
        assert min(sign_counts([1]*j+[2]*(6-j), 5)) >= 7
    # An actual relative norm verifies the threshold example without sign counts.
    example = [-3, 7, -17, -23, 37, 43, -47, -53, 67, 73, -83, -97, -5, -11, -41]
    value = norm(example, [2]*15, 105)
    assert all(value % q for q in (3, 5, 7))
    print("Fifteen-radical norm mod 105", value)


def valuation_two(n):
    return (n & -n).bit_length()-1


def trace_control():
    primes = list(small_primes(29))
    tests = cancelled = 0
    for t in range(3, 11):
        for chosen in range(3):
            d = [(-p if (p+chosen) % 3 == 0 else p) for p in primes[:t]]
            if t == 3 and chosen == 0:
                d = [2, 3, -5]
            if t == 5 and chosen == 0:
                d = [2, 3, 5, 7, -17]
            b = 32
            value = norm(d, [1 << b]*t)
            if sum(d):
                expected = 2*b+t-1+valuation_two(sum(d))
            else:
                expected = 4*b+t-1+valuation_two(sum(p*p for p in d))
                cancelled += 1
            assert valuation_two(value-1) == expected
            if min(d) < 0:
                assert value >= 1 << (b*(1 << t))
            tests += 1
    assert 32*(1 << 24) > 332_200_000
    assert (1 << 22)*23*(1 << 32) < 1 << 59
    assert 23*256 < 1 << 13
    assert 3*(2*(13*(1 << 22))+59)*arb(2).log() < 99_999_999*arb(10).log()
    print("Exact trace checks and cancellations", tests, cancelled)


def octic(b):
    return 1+(152 << (4*b))+(1920 << (6*b))+(5776 << (8*b))


def octic_checks():
    for b in range(1, 12):
        assert octic(b) == norm([2, 3, -5], [1 << b]*3)
    allowed = {1, 23, 47, 49}
    count = roots = 0
    for q in small_primes(1000):
        total = sum((1+152*x**4+1920*x**6+5776*x**8) % q == 0 for x in range(q))
        assert total == (8 if q % 120 in allowed else 0)
        count += 1
        roots += total
    print("Primes through 1000 and total roots", count, roots)
    hits = []
    for b in range(4, 301, 3):
        n = octic(b)
        assert n % 7 == 3
        order = 1 << (4*b+3)
        assert ((n-1)//order) % order == 19+(240 << (2*b))+(2 << (4*b))
        assert n < 91*order*order
        passes = pow(fmpz(7), (n-1)//2, n) == n-1
        assert passes == bool(fmpz(n).is_prime())
        if passes:
            hits.append(b)
    assert 7 in hits
    print("100 base-seven checks, prime exponents", hits)


def target():
    # Select the first two exponents in the base-seven class past 100 million digits.
    start = 41_524_102
    assert start % 3 == 1
    log2, log10 = arb(2).log(), arb(10).log()
    assert arb(2).log()*8*(start-3)+arb(5777).log() < 100_000_000*log10
    for b, digits in ((start, 100_000_006), (start+3, 100_000_013)):
        assert (digits-1)*log10 < 8*b*log2+arb(5776).log()
        assert 8*b*log2+arb(5777).log() < digits*log10
        divisors = []
        for q in small_primes(65_536):
            y = pow(2, 2*b, q)
            if (1+y*y*(152+y*(1920+5776*y))) % q == 0:
                assert q % 120 in (1, 23, 47, 49)
                divisors.append(q)
        assert divisors == ([23, 15121] if b == start else [])
        print("Exponent, digits and divisors through 65536", b, digits, divisors)
    assert 8*(start+3)+(2888).bit_length()-1 == 332_192_851
    assert sum(v.bit_count() for v in (2888, 960, 76))-1 == 11


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    start_time = process_time()
    height_obstruction()
    trace_control()
    octic_checks()
    target()
    print("CPU seconds", round(process_time()-start_time, 3))
