"""Prime counts from narrow intervals and products of thirty consecutive integers."""

from itertools import product
from math import comb, gcd, prod
from time import process_time

from flint import fmpz, ctx

from proth_diffusion_fareypool import FIRST, U, SIZE

M = 2*U+1
STEPS = 15
MOD = 1 << 30


def cut(d, m, h):
    """The number of positive z with z/d at most h/(1+2^m h)."""
    return d*h//(1+(h << m))


def read(counts):
    """Derivative modulo 2^26 from the fifteen values at 2,4,...,30."""
    value = 0
    for j, count in enumerate(counts, 1):
        den = 2*j
        power = den & -den
        assert count % power == 0
        quotient = count//power*pow(den//power, -1, 1 << 26)
        value += (-1)**(j-1)*comb(STEPS, j)*quotient
    return value % (1 << 26)


def direct(a, m, left, right):
    """Accumulate all fifteen box counts via the growing product at fixed x."""
    sums = [0]*STEPS
    for x in range(a):
        z = 1
        for j in range(STEPS):
            z = z*(x-2*j)*(x-2*j-1) % a
            d = gcd(a, z)
            sums[j] += cut(d, m, right)-cut(d, m, left)
    return [n % MOD for n in sums]


def by_y(a, m, left, right):
    """Independent exact enumeration by the reduced denominator."""
    sums = [0]*STEPS
    for y in range(cut(a, m, left)+1, cut(a, m, right)+1):
        common = gcd(y, a)
        factors = fmpz(a//common).factor()
        assert min(p for p, e in factors) > 30
        for j in range(STEPS):
            sums[j] += common*(2*j+2)**len(factors)
    return [n % MOD for n in sums]


def factors(values):
    table = {}
    for n in values:
        for p, e in fmpz(n).factor(trial_limit=3000):
            assert p.is_prime() and p > 30
            table[int(p)] = table.get(int(p), 0)+e
    assert prod(p**e for p, e in table.items()) == prod(values)
    return table


def by_divisor(fact, m, left, right):
    """Count all x profiles, including the extra prime powers of shared factors."""
    rows = []
    for p, e in fact.items():
        # Each entry is (local gcd, coefficient of 1, coefficient of number of roots).
        choices = [(1, p**e, -p**(e-1))]
        for b in range(1, e):
            choices.append((p**b, 0, (p-1)*p**(e-b-1)))
        choices.append((p**e, 0, 1))
        rows.append(choices)
    sums = [0]*STEPS
    for row in product(*rows):
        d = prod(v[0] for v in row)
        weight = cut(d, m, right)-cut(d, m, left)
        if not weight:
            continue
        for j in range(STEPS):
            multiplicity = prod(a+(2*j+2)*b for _, a, b in row)
            sums[j] += weight*multiplicity
    return [n % MOD for n in sums]


def short_power_tests():
    # On reduced intervals use a power of two below the exponent of each label.
    comparisons = 0
    for m, hs in ((6, (3, 4)), (7, (29,)), (8, (25,))):
        values = [1+(h << m) for h in hs]
        a = prod(values)
        for depth in (1, 2, 3, 4):
            k = 1 << depth
            totals = [0]*len(values)
            for x in range(a):
                d = gcd(a, pow(x, k, a)+1)
                lo = cut(d, m, 1)
                for j, h in enumerate(hs):
                    hi = cut(d, m, h)
                    totals[j] += hi-lo
                    lo = hi
            assert [v % (k*k) for v in totals] == [k*int(fmpz(n).is_prime()) for n in values]
            comparisons += len(values)
    print("Direct short power interval checks", comparisons)


def controls():
    for degree in range(1, 201):
        values = [pow(2*j, degree, MOD) for j in range(1, STEPS+1)]
        assert read(values) == int(degree == 1)
    assert prod(range(2, 31, 2)) % (1 << 27) == 1 << 26
    assert all(pow(-58, (p-1)//2, p) != 1 for p in range(3, 31, 2) if fmpz(p).is_prime())
    assert 2*SIZE+29+63 < M
    assert 29*(FIRST+6*(SIZE-1))**2 < 1 << 63
    assert (1+29*pow(2, M, 47)*(FIRST+24)**2) % 47 == 0
    assert pow(2, 28, 17) == 16
    assert SIZE*(M+63)//4 < 1 << 53
    print("Degree controls, excess bits cap, sparsity bits", 200, 2*SIZE+29,
          M//4-12*30*2**14)

    scans = nested = 0
    start = process_time()
    for m, multipliers in ((6, [3]), (6, [3, 4]), (7, [29]), (7, [2, 5]), (8, [25])):
        values = [1+(h << m) for h in multipliers]
        a = prod(values)
        fact = factors(values)
        left, right = 1, multipliers[-1]
        measured = direct(a, m, left, right)
        assert measured == by_y(a, m, left, right) == by_divisor(fact, m, left, right)
        if len(values) == 1:
            literal = []
            for j in range(1, STEPS+1):
                passes = 0
                for y in range(cut(a, m, left)+1, cut(a, m, right)+1):
                    for x in range(a):
                        passes += y*prod(range(x-2*j+1, x+1)) % a == 0
                        nested += 1
                literal.append(passes)
            assert literal == measured
        expected = [n for n in values if fmpz(n).is_prime()]
        assert read(measured) == sum(a//p for p in expected) % (1 << 26)
        assert read(measured) % (1 << m) == len(expected)
        scans += a
    print("Direct x, literal pairs and CPU", scans, nested, process_time()-start)


def mixed():
    for m, indices in ((127, [8, 9, 11]), (311, [206, 207, 217])):
        marks = [29*(FIRST+6*i)**2 for i in indices]
        values = [1+(h << m) for h in marks]
        start = process_time()
        fact = factors(values)
        split = process_time()
        actual = []
        for left, right in zip([1]+marks[:-1], marks, strict=True):
            counts = by_divisor(fact, m, left, right)
            actual.append(read(counts))
            assert counts[0]//2 % 2 == actual[-1] % 2
        end = process_time()
        statuses = [int(pow(3, (n-1)//2, n) == n-1) for n in values]
        proved = process_time()
        assert actual == statuses
        print("m, primes, factored profile / projection / direct Proth CPU",
              m, [i for i, b in zip(indices, actual) if b], split-start, end-split, proved-end)


def shared():
    # Choose two multipliers with a known shared factor and bounded extra valuation.
    cases = 0
    for m in range(17, 32, 2):
        h = 29
        n = 1+(h << m)
        p = int(min(p for p, e in fmpz(n).factor()))
        if p >= 1024 or (h+p)*p >= 1 << m:
            continue
        other = 1+((h+p) << m)
        if min(p for p, e in fmpz(other).factor()) <= 30:
            continue
        assert gcd(n, other) == p
        fact = factors([n, other])
        result = by_divisor(fact, m, 1, h+p)
        assert read(result) % (1 << min(m, 26)) == 0
        cases += 1
    print("Shared cases", cases)
    assert cases > 0


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    mixed()
    shared()
    short_power_tests()
    print("Total CPU", process_time()-start)
