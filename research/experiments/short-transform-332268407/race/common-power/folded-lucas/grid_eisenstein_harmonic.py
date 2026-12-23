"""Exact Möbius cancellation of the harmonic roughness test, with a cost bound."""
from fractions import Fraction
from math import comb, gcd, isqrt, lcm, prod

CUTOFF = 75_000_000
FINAL_BITS = 166_096_424


def mobius(limit):
    values = [0] + [1]*limit
    for p in range(2, limit+1):
        if all(p % r for r in range(2, isqrt(p)+1)):
            for j in range(p, limit+1, p):
                values[j] *= -1
            for j in range(p*p, limit+1, p*p):
                values[j] = 0
    return values


def binomial_defect(modulus, k):
    term = comb(modulus-1, k)
    return (1 + term if k % 2 else 1 - term) % modulus


def screen(batch, x, y):
    """Direct exact binomials for small controls with no prime divisor <= x."""
    assert 1 < x < y < x*x and gcd(batch, prod(range(2, x+1))) == 1
    modulus = batch*batch
    weights = mobius(y//(x+1))
    value = 0
    for j in range(1, len(weights)):
        if weights[j]:
            term = binomial_defect(modulus, y//j)
            value += weights[j]*pow(j, -1, modulus)*term
    return value % modulus, modulus//gcd(modulus, value)


def examples():
    for batch, expected in ((11*43, 11), (11**2, 11), (11**2*13*43, 143)):
        modulus = batch*batch
        raw = binomial_defect(modulus, 36)
        corrected, result = screen(batch, 8, 36)
        print("Batch, raw, corrected, raw divisor product, corrected product",
              batch, raw, corrected, modulus//gcd(modulus, raw), result)
        assert result == expected
    assert binomial_defect(473**2, 36) == 0
    assert screen(473, 8, 36)[0] == 20_339


def controls():
    cases = 0
    for x in (4, 6, 8, 10, 12, 15, 16):
        primes = [p for p in range(x+1, 2*x+5) if all(p % r for r in range(2, p))]
        for i, p in enumerate(primes):
            q = primes[(i+1) % len(primes)]
            batch = p*p*q
            for y in range(x+1, x*x):
                corrected, result = screen(batch, x, y)
                expected = [r for r in {p, q} if r <= y]
                assert result == prod(expected)
                assert corrected == sum(batch**2//r for r in expected) % batch**2
                cases += 1
    assert cases == 3549
    print("Exact prime-power controls", cases)


def unique_response():
    # Invert the triangular system directly, without using Möbius inversion.
    limit = 128
    sums = [Fraction(0)]
    for i in range(1, limit+1):
        sums.append(sums[-1]+Fraction(1, i))
    mu = mobius(limit)
    coefficients = [Fraction(0)]
    for d in range(1, limit+1):
        value = sum(coefficients[j]*sums[d//j] for j in range(1, d))
        coefficients.append(1-value)
        assert coefficients[d] == Fraction(mu[d], d)
    print("Triangular equations checked", limit)


def miniature_grid():
    d = 7*13
    coords = [(1, 11), (11, 9), (17, 5), (19, 1)]
    assert all(a*a + 3*b*b == 4*d for a, b in coords)
    A = lcm(5, d, *(a for a, _ in coords))
    x, y = 8, 63
    primes = [p for p in range(x+1, y+1) if all(p % r for r in range(2, p))]
    excluded = 0
    for m in range(1, 33):
        Z = 3**m*A*A
        labels = [1 + Z*(Z+1)*a*a//d for a, _ in coords]
        _, result = screen(prod(labels), x, y)
        expected = {p for p in primes if any(n % p == 0 for n in labels)}
        assert result == prod(expected)
        for n in labels:
            hit = gcd(n, result) > 1
            assert hit == any(n % p == 0 for p in primes)
            excluded += hit
    print("Reduced grid labels and exclusions", 32*len(coords), excluded)


def log_bounds(x):
    """Bounds for log(x) from the atanh series, 1 <= x <= 2."""
    t = (x-1)/(x+1)
    assert 0 <= t <= Fraction(1, 3)
    low = sum(2*t**j/j for j in range(1, 25, 2))
    return low, low + 2*t**25/(25*(1-t*t))


def binary_bounds(n):
    k = n.bit_length()-1
    lo, hi = log_bounds(Fraction(n, 1 << k))
    a, b = log_bounds(Fraction(2))
    return k+lo/b, k+hi/a


def cost():
    # The wheel's interval calculation bounds every label by 10^100000011.
    assert binary_bounds(10)[1]*100_000_011 < 2*FINAL_BITS
    lo = binary_bounds(CUTOFF-1)[0]*(1 << 22)
    hi = binary_bounds(CUTOFF)[1]*(1 << 22)
    upper = 109_724_617
    assert upper-1 < lo < hi < upper < FINAL_BITS < 2*(upper-1)
    d = CUTOFF-1
    mu = mobius(isqrt(d))
    count = sum(mu[i]*(d//(i*i)) for i in range(1, len(mu)))
    assert count == 45_594_560
    print("First stage cutoff, distinct nonzero terms", CUTOFF**2-1, count)
    gap = FINAL_BITS-upper
    assert gap == 56_371_807 and gap+1 < 2**26
    print("Final stage number, cutoff exponent, support exceeds power of 2",
          23, FINAL_BITS, gap-2)
    print("Integer dilation gates exceed power of 2", gap-1-26)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    examples()
    controls()
    unique_response()
    miniature_grid()
    cost()
