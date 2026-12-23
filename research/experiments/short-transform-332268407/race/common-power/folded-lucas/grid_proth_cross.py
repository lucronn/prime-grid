"""Exact reduced-scale Proth batch test by collisions at two adjacent root orders."""
from math import prod
from statistics import median
from time import process_time, process_time_ns

from flint import ctx, fmpz, fmpz_poly

X = fmpz_poly([0, 1])


def split(polynomial):
    coefficients = polynomial.coeffs()
    return fmpz_poly(coefficients[::2]), fmpz_poly(coefficients[1::2])


def square_each_root(polynomial):
    """Send each root a to a², keeping multiplicities."""
    even, odd = split(polynomial)
    return (-1)**polynomial.degree() * (even*even - X*odd*odd)


def paired_polynomial(r, modulus=None):
    """Roots (-1)^j (2 - 2 cos(2 pi j / 2^r))^(2^(r-1)), 1 <= j <= 2^(r-1)."""
    even, odd = X-4, X-2
    for _ in range(2, r):
        even *= odd
        odd = odd*odd-2
        if modulus:
            even %= modulus
            odd %= modulus
    for _ in range(r-1):
        even = square_each_root(even)
        odd = square_each_root(odd)
        if modulus:
            even %= modulus
            odd %= modulus
    return even * ((-1)**odd.degree() * odd(-X))


def selector(polynomial, modulus=None):
    even, odd = split(polynomial)
    if modulus:
        even %= modulus
        odd %= modulus
    # Reduction may change the sign of this integer lift, preserving divisibility.
    return abs(even.resultant(odd))


def shared(r, labels):
    modulus = prod(labels)
    result = selector(paired_polynomial(r, modulus), modulus)
    return [result % n == 0 for n in labels]


def direct(_r, labels):
    return [pow(3, (n-1)//2, n) == n-1 for n in labels]


def collision(n, D, polynomial):
    """Check the original sums and the folded roots in a small prime field."""
    x = next(t for t in range(2, n) if pow(t, D, n) == n-1)
    H = [pow(x, 2*i, n) for i in range(D)]
    assert len(set(H)) == D
    sums = {(a+x*b) % n for a in H for b in H}
    assert len(sums) < D*D
    values = [pow(1-H[j], D, n) for j in range(1, D//2+1)]
    unfolded = fmpz_poly([1])
    for a in values:
        unfolded = (unfolded*(X-a)) % n
    assert (polynomial-unfolded) % n == 0
    assert any((a+b) % n == 0 for j, b in enumerate(values) for a in values[:j])


def valuation(r):
    D = 1 << r
    return (5*D*D - (3*r+9)*D + 4)//12


def verify():
    primes = negatives = 0
    for r in range(2, 8):
        D = 1 << r
        polynomial = paired_polynomial(r)
        result = selector(polynomial)
        full = polynomial.resultant(polynomial(-X))
        assert full == (1 << (D//2))*polynomial[0]*result**2
        v = valuation(r)
        odd_part = result >> v
        assert odd_part << v == result and odd_part % 2 == 1
        labels = list(range(2*D+1, (D-1)**2, 2*D))
        truth = [bool(fmpz(n).is_prime()) for n in labels]
        assert [odd_part % n == 0 for n in labels] == truth
        if labels:
            assert shared(r, labels) == truth
        for n, yes in zip(labels, truth):
            if yes:
                collision(n, D, polynomial)
                primes += 1
            else:
                negatives += 1
        print("D, v2, odd bits, primes, labels", D, v, odd_part.bit_length(),
              sum(truth), len(labels))
    assert (primes, negatives) == (30, 84)
    # Check the prize-size exponents using only small integers.
    r = 166_096_418
    assert 2*r-3 == 332_192_807+26 and 2+3*((1 << 26)-1) < 3*(1 << 26)
    assert 3*r-34 == 498_289_220


def benchmark():
    for r in range(5, 9):
        D = 1 << r
        labels = [n for n in range(2*D+1, (D-1)**2, 2*D) if n % 24 == 17]
        truth = [bool(fmpz(n).is_prime()) for n in labels]
        times = {shared: [], direct: []}
        repeats = {}
        for test in times:
            before = process_time_ns()
            assert test(r, labels) == truth
            elapsed = process_time_ns()-before
            repeats[test] = max(1, min(4096, 2_000_000//max(1, elapsed)))
        for trial in range(7):
            for test in ((direct, shared) if trial % 2 else (shared, direct)):
                before = process_time_ns()
                for _ in range(repeats[test]):
                    result = test(r, labels)
                elapsed = process_time_ns()-before
                assert result == truth
                times[test].append(elapsed/repeats[test]/1000)
        a, b = median(times[shared]), median(times[direct])
        print("D, labels, primes, shared us, direct us, ratio", D, len(labels),
              sum(truth), round(a, 3), round(b, 3), round(a/b, 2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    verify()
    benchmark()
    print("CPU seconds", process_time()-started)
