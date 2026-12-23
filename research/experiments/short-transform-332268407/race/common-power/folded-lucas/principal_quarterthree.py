"""Test an exact quarter-length certificate and a fourfold exponent range."""

from math import prod
from time import process_time

from flint import fmpz

from principal_window import FIRST
from suffix import schedule, verify


def pooled(a, exponents):
    t = max(exponents)
    assert a >= 3 and a <= min(exponents) <= t <= 4*a
    assert all(m % 4 in (1, 2) for m in exponents)
    modulus = prod((fmpz(3) << m)+1 for m in exponents)
    start = pow(fmpz(5), 3 << (a-1), modulus)
    end = pow(start, 1 << (t-a+1), modulus)
    lower = modulus.gcd(start-1)
    upper = modulus.gcd(end-1)
    assert upper % lower == 0
    return upper//lower, lower


def controls():
    divisors = composite = 0
    for m in range(9, 101):
        n = 1+(3 << m)
        factors = fmpz(n).factor()
        values = [1]
        for p, e in factors:
            assert p.is_prime()
            values = [d*int(p)**j for d in values for j in range(e+1)]
        assert max(values) == n
        step = 1 << ((m+3)//4)
        assert all(d % step != 1 for d in values if 1 < d < n)
        divisors += len(values)-2
        composite += len(values) > 2
    print("Divisor cases, composites, proper divisors", 92, composite, divisors)

    primes = 0
    for m in range(9, 513):
        n = 1+(3 << m)
        a = (m+3)//4
        expected = bool(fmpz(n).is_prime())
        primes += expected
        base = 5
        if expected:
            while pow(base, (n-1)//2, n) != n-1:
                base += 1
        seed = pow(base, 3 << (m-a), n)
        assert verify(3, m, 1, seed, a) == expected
        assert verify(3, m, 1, -seed % n, a) == expected
        assert not verify(3, m, 1, 1, a)
        try:
            verify(3, m, 1, seed, a-1)
        except ValueError:
            pass
        else:
            raise AssertionError("Short certificate escaped its order bound")
    print("Seed checks, primes", 504, primes)
    batches = rows = hits = cancelled = 0
    for a in range(3, 50):
        pool = [m for m in range(a, 4*a+1) if m % 4 in (1, 2)]
        expected = [m for m in pool if fmpz(1+(3 << m)).is_prime()]
        direct = [m for m in pool if pow(5, 3 << (m-1), 1+(3 << m)) == 3 << m]
        assert expected == direct
        value, lower = pooled(a, pool)
        assert value == prod(1+(3 << m) for m in expected)
        batches += 1
        rows += len(pool)
        hits += len(expected)
        cancelled += lower != 1
    print("Pooled batches, rows, hits, nontrivial cancellations", batches, rows, hits, cancelled)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the arithmetic checks")
    begin = process_time()
    controls()
    m = FIRST+1
    assert m % 4 == 0
    print("Exponent, previous and improved squarings", m, schedule(m, 2).order_bits-1,
          (m+3)//4-1)
    print("CPU s", round(process_time()-begin, 5))
