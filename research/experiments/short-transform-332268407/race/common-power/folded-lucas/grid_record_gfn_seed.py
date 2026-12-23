"""Eighth-power congruence, order projections and a failed small-base certificate."""

from itertools import combinations
from math import gcd, prod

from flint import arb, ctx, fmpz

from grid_record_gfn import RECORDS, verify


def control(prime_factors):
    r = prod(prime_factors)
    f = 2 * r
    n = f**4 + 1
    threshold = 9 if f >= 2**32 else 8
    assert f < 2**64 and all(p % (1 << threshold) == 1 and fmpz(p).is_prime()
                              for p in prime_factors)
    assert fmpz(n).is_prime()
    assert pow(2, r**4, n) == f
    assert pow(r, r**4, n) == 1
    signs = [pow(p, r**4, n) for p in prime_factors]
    assert all(s in (1, n - 1) for s in signs) and prod(signs) % n == 1
    x = pow(r, r**3, n)
    assert x == f * pow(2, -(r**3), n) % n
    witnesses = [pow(x, r // p, n) for p in prime_factors]
    return verify(n, prime_factors, witnesses), signs.count(n - 1)


def full_order(r, factors):
    n = (2 * r)**4 + 1
    x = pow(r, r**3, n)
    return pow(x, r, n) == 1 and all(pow(x, r // p, n) != 1 for p in factors)


def controls():
    # Work with a common two-adic threshold T=9 and keep F < 2^64.
    primes = [p for p in range(513, 180000, 512) if fmpz(p).is_prime()][:20]
    tried = count = success = negatives = 0
    for size in range(1, 4):
        for factors in combinations(primes, size):
            r = prod(factors)
            n = (2 * r)**4 + 1
            tried += 1
            prime = bool(fmpz(n).is_prime())
            assert full_order(r, factors) == prime
            if prime:
                valid, signs = control(factors)
                count += 1
                success += valid
                negatives += signs
    print("Labels, primes, projected certificates, negative signs", tried, count, success, negatives)


def failure():
    factors = (257, 6369793)
    valid, _ = control(factors)
    assert not valid
    r = prod(factors)
    n = (2 * r)**4 + 1
    assert not full_order(r, factors)
    # Removing one extra power of 257 restores a complete order-R checkpoint.
    x = pow(r, r**3 // 257, n)
    assert pow(r, r**4 // 257, n) == 1
    assert verify(n, factors, [pow(x, r // p, n) for p in factors])
    # Independent Pocklington proof with the fully known factorization of n-1.
    for p in (2, *factors):
        assert pow(3, n - 1, n) == 1 and gcd(pow(3, (n - 1) // p, n) - 1, n) == 1
    print("Prime on which the original projection fails", n)


def costs():
    assert min(e for e, _ in RECORDS) >= 200
    lower = sum(e + arb(k).log() / arb(2).log() for e, k in RECORDS)
    upper = lower + arb(2)**-190
    assert 249144619 < 3 * lower and 3 * upper < 249144620
    per_pass = sum(e + k.bit_length() + k.bit_count() - 1 for e, k in RECORDS)
    print("Product counts for R³, R⁴ and 16R⁴", 3 * per_pass, 4 * per_pass, 4 * per_pass + 4)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 140
    controls()
    failure()
    costs()
