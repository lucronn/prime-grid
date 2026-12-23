"""Check the conductor bounds, linear norms and cubic-generator examples."""

from collections import defaultdict
from math import gcd, isqrt, lcm

from flint import fmpz, fmpz_poly


def verify_bounds():
    # Raise each comparison to the thousandth power for the prize interval.
    limit = 10**100_001
    assert 2**332_199 > limit
    assert 100_100**19_999 > 2*limit
    assert 320**(2*19_999) > 4*limit
    assert 2**(17*19_999) > limit
    assert 37_000**2 > 1_328_800_000
    large_count = 2*(100_100 + 15*320)
    assert large_count == 209_800
    bound = 4**20_000 * 332_200_000**210 * 1_328_800_000**37
    assert bound < 10**14_169
    assert 7*14_169_000 < 99_999_999
    print("Large primes at most", large_count, "and M < 10^14169000")


def linear_controls():
    groups = defaultdict(set)
    conductors = defaultdict(set)
    checks = inequalities = 0
    for m in range(3, 41):
        phi = fmpz_poly.cyclotomic(m)
        simple_primes = [int(p) for p, e in fmpz(m).factor() if e == 1 and p > 2]
        for a in range(2, 7):
            for b in range(1-a, a):
                if gcd(a, b) != 1:
                    continue
                norm = int(phi.resultant(fmpz_poly([a, -b])))
                assert norm**2 >= a**phi.degree()
                checks += 1
                if gcd(norm, m) == 1:
                    factors = fmpz(norm).factor()
                    assert all(p % m == 1 for p, _ in factors)
                    if fmpz(norm).is_prime():
                        conductors[norm].add(m)
                for ell in simple_primes:
                    k = phi.degree() // (ell-1)
                    assert a**((ell-2)*k) < norm * 2**k
                    assert norm < (2*a**ell)**k
                    groups[norm, a, k].add(ell)
                    inequalities += 1
    assert all(max(ps)-min(ps) < 4 and len(ps) <= 2 for ps in groups.values())
    assert all((p-1) % lcm(*ms) == 0 for p, ms in conductors.items())
    shared = sum(len(ms) > 1 for ms in conductors.values())
    print("Linear norms", checks, "prime-divisor bounds", inequalities)
    print("Distinct primes", len(conductors), "with multiple conductors", shared)


def cubic_controls():
    cubic = fmpz_poly([1, 1, 0, 1])
    other = fmpz_poly([1, -1, -1, 0, 1, 1])
    for m, generator, expected in (
        (16, cubic, 17),
        (32, cubic, 449),
        (64, cubic, 204_353),
        (16, cubic*other, 1_649),
        (128, cubic, 42_116_007_041),
    ):
        norm = int(fmpz_poly.cyclotomic(m).resultant(generator))
        assert norm == expected
        if norm >= m**3:
            print("Outside the cube bound", m, norm)
            continue
        assert norm % m == 1 and norm % 3 == 2
        quotient = (norm-1) // m
        s = 1 + (quotient-1) % m
        t = (quotient-s) // m
        delta = s*s - 4*t
        splits = t > 0 and delta >= 0 and isqrt(delta)**2 == delta
        assert (not splits) == bool(fmpz(norm).is_prime())
        print("Conductor, norm, s, t, discriminant, splits", m, norm, s, t, delta, splits)


if __name__ == "__main__":
    verify_bounds()
    linear_controls()
    cubic_controls()
