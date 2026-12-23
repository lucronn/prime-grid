"""Signed quartic criterion, independent coefficient checks and controls."""

import resource
from math import gcd, isqrt, prod

from flint import ctx, fmpz, nmod_poly

from grid_inspector_union import ARCHIVE, VARIABLE, P, fixed


def sign(d):
    return (0, 1, -1)[d % 3]


def paired(n):
    """Pair d with n/d, whose sign is opposite when n = 2 modulo 3."""
    assert n % 3 == 2
    return sum(sign(d) * (d - n // d) for d in range(1, isqrt(n) + 1) if n % d == 0)


def theta_control():
    """Count all signed representations by an independent integer convolution."""
    cap = 22**4 + 1
    modulus = 2**61 - 1
    assert (2 * isqrt(cap) + 1) ** 4 < modulus

    def unary(scale):
        data = [0] * (cap + 1)
        data[0] = 1
        for j in range(1, isqrt(cap // scale) + 1):
            data[scale * j * j] = 2
        return nmod_poly(data, modulus)

    counts = unary(1).pow_trunc(3, cap + 1) * unary(3)
    total = hits = 0
    for base in range(2, 23, 2):
        if base % 3 == 0:
            continue
        n = 1 + base**4
        count = int(counts[n])
        assert count == -12 * paired(n)
        assert (count == 12 * (n - 1)) == bool(fmpz(n).is_prime())
        total += 1
        hits += count == 12 * (n - 1)
    print("Exact theta coefficients, primes", total, hits)


def reduced():
    stats = [0] * 4
    cases = composites = 0
    for p in (5, 7, 11, 13, 17, 19, 23, 29):
        for n in range(1 + 4 * p**4, 3_500_000, 6 * p**4):
            cases += 1
            value = paired(n)
            if fmpz(n).is_prime():
                assert value == 1 - n
                continue
            composites += 1
            for j in range(1, 5):
                stats[j - 1] += value % (p**j) == 0
    assert paired(842_501) == -760_000 and not fmpz(842_501).is_prime()
    for p, base in ((5, 70), (7, 182)):
        n = base**4 + 1
        value = paired(n)
        assert base % p == 0 and not fmpz(n).is_prime()
        assert value % (p**3) == 0 and value % (p**4) != 0
    print(
        "Outside hypothesis, composites, passes at powers 1 through 4",
        cases,
        composites,
        stats,
    )


def certified_controls():
    # n = r * q^e. Verify every supplied prime, including the large cofactors.
    probes = (
        (651, 1, 0),
        (38_211, 1, 0),
        (19_617, 17, 1),
        (22_881, 17, 1),
        (228_047, 41, 1),
        (330_069, 17, 2),
    )
    for offset, q, e in probes:
        p = (1 << 201) + offset
        n = 1 + (2 * p) ** 4
        assert p > (128 * 16) ** 15 and fmpz(p).is_prime()
        r, rem = divmod(n, q**e)
        assert rem == 0 and r > q and n % 3 == 2
        if e:
            assert fmpz(q).is_prime() and fmpz(r).is_prime()
        else:
            # Pocklington with the known factor p^4 of n−1.
            assert p**8 > n and pow(2, n - 1, n) == 1
            assert gcd(pow(2, (n - 1) // p, n) - 1, n) == 1
        divisors = [u * q**j for u in (1, r) for j in range(e + 1)]
        value = sum(sign(d) * d for d in divisors)
        assert (value % p**4 == 0) == (value == 1 - n) == (e == 0)
        print(
            "Control",
            offset,
            n.bit_length(),
            "bits, small part",
            q**e,
            "passes",
            e == 0,
        )


def grid():
    assert fixed(3) and all(r % 3 for r in VARIABLE)
    extra = prod(VARIABLE)
    assert extra.bit_length() == 61_025
    d_bits = 12 + 4 * (sum(ARCHIVE) - P + extra.bit_length())
    assert d_bits == 2_077_188 and 15 * (7 + d_bits) < P - 1
    print("D bits at most", d_bits, "required P bit exponent below", 15 * (7 + d_bits))


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (8, 9))
    ctx.threads = 1
    grid()
    theta_control()
    reduced()
    certified_controls()
