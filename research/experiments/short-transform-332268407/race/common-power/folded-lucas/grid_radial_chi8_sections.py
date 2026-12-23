"""Finite digit-split rank lower bound for the revised radial Eisenstein coefficients."""
from math import gcd, prod
from time import process_time

from flint import ctx, fmpz, nmod_mat
from gmpy2 import powmod

from grid_radial_eisenstein import witness_field
from grid_strip_holdout import small_primes


def auxiliary_primes(r):
    """Certify h = 1 + (8i+4)r using the known prime factor r of h-1."""
    length = 50_000
    keep = bytearray([1]) * length
    for prime in small_primes(32_768):
        if prime == 2:
            continue
        start = -(4*r + 1) * pow(8*r, -1, prime) % prime
        keep[start::prime] = bytes(1 + (length - 1 - start) // prime)

    multipliers = []
    for i, live in enumerate(keep):
        if not live:
            continue
        k = 8*i + 4
        h = 1 + k*r
        assert 2**512 < h < (r+1)**2 and h % 8 == 5
        if powmod(2, h-1, h) == 1 and gcd(powmod(2, k, h) - 1, h) == 1:
            multipliers.append(k)
        if len(multipliers) == 256:
            break
    stats = len(multipliers), multipliers[-1], sum(multipliers)
    assert stats == (256, 349_740, 41_301_928)
    print("Number of primes, last k, sum k", *stats)
    return prod(1 + k*r for k in multipliers)


def size_checks(r, h):
    assert h.bit_length() == 135_307
    assert 4*h > 5*(2**135_306 + 1)
    p = 524_287
    assert fmpz(p).is_prime()
    # Strict upper exponents for the revised walk step and congruence modulus.
    step = 3 + 110_852_886 + 35 + 377_192
    modulus = step + p.bit_length() + (h**3).bit_length()
    assert modulus == 111_636_055
    walk_span = 221_245_904 - 2 - 377_192 + 110_852_885
    assert walk_span > 330_000_001
    baseline = 330_000_000
    smallest_cut, largest_cut = 112_000_000, 218_000_000
    count = baseline - modulus - 1
    assert count > 218_000_000
    assert largest_cut + modulus + 1 < baseline
    assert modulus - smallest_cut + 2 < -465
    assert smallest_cut <= 325_000 * 511 <= 325_000 * 512 <= largest_cut
    print("Walk span lower exponent, modulus upper exponent, count lower exponent",
          walk_span, modulus, count)
    # 0.7 > log(2). Each part of the bound on a bad diagonal is < 2^-465.
    y = (332_192_810 + 44) // 2
    assert p*(10 + 7*y) * 2**465 < 10*(r-1)
    assert y - count < -465
    # The grouped construction fixes k modulo four and the larger screen.
    p = 1_048_583
    assert p > 2**20 and fmpz(p).is_prime()
    step = 3 + 110_852_886 + 35 + 1_510_927
    modulus = step + p.bit_length() + (h**3).bit_length()
    walk_span = 221_245_904 - 2 - 1_510_927 + 110_852_885
    count = baseline - modulus - 1
    assert walk_span > baseline + 1 and count > 217_000_000
    assert modulus - 113_000_000 + 2 < -465 and y - count < -465
    assert p*(10 + 7*y) * 2**464 < 10*(r-1)
    print("Grouped span, modulus and baseline count exponents", walk_span, modulus, count)
    print("Product bits, strict rank lower exponent", h.bit_length(), 135_306)


def divisor_sum(n, r):
    """Independent small check using every positive divisor."""
    divisors = [1]
    for prime, exponent in fmpz(n).factor():
        divisors = [d*int(prime)**j for d in divisors for j in range(exponent + 1)]
    return sum(d if d % 8 in (1, 7) else -d for d in divisors) % r


def scaled(r, p, primes, indices):
    h = prod(primes)
    assert all(fmpz(v).is_prime() and v % 8 == 5 and v % r == 1 for v in primes)
    step = 8*r*3
    modulus = step*p*h**3
    jump = step*h
    c = 1 + step//2
    base = h*h*p*pow(p, -1, h)
    base += p*h**3 * (((c - base)*pow(p*h**3, -1, step)) % step)
    assert base < modulus and base % step == c and base % (h**3) == h*h and base % p == 0
    assert len(set(indices)) == len(indices) and min(indices) >= 0 and max(indices) < h

    for radix in (2, r):
        cut = radix
        while cut < 2*modulus:
            cut *= radix
        suffixes = [base + (-cut*i*jump) % modulus for i in indices]
        assert max(suffixes) < cut and len(set(suffixes)) == len(indices)
        rows = []
        for i in indices:
            prefix = modulus + i*jump
            row = []
            for j, suffix in zip(indices, suffixes):
                n = cut*prefix + suffix
                assert n % step == c and n % 8 == 5 and n % r == 1
                if i == j:
                    assert n % (h**3) == h*h and n % p == 0
                else:
                    assert any(n % v == 0 and n % (v*v) != 0 for v in primes)
                row.append(divisor_sum(n, r))
            rows.append(row)
        assert all(not value for i, row in enumerate(rows)
                   for j, value in enumerate(row) if i != j)
        rank = nmod_mat(rows, r).rank()
        assert rank == sum(bool(row[i]) for i, row in enumerate(rows)) > 1
        print("r, h, radix, cut, side, coefficient rank", r, h, radix, cut, len(rows), rank)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    field = witness_field()
    size_checks(field, auxiliary_primes(field))
    scaled(7, 11, [29], range(29))
    scaled(13, 7, [53], range(53))
    scaled(7, 11, [29, 197], [0, 1, 29, 30, 197, 198, 394, 5712])
    print("Total CPU seconds", process_time() - start)
