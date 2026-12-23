"""Smith checks and a pooled resultant for zero-product kernel detection."""

from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz, fmpz_mat, fmpz_mod_poly_ctx, fmpz_poly

from proth_shared import root_product


WHEEL = 232
CLASSES = [a for a in range(1, WHEEL, 2) if fmpz(-58).jacobi(a) == 1]


def check_smith(n, limit):
    kernel = fmpz_mat([[int(x * y % n == 0) for y in range(1, n)]
                       for x in range(1, limit + 1)])
    divisors = [d for d in range(2, limit + 1) if n % d == 0]
    expected = fmpz_mat(limit, n - 1)
    diagonal = fmpz_mat(limit, limit)
    for i, d in enumerate(divisors):
        expected[i, i] = 1
        diagonal[i, i] = fmpz(d).euler_phi()
    assert kernel.snf() == expected
    gram = kernel * kernel.transpose()
    assert gram.snf() == diagonal.snf()
    for x in range(1, limit + 1):
        for y in range(1, limit + 1):
            assert gram[x - 1, y - 1] == gcd(x, y, n) - 1
    if limit == n - 1:
        assert all(c % 2 == 0 for c in kernel.charpoly().coeffs()[:-1])
    return len(divisors)


def pooled(m, multipliers):
    candidates = [1 + ((29 * s * s) << m) for s in multipliers]
    modulus = prod(candidates)
    limit = isqrt(max(candidates))
    periods = limit // WHEEL + 1
    width = max(1, isqrt(periods // len(CLASSES)))
    height = (periods + width - 1) // width
    assert limit <= WHEEL * width * height - 1 < min(candidates)
    offsets = [a + WHEEL * j for j in range(width) for a in CLASSES]
    centers = [WHEEL * width * k for k in range(height)]
    block = root_product(fmpz_mod_poly_ctx(modulus), [-a for a in offsets])
    values = block.multipoint_evaluate(centers)
    residue = 1
    for value in values:
        residue = residue * int(value) % modulus
    index = gcd(modulus, residue)
    labels = [gcd(index, n) for n in candidates]
    survivors = [n for n, g in zip(candidates, labels, strict=True) if g == 1]

    # Independent controls after decoding. The larger examples have colliding centers.
    assert survivors == [n for n in candidates if fmpz(n).is_prime()]
    if m == 9:
        f = root_product(fmpz_poly, [-a for a in offsets])
        g = root_product(fmpz_poly, centers)
        assert int(g.resultant(f)) % modulus == residue
    else:
        assert any(gcd(modulus, c) > 1 for c in centers[1:])
    full = sum(n == g for n, g in zip(candidates, labels, strict=True))
    print("m, count, limit, degree, centers, product bits, index bits, primes, full GCDs",
          m, len(candidates), limit, len(offsets), height, modulus.bit_length(),
          index.bit_length(), len(survivors), full)


def target_size():
    m = 332_192_807
    assert 29 * (3073 + 6 * (2**26 - 1))**2 < 2**63
    assert len(CLASSES) == 56
    assert (m + 63) % 2 == 0
    limit_bits = (m + 63) // 2
    # (degree + height)^2 >= (4 * 56 / 232) * 2^limit_bits.
    lower_bits = limit_bits // 2
    assert 4 * len(CLASSES) * 2**(limit_bits - 2 * lower_bits) > WHEEL
    print("Cutoff exponent, degree plus height strictly above power", limit_bits, lower_bits)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    cases = [*range(3, 66, 2), 81, 105]
    for n in cases:
        half_rank = check_smith(n, isqrt(n))
        full_rank = check_smith(n, n - 1)
        assert full_rank == 2 * half_rank - int(isqrt(n)**2 == n)
        assert (half_rank == 0) == bool(fmpz(n).is_prime())
    print("Smith pairs and binary characteristic polynomials", len(cases) * 2, len(cases))
    pooled(9, range(1, 20, 6))
    for exponent in (21, 23, 25):
        pooled(exponent, range(61, 253, 6))
    target_size()
    print("CPU seconds", round(process_time() - start, 4))
