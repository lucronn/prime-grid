"""Project sextic Jacobi symbols to a period obtained from a single resultant."""

from collections import Counter
from hashlib import sha256
from itertools import product
from math import prod
from random import Random
from time import process_time

from flint import ctx, fmpz, fmpz_poly

from proth_diffusion_fareywindowbox import norm_gcd
from proth_diffusion_fareywindowradix import AC, FIRST, LAST, Y_BITS


def _norm(d, polynomial):
    if d <= 0 or d % 64 != 32 or d % 3 == 2:
        raise ValueError("Expected positive D with v_2(D)=5 and D mod 3 in {0,1}")
    if not 0 <= polynomial.degree() <= 5:
        raise ValueError("Expected a nonzero polynomial of degree at most five")
    return abs(fmpz_poly([1, 0, 0, 0, 0, 0, d]).resultant(polynomial))


def period(d, coeffs):
    """Return 4 times the absolute resultant. Coefficients are in increasing order."""
    return 4*int(_norm(d, fmpz_poly(list(coeffs))))


def _strip(norm, d):
    """Discard the redundant dyadic power and any odd prime support shared with D."""
    power = int(norm & -norm)
    odd = norm // power
    if odd.gcd(d) != 1:
        common = odd.gcd(pow(fmpz(d), odd.bit_length(), odd))
        odd //= common
    return odd if power == 1 else 4*odd


def reduced_period(d, coeffs):
    """Return a period dividing the absolute resultant, without factoring."""
    return int(_strip(_norm(d, fmpz_poly(list(coeffs))), d))


def projected(d, coeffs, exponent=Y_BITS):
    """Jacobi G(2^exponent) / (1+D 2^(6 exponent)), using only the short projection."""
    if exponent < 0:
        raise ValueError("Expected a nonnegative exponent")
    polynomial = fmpz_poly(list(coeffs))
    if not polynomial:
        return 0
    modulus = _strip(_norm(d, polynomial), d)
    z = pow(fmpz(2), exponent, modulus)
    if 2*z > modulus:
        z -= modulus
    return int(polynomial(z).jacobi(1+d*z**6))


def certificates():
    # Factoring a few small norms here only checks the theorem for the radical period.
    deltas = (-127, -4, -1, 0, 1, 2, 3, 18)
    raw = compact = radical = zeros = negative = 0
    for s in (1, 3, FIRST, LAST):
        d = AC*s*s
        for coeffs in product((-1, 0, 1), repeat=6):
            if not any(coeffs):
                continue
            modulus = reduced_period(d, coeffs)
            norm = period(d, coeffs)//4
            assert norm % modulus == 0
            if s == 1:
                squarefree = prod(int(p) for p, _ in fmpz(norm).factor() if d % p)
                small = squarefree if norm % 2 else 4*squarefree
                assert modulus % small == 0
            for z in deltas:
                expected = direct(d, coeffs, z)
                zeros += expected == 0
                negative += expected == -1
                assert value(d, coeffs, z+norm) == expected
                assert value(d, coeffs, z-modulus) == expected
                raw += 1
                compact += 1
                if s == 1:
                    assert value(d, coeffs, z+small) == expected
                    radical += 1
    print("Norm, compact, radical, negative, zero checks", raw, compact, radical, negative, zeros)
    assert [direct(928, [1, 2], z) for z in (0, 62, 124)] == [1, -1, 1]
    assert reduced_period(928, [1, 2]) == 124


def direct(d, coeffs, z):
    """Ordinary integer reciprocity with a positive odd denominator."""
    denominator = 1+d*z**6
    top = sum(c*z**j for j, c in enumerate(coeffs)) % denominator
    sign = 1
    while top:
        while top % 2 == 0:
            top //= 2
            if denominator % 8 in (3, 5):
                sign = -sign
        if top % 4 == denominator % 4 == 3:
            sign = -sign
        top, denominator = denominator % top, top
    return sign if denominator == 1 else 0


def value(d, coeffs, z):
    z = fmpz(z)
    return int(fmpz_poly(list(coeffs))(z).jacobi(1+d*z**6))


def controls():
    rng = Random(2026121811)
    total = 0
    for bits in (1, 8, 32, 93, 256):
        for degree in range(6):
            for _ in range(8):
                s = rng.randrange(1, 1000) | 1
                d = AC*s*s
                coeffs = [rng.randrange(1-2**bits, 2**bits) for _ in range(degree+1)]
                coeffs[-1] = coeffs[-1] or 1
                exponent = rng.choice((0, 1, 3, 53, 127, 512, 4096))
                actual = projected(d, coeffs, exponent)
                assert actual == value(d, coeffs, 1 << exponent)
                total += 1
    for s in (1, FIRST):
        assert projected(AC*s*s, ()) == 0
        assert projected(AC*s*s, [0, 0]) == 0
    print("Power projection checks", total)


def witnesses():
    for i, p, a in ((22909, 99791389, 68485), (6681758, 4656834139, 68241),
                    (66997237, 28547251, 67160)):
        s = FIRST+6*i
        d = AC*s*s
        assert (1+d*pow(2, 6*Y_BITS, p)) % p == 0
        b = 232*s*pow(2, 3*Y_BITS, p)
        sign = next(k for k in (-1, 1) if (a+k*b) % p == 0)
        answer = projected(d, [a, 0, 0, sign*232*s])
        assert answer == 0
        print("Known zero", i, p, sign)


def benchmark():
    rng = Random(2026121812)
    for bits, count in ((64, 1024), (93, 1024), (256, 128), (1024, 32),
                        (4125, 8), (16384, 1)):
        start = process_time()
        labels = []
        for _ in range(count):
            s = FIRST+6*rng.randrange(1 << 26)
            coeffs = [rng.randrange(1-2**bits, 2**bits) for _ in range(6)]
            coeffs[-1] = coeffs[-1] or 1
            labels.append((AC*s*s, coeffs))
        generated = process_time()
        signs = [projected(d, coeffs) for d, coeffs in labels]
        end = process_time()
        for (d, coeffs), sign in zip(labels, signs, strict=True):
            if sign == 0:
                g, _ = norm_gcd(d, coeffs, Y_BITS)
                assert 1 < g < 1 << 24
        digest = sha256(bytes(x+1 for x in signs)).hexdigest()
        print("Height, rows, counts, generation and evaluation ms", bits, count,
              sorted(Counter(signs).items()), round(1000*(generated-start), 4),
              round(1000*(end-generated), 4), digest)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    certificates()
    controls()
    witnesses()
    benchmark()
    print("Total CPU", process_time()-start)
