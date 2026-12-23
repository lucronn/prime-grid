"""Check an exact prime-count formula and its degree on the screened denominator grid."""

from itertools import combinations
from math import gcd, lcm, prod
from time import process_time

from flint import ctx, fmpq, fmpz, fmpz_poly

from grid_parallel_pellfirst import LIMIT, B, S, axes, numerator, products
from grid_strip_holdout import small_primes

BASE = 2**12 * 3**6
MODULUS = 7 * BASE
SURVIVORS = 20_657_534
X = fmpz_poly([0, 1])


def weight(residue, base=BASE):
    """Lift weights from the 5 mod 12 progression and the five allowed residues mod 7."""

    def local(roots, modulus):
        polynomial = prod(X + root for root in roots)
        constant = int(polynomial[0])
        quotient = (polynomial - constant) // X
        return (X - residue) * quotient * pow(constant, -1, modulus)

    first = local(range(5, 54, 12), base)
    allowed = [i for i in range(1, 7) if (i + residue) % 7]
    assert len(allowed) == 5
    second = local(allowed, 7)
    inverse = pow(base, -1, 7)
    coefficients = []
    for i in range(6):
        low = int(first[i]) % base
        coefficients.append(low + base * ((int(second[i]) - low) * inverse % 7))
    result = fmpz_poly(coefficients)
    assert result(residue) % (7 * base) == 0

    # A polynomial of degree at most five is determined on a progression by six
    # consecutive values via integer finite differences, even for a composite base.
    count = X * ((result(residue) - result(-X)) // (X + residue))
    assert count.degree() == 5 and count(0) == 0
    assert all(count(i) % base == 1 for i in range(5, 66, 12))
    assert all(count(i) % 7 == 1 for i in allowed)
    return result


def target():
    residue = numerator(MODULUS)
    assert residue == 12_419_072 and residue % 7 == 1
    polynomial = weight(residue)
    assert SURVIVORS < MODULUS < 2**25
    assert sum(int(polynomial[i]) << (64 * i) for i in range(6)) < 2**348
    assert B + S - 64 - 348 - 25 == 332_192_439
    print(
        "Target modulus, A residue, coefficients in ascending order",
        MODULUS,
        residue,
        polynomial.coeffs(),
    )


def interpolation_bound(points):
    """Common denominator of the interpolation formula before cancelling numerators."""
    return lcm(*(prod(abs(a - b) for b in points if a != b) for a in points))


def minimality():
    cells = ((29, 1), (5, 13), (5, 37), (41, 37), (41, 157), (20021, 1), (29, 1093), (1, 25937))
    support = [p for p in small_primes(1 << 21) if p % 4 == 1 and pow(2, B, p) == p - 1]
    assert len(support) == 219
    rows = axes(support[::2], 33, 8192)
    cols = axes(support[1::2], 31, 4096)
    trials = set(small_primes(LIMIT)).union(support)
    for r, c in cells:
        assert any(r in row and c in col for row, col in zip(rows, reversed(cols), strict=True))
        a = r * c
        assert numerator(a) == 0
        # A mod (pa) divided by a equals A/a mod p, even when p divides a.
        assert all((1 + numerator(p * a) // a) % p for p in trials)

    labels = [r * c for r, c in cells]
    for degree, expected in ((4, 497_664), (5, 41_803_776)):
        bound = gcd(*(interpolation_bound(points) for points in combinations(labels, degree + 1)))
        # Every admissible modulus is coprime to each denominator a since P(0) = 0.
        limit = bound // gcd(bound, prod(labels))
        assert limit == expected and gcd(limit, prod(labels)) == 1
        print("Degree, common denominator, modulus bound", degree, bound, limit)
    # Increasing the binary precision by one bit attains the second bound.
    weight(numerator(2 * MODULUS), 2 * BASE)


def nearest(value):
    return (2 * value.numerator + value.denominator) // (2 * value.denominator)


def reciprocal_control(b, s, expected):
    """Exercise the full weight on exact reciprocal sums supplied by FLINT classifications."""
    step = (1 + (1 << b)) << s
    support = [p for p in small_primes(LIMIT) if p % 4 == 1 and pow(2, b, p) == p - 1]
    selected = [a for a in products(support, 40) if a % 3 == 2 and (step + a) % 7]
    polynomial = weight(step % MODULUS)
    multiplier = polynomial(step)
    assert multiplier % MODULUS == 0
    total = fmpq(0)
    count = 0
    for a in selected:
        assert a % 12 == 5 and a % 7 and step % a == 0
        label = 1 + step // a
        correction = polynomial(-a)
        assert (multiplier - correction) % (MODULUS * label) == label
        assert 2 * len(selected) * abs(correction) < label
        if fmpz(label).is_prime():
            total += fmpq(1, label)
            count += 1

    decoded = nearest(multiplier * total) % MODULUS
    assert (len(selected), count) == expected and decoded == count
    print("Reciprocal control b, s, labels, primes, decoded", b, s, len(selected), count, decoded)


def first_zero(step, prime):
    """Add the normalized binomial terms modulo the prime until the first zero prefix."""
    term = partial = 1
    for j in range(1, prime):
        term = -term * (step - j + 1) * pow(j, -1, prime) % prime
        partial = (partial + term) % prime
        if partial == 0:
            return j
    raise AssertionError("Expected a zero prefix before the prime index")


def bernoulli_controls():
    """Compute the actual rational sum on tiny inputs with a 12-residue decoder."""
    for b, s, indices in ((6, 8, (5, 65)), (2, 6, (5,)), (2, 8, (5,))):
        step = (1 + (1 << b)) << s
        delta = fmpq.bernoulli(step // 2) - fmpq.bernoulli(step)
        assert (step + 4) % 12 == 0
        for size in range(1, len(indices) + 1):
            for selected in combinations(indices, size):
                labels = [1 + step // a for a in selected]
                primes = [n for n in labels if fmpz(n).is_prime()]
                power_sum = sum(fmpz(step + a) ** step for a in selected)
                value = delta * (size - power_sum)
                assert (value - sum(fmpq(1, p) for p in primes)).denominator == 1
                error = sum(fmpq(a - 4, n) for a, n in zip(selected, labels, strict=True))
                assert error < fmpq(1, 2)
                decoded = (5 * nearest((step + 4) * value)) % 12
                assert decoded == len(primes)
                print("Bernoulli labels, decoded", labels, decoded)
                if size == 1 and primes:
                    a, prime = selected[0], primes[0]
                    assert first_zero(step, prime) == prime - a
                    print("First zero prefix for a, p, degree", a, prime, prime - a)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    ctx.threads = 1
    start = process_time()
    target()
    minimality()
    for trial in (
        (330, 186, (143, 0)),
        (630, 320, (1266, 12)),
        (450, 250, (326, 2)),
        (210, 112, (176, 2)),
    ):
        reciprocal_control(*trial)
    bernoulli_controls()
    print("CPU seconds", process_time() - start)
