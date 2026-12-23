"""Bounds on prescribed cyclotomic endpoints and two extended trial screens."""

from math import gcd, prod

from flint import arb, ctx, fmpz, fmpz_poly
from gmpy2 import powmod

P = 22_423_983_996_763


def limits():
    # The first forty binary digits are enough here, with rounding certified by Arb.
    for digits in (99_999_999, 100_000_000, 200_000_000):
        lower = int((digits * arb(10).log() / arb(2).log()).floor().unique_fmpz())
        print(
            "Decimal exponent, floor of binary log, minus 31", digits, lower, lower - 31
        )
    primes = [i for i in range(2, 30) if fmpz(i).is_prime()]
    assert len(primes) == 10
    assert prod(p - 1 for p in primes) > 664_385_622
    for phi_limit, bits in ((350_000_002, 31), (664_385_622, 32)):
        ceiling = phi_limit * prod(primes[:-1]) // prod(p - 1 for p in primes[:-1])
        print("Upper bounds on phi and conductor", phi_limit, ceiling)
        assert ceiling < 1 << bits
    assert 2 * 350_000_002**2 < 2**58
    count = 0
    for m in range(2, 129):
        cyclotomic = fmpz_poly.cyclotomic(m)
        degree = cyclotomic.degree()
        assert m <= 2 * degree**2
        for a in range(2, 10):
            for b in range(1, a):
                value = sum(
                    int(c) * a**i * b ** (degree - i)
                    for i, c in enumerate(cyclotomic.coeffs())
                )
                assert value >= cyclotomic(2) and 4 * value > 2**degree
                count += 1
    print("Homogeneous comparisons", count)


def screen(b, degree, row, length):
    # Every prime divisor is 1 + step*t. Remove composite trial values only.
    step = row * degree
    assert step > 65536
    keep = bytearray([1]) * (length + 1)
    keep[0] = 0
    for p in range(3, 65536, 2):
        if gcd(p, step) != 1 or not fmpz(p).is_prime():
            continue
        root = -pow(step, -1, p) % p
        assert root and (1 + step * root) % p == 0
        keep[root::p] = bytes(1 + (length - root) // p)
    # Compare with the original all-prime schedule on the common prefix.
    original = 0
    for t in range(1, 100_001):
        trial = 1 + step * t
        if fmpz(trial).is_prime():
            assert keep[t]
            original += 1
    assert original == (7_015 if b == 1088 else 10_323)
    tests = 0
    hits = []
    t = keep.find(1)
    while t >= 0:
        trial = 1 + step * t
        x = powmod(b, degree, trial)
        value = x + 1 if row == 2 else x * x + x + 1
        if tests % 1024 == 0:
            assert x == pow(b, degree, trial)
        if value % trial == 0:
            y = pow(b, degree, trial)
            assert (y + 1 if row == 2 else y * y + y + 1) % trial == 0
            print("Divisor", b, t, trial)
            hits.append(trial)
        t = keep.find(1, t + 1)
        tests += 1
    print("Base, products, through, hits", b, tests, 1 + step * length, hits)
    assert hits == ([] if b == 1088 else [P])


def reuse():
    """Use the exact order of 3159 at P to visit every root on the shorter row."""
    assert fmpz(P).is_prime() and P == 1 + 6 * 3**15 * 260_461
    x = 3159
    for _ in range(15):
        x = x**3 % (P * P)
    assert x % P == 1_724_050_890_429
    assert (x * x + x + 1) % (P * P) == 16_301_510_547_365 * P

    # Compare the prescribed long power at this divisor independently.
    conductor = 3**16
    period = conductor * (P - 1)
    a = pow(3159, 3**15, period)
    exponent, remainder = divmod((a * a + a) % period, conductor)
    assert remainder == 0
    actual = pow(2, exponent, P)
    predicted = pow(3159, 11_463_922, P)
    assert (actual, predicted) == (1_029_421_709_115, 20_802_342_440_976)

    degree = 3**12
    root = pow(3159, 27, P)
    assert pow(root, degree, P) != 1 and pow(root, 3 * degree, P) == 1
    step = pow(root, 3, P)
    hits = []
    for branch in (1, 2):
        d = pow(3, -197, P) * pow(root, branch, P) % P
        for _ in range(degree):
            if d % 6 == 5 and d < 6 * 2**27:
                label = powmod(3**197 * d, degree, P)
                assert (label * label + label + 1) % P == 0
                hits.append(d // 6)
            d = d * step % P
    assert len(set(hits)) == len(hits) == 7
    print("Additional positions", sorted(hits))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    limits()
    screen(1088, 2**25, 2, 2**22)
    screen(3159, 3**15, 6, 2**22)
    reuse()
