"""Check the base-two terminal power on odd ternary cyclotomic labels."""

from flint import arb, ctx, fmpz
from gmpy2 import powmod


def floor_interval(x):
    return int(x.floor().unique_fmpz())


def endpoint(y, b, a, n, degree, bits=64):
    """Read one index from the bit length, then check a machine-word suffix."""
    z = min(y, n - y)
    if not z:
        return False, False
    ratio = arb(z.bit_length()) * arb(2).log() / arb(b).log()
    index = (ratio + arb(1) / 16).floor().unique_fmpz()
    if index is None:
        # Valid powers have distance > 1/32 from a boundary at this precision.
        assert ratio.rad() < arb(1) / 128
        return False, False
    index = int(index)
    if y <= n // 2:
        exponent, multiplier = index, 1
        if index >= 2 * degree:
            return False, False
    else:
        exponent, multiplier = index - degree, a + 1
        if not 0 <= exponent < degree:
            return False, False
        index += degree
    if index % 3 != 1:
        return False, False
    mask = 2**bits - 1
    low = pow(b, exponent, mask + 1) * (multiplier & mask)
    if (low & mask) != (z & mask):
        return False, False
    return True, z == multiplier * b**exponent


def scaled():
    count = hits = partial = roots = 0
    for k in range(1, 5):
        degree = 3**k
        for r in range(1, 11):
            for d in range(1, 75, 2):
                if d % 3 == 0 or d * d >= 3**r:
                    continue
                b = 3**r * d
                a = b**degree
                n = a**2 + a + 1
                y = int(powmod(2, (n - 1) // (3 * degree), n))
                passed, exact = endpoint(y, b, a, n, degree)
                prime = bool(fmpz(n).is_prime())
                assert exact == prime == (pow(y, degree, n) == a)
                count += 1
                hits += prime
                partial += passed
                if d == 1 and r <= 4:
                    value = 1
                    for j in range(3 * degree):
                        _, recognized = endpoint(value, b, a, n, degree)
                        assert recognized == (j % 3 == 1)
                        value = value * b % n
                        roots += 1
    print("Labels, partial matches, primes, root controls", count, partial, hits, roots)


def predicted_index(degree):
    modulus = 3 * degree
    quotient, remainder = divmod(pow(2, degree, modulus**2) + 1, modulus)
    assert remainder == 0 and quotient % 3 == 1
    return quotient % modulus


def fixed_terminal():
    count = primes = 0
    for k in (1, 2, 3):
        degree = 3**k
        index = predicted_index(degree)
        for r in range(2, 20):
            for d in range(1, 80, 2):
                if d % 3 == 0 or d * d >= 3**r:
                    continue
                b = 3**r * d
                a = b**degree
                n = a**2 + a + 1
                y = int(powmod(2, (n - 1) // (3 * degree), n))
                prime = bool(fmpz(n).is_prime())
                assert (y == pow(b, index, n)) == prime
                assert y != pow(b, index + 1, n)
                count += 1
                primes += prime
    print(
        "Fixed index labels, primes, row index", count, primes, predicted_index(3**12)
    )


def binary_index(b, degree):
    modulus = 2 * degree
    quotient, remainder = divmod(pow(3, degree // 2, modulus**2) - 1, modulus)
    assert remainder == 0 and quotient % 2 == 1
    multiplier = degree + 1 if b % 3 == 1 else 1
    return -multiplier * quotient % modulus


def binary():
    count = primes = 0
    for k in range(2, 7):
        degree = 2**k
        for a in range(4, 11):
            for d in range(1, min(101, 2**a), 2):
                if d % 3 == 0:
                    continue
                b = d << a
                n = b**degree + 1
                index = binary_index(b, degree)
                y = int(powmod(3, (n - 1) // (2 * degree), n))
                prime = bool(fmpz(n).is_prime())
                assert (y == pow(b, index, n)) == prime
                count += 1
                primes += prime
    b, degree = 1088, 2**25
    index = binary_index(b, degree)
    assert b == 17 << 6 and index < degree
    digits = 1 + floor_interval(
        (degree * arb(b).log() + arb("0 +/- 1e-20")) / arb(10).log()
    )
    trials = 0
    for t in range(1, 100_001):
        q = 1 + 2 * degree * t
        if fmpz(q).is_prime():
            assert pow(b, degree, q) != q - 1
            trials += 1
    print(
        "Proth labels, primes, digits, index, trailing zeros",
        count,
        primes,
        digits,
        index,
        6 * index,
    )
    print("Proth eligible trial primes, upper bound", trials, q)


def prize():
    b, degree = 3159, 3**15
    assert b == 3**5 * 13 and 13**2 < 3**5
    index = predicted_index(degree)
    assert 0 < index < degree
    print("Predicted index, low 64 bits", index, pow(b, index, 2**64))
    # Both corrections log(1 + 1/A) and log(1 + 1/A + 1/A²) lie in this ball.
    mass = 2 * degree * arb(b).log() + arb("0 +/- 1e-20")
    digits = 1 + floor_interval(mass / arb(10).log())
    full = floor_interval((mass - arb(3).log()) / arb(2).log())
    early = floor_interval((mass - arb(3 * degree).log()) / arb(2).log())
    print(
        "Digits, binary squarings full, early, difference",
        digits,
        full,
        early,
        full - early,
    )
    trials = 0
    for t in range(1, 100_001):
        q = 1 + 6 * degree * t
        if fmpz(q).is_prime():
            a = pow(b, degree, q)
            assert (a * a + a + 1) % q
            trials += 1
    print("Eligible trial primes, upper bound", trials, q)
    for d in (5, 5 + 6 * (2**27 - 1)):
        assert d**2 < 3**197 and d < 2**197
        mass = 2 * 3**12 * arb(d * 3**197).log() + arb("0 +/- 1e-20")
        print("Row endpoint d, digits", d, 1 + floor_interval(mass / arb(10).log()))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    scaled()
    fixed_terminal()
    prize()
    binary()
