"""Test an explicit quintic prediction for a quartic Aurifeuillean family."""

from collections import Counter
from math import gcd
from time import process_time

from flint import ctx, fmpz, fmpz_poly

Z = fmpz_poly([0, 1])
PHI = Z**4 + Z**3 + Z**2 + Z + 1
SQRT5 = 1 + 2 * (Z + Z**4)


def label(t):
    return 25 * t**4 + 25 * t**3 + 15 * t**2 + 5 * t + 1


def alpha(t, i=1):
    """Cyclotomic generator with Z mapped to Z^i."""
    z = Z**i % PHI
    return (1 + t * z * (1 + 2 * (z + z**4))) % PHI


def prediction(t):
    """For 3 not dividing t, return the necessary residue for 3^((N-1)/10)."""
    n = label(t)
    if t % 3 == 0:
        raise ValueError("prediction needs t coprime to three")
    sign = -1 if n % 4 == 1 else 1
    power = 4 if t % 3 == 1 else 2
    return sign * pow(5 * t**2, power, n) % n


def check_jacobi(t, p):
    """Compute the fifth power of the Gauss sum in two exact ways."""
    r = 5 * t**2 % p
    character = {pow(r, 2 * i, p): i for i in range(5)}
    chi = [0] + [character[pow(x, (p - 1) // 5, p)] for x in range(1, p)]
    actual = fmpz_poly([p])
    expected = fmpz_poly([-1])
    for u in (1, 2, 3):
        counts = [0] * 5
        for x in range(2, p):
            counts[(u * chi[x] + chi[(1 - x) % p]) % 5] += 1
        actual = actual * fmpz_poly(counts) % PHI
    for v in range(1, 5):
        expected = expected * alpha(t, pow(v, -1, 5)) ** (5 - v) % PHI
    assert actual == expected


def direct_checks():
    assert (SQRT5**2 - 5) % PHI == 0
    for t, j in ((0, 0), (1, 4), (-1, 2)):
        assert ((alpha(t)**16 - Z**j) % PHI) % 3 == 0
    counts = Counter()
    joint = Counter()
    exact = 0
    for t in range(-6000, 6001):
        if not t:
            continue
        n = label(t)
        r = 5 * t**2
        assert n * label(-t) == r**4 + r**3 + r**2 + r + 1
        assert pow(r, 5, n) == 1 and gcd(r - 1, n) == 1
        z = r**2 % n
        assert (1 + t * z * (1 + 2 * (z + pow(z, 4, n)))) % n == 0
        prime = bool(fmpz(n).is_prime())
        fifth = pow(3, (n - 1) // 5, n)
        expected = pow(r, (0, 3, 4)[t % 3], n)
        counts[prime, fifth == expected] += 1
        if t % 3:
            tenth = pow(3, (n - 1) // 10, n)
            joint[prime, tenth == prediction(t)] += 1
        if prime and n < 120_000:
            assert PHI.resultant(alpha(t)) == n
            check_jacobi(t, n)
            exact += 1
    assert counts == {(True, True): 1337, (False, False): 10663}
    assert joint == {(True, True): 902, (False, False): 7098}
    assert exact == 9
    print("Prime, quintic match", counts)
    print("Prime, combined match", joint)
    print("Exact Gauss powers checked", exact)


def smooth_checks():
    counts = Counter()
    saved = Counter()
    for a in range(25):
        for b in range(11):
            width = (1 << a) * 5**b
            for t in (width, -width):
                n = label(t)
                prime = bool(fmpz(n).is_prime())
                e = (n - 1) // 10
                power = pow(3, e, n)
                assert (power == prediction(t)) == prime
                assert n % 12 == (5 if a >= 2 else 11)
                order = 5 * width
                d = width // gcd(width, 2)
                cofactor, remainder = divmod(e, d)
                assert remainder == 0
                witness = pow(3, cofactor, n)
                if a == 1:
                    witness = -witness % n
                expected = -prediction(t) % n if a == 1 else prediction(t)
                assert (pow(witness, d, n) == expected) == prime
                if prime:
                    assert pow(witness, order, n) == 1
                    for q in (2, 5):
                        if order % q == 0:
                            assert pow(witness, order // q, n) != 1
                counts[a >= 2, prime] += 1
                saved[(n - 1).bit_length() - e.bit_length()] += 1
    assert counts == {
        (True, True): 29,
        (True, False): 477,
        (False, True): 9,
        (False, False): 35,
    }
    assert saved == {3: 394, 4: 156}
    print("a at least two, prime", counts)
    print("Squarings saved from a full Fermat power", saved)


def cubic_checks():
    counts = Counter()
    for sign in (-1, 1):
        for u in range(1, 513):
            width = 5 * u**3 - 5 * sign * u**2 + 3 * u - sign
            q = 1 + 5 * width * u
            assert q == label(-sign * u)
            t = sign * width
            n = label(t)
            assert n % q == 0 and 0 < u < width
            cofactor = (n - 1) // (5 * width)
            assert (u + cofactor + 2 * sign) % 5 == 0
            # The congruence contradiction covers every u except multiples of 15.
            if u % 15 == 0 or not fmpz(q).is_prime():
                continue
            r = 5 * width**2
            assert r * 5 * u**2 % q == 1
            assert t % 3 != 0
            j = (0, 3, 4)[t % 3]
            small_j = (0, 3, 4)[(-sign * u) % 3]
            assert (j * u + small_j * cofactor) % 5 != 0
            assert pow(3, (n - 1) // 5, q) != pow(r, j, q)
            counts[u % 3 == 0] += 1
    assert counts == {False: 106, True: 53}
    print("Cubic contradictions by whether 3 divides u", counts)


def split_checks():
    total = 0
    for d in range(3, 32, 2):
        if d % 5 == 0:
            continue
        u = pow(d, -1, 5)
        sign = 1 if d % 5 in (1, 4) else -1
        for c in range(-14, 15):
            if not c:
                continue
            t = 5 ** ((d - 1) // 2) * c**d
            x = c * SQRT5 * Z**u % PHI
            assert (1 + x**d) % PHI == alpha(t)
            quotient = fmpz_poly([1])
            for _ in range(d - 1):
                quotient = (1 - x * quotient) % PHI
            left = PHI.resultant(1 + x)
            right = PHI.resultant(quotient)
            assert left == label(sign * c) and min(left, right) > 1
            assert left * right == label(t)
            total += 1
    assert total == 336
    print("Verified algebraic splits", total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    direct_checks()
    smooth_checks()
    cubic_checks()
    split_checks()
    print("CPU seconds", process_time() - start)
