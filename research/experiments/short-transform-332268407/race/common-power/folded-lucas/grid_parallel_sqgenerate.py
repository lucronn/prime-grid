"""A fixed primitive root and a cubic endpoint for 1 + 36 U^4."""
from collections import Counter
from hashlib import sha256
from math import isqrt
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly

from grid_strip_holdout import small_primes


R = 52_397_587
SIZE = 1 << 24
LIMIT = 4_000_000
DIGEST = "d98d7c4ba486172bd56595980be80eda63cfda13ee7dccb38779de0214074ca6"


def endpoint(u):
    """Twice the predicted twelfth root, as a signed integer polynomial."""
    assert u % 3 == 0 and u % 5 in (2, 3)
    sign = 1 if u % 5 == 3 else -1
    i = 6*u*u
    return sign*3*u*(i - 1) - i


def binary_five(index, n):
    """One square and one reduction per bit, folding in a small multiplier."""
    x = fmpz(5)
    for bit in bin(index)[3:]:
        x = x*x
        if bit == "1":
            x *= 5
        x %= n
    return x


def staged(r, b, n):
    """Generate order 4*3^(4r+2) at a prime, then cube down to order 12."""
    x = binary_five(b**4, n)
    for _ in range(4*r + 1):
        x = (x*x % n)*x % n
    return x


def check(r, b):
    y = 3**(4*r + 2)
    u = 3**r*b
    n = fmpz(1 + 36*u**4)
    assert n == 1 + 4*y*b**4
    assert b**4 < 4*y or b & (b - 1) == 0
    expected = endpoint(u)*pow(2, -1, n) % n
    assert pow(expected, 6, n) == n - 1
    assert (pow(expected, 4, n) + pow(expected, 8, n) + 1) % n == 0
    exponent = (n - 1)//12
    direct = binary_five(exponent, n)
    assert direct == pow(5, exponent, n) == staged(r, b, n)
    prime = bool(n.is_prime())
    assert (direct == expected) == prime
    if prime:
        h = pow(5, b**4, n)
        assert pow(h, 4*y, n) == 1
        assert pow(h, 2*y, n) != 1 and pow(h, 4*y//3, n) != 1
        assert pow(5, (n - 1)//4, n) == n - 6*u*u
        assert pow(2, (n - 1)//3, n) == 1
        if b & (b - 1) == 0:
            assert pow(5, (n - 1)//2, n) == n - 1
            assert pow(5, (n - 1)//3, n) != 1
    return prime


def reduced():
    counts = Counter()
    tested = {}
    for r in range(1, 35):
        y = 3**(4*r + 2)
        for b in range(1, 181):
            if b % 3 == 0 or 3**r*b % 5 not in (2, 3) or b**4 >= 4*y:
                continue
            tested[r, b] = check(r, b)
            counts["bounded", tested[r, b]] += 1
    for r in range(1, 25):
        for v in range(19):
            if (r + v) % 2:
                key = r, 2**v
                if key not in tested:
                    tested[key] = check(*key)
                counts["smooth", tested[key]] += 1
    print("Reduced checks by family and primality", counts)
    print("Distinct labels, primes", len(tested), sum(tested.values()))


def irreducible(poly):
    _, factors = poly.factor()
    return len(factors) == 1 and factors[0][1] == 1


def formal_cases():
    """Test the quadratic subfield independently by a resultant factorization."""
    z = fmpz_poly([0, 1])
    a, b = fmpz_poly([1]), fmpz_poly([0])
    counts = Counter()
    for degree in range(1, 13):
        a, b = z*a - 3*b, a + z*b
        for k in range(1, 145):
            if not irreducible(1 + k*z**degree):
                continue
            split = not irreducible((1 + k*a)**2 + 3*(k*b)**2)
            norm = degree % 2 == 0 and 3*isqrt(k//3)**2 == k
            quartic = degree % 4 == 0 and 36*isqrt(isqrt(k//36))**4 == k
            assert split == (norm or quartic)
            counts["quartic"] += quartic
            counts["norm"] += norm
            counts["other"] += not split
    print("Irreducible binomials by field", counts)


def bounds():
    ln2, ln3, ln10 = (arb(i).log() for i in (2, 3, 10))
    height = 83_048_203
    assert 52_397_582 < height*ln2/ln3 < 52_397_583
    for h in (height, height + 2):
        print("Mixed grid log10 of N-1 and log2 exponent bounds",
              (arb(36).log() + 4*h*ln2)/ln10, 4*h + ln3/ln2)
    for b in (1, 1 + 15*(SIZE - 1)):
        bits = (arb(36).log() + 4*(R*ln3 + arb(b).log()))/ln2
        print("Ternary row b, log10(N-1), log2 exponent", b,
              bits*ln2/ln10, bits - arb(12).log()/ln2)
    assert (1 + 15*(SIZE - 1)).bit_length() == 28
    print("Staged cubing products before setup", 2*(4*R + 1))


def sieve():
    alive = bytearray([1])*SIZE
    earlier = {R - 4: None, R - 2: None}
    count = 0
    for p in small_primes(LIMIT):
        # Separate direct check of the constant-generator target.
        assert (1 + 36*pow(3, 4*R, p)) % p
        for r, divisor in earlier.items():
            if divisor is None and (1 + 36*pow(3, 4*r, p)) % p == 0:
                earlier[r] = p
        if p % 12 != 1:
            continue
        i = int(fmpz(p - 1).sqrtmod(p))
        y = pow(3, R, p)
        v = pow(15*y, -1, p)
        root = int(fmpz(i*pow(6, -1, p) % p).sqrtmod(p))
        roots = {v*(x - y) % p for x in (root, -root, i*root, -i*root)}
        assert len(roots) == 4
        assert all((1 + 36*pow(y*(1 + 15*j), 4, p)) % p == 0 for j in roots)
        if p <= 401:
            assert roots == {j for j in range(p) if (1 + 36*(y*(1 + 15*j))**4) % p == 0}
        for j in roots:
            alive[j::p] = bytes((SIZE - 1 - j)//p + 1)
        count += 1
    assert earlier == {R - 4: 4261, R - 2: 13}
    assert alive[0] and alive.count(1) == 2_877_235
    assert sha256(alive).hexdigest() == DIGEST
    print("Earlier first factors, four-root primes, survivors, first indices",
          earlier, count, alive.count(1), [j for j in range(50) if alive[j]])


def timing():
    for r in (43, 147, 403):
        b = 1 + 15*47
        u = 3**r*b
        n = fmpz(36*u**4 + 1)
        index = (n - 1)//12
        target = pow(5, index, n)
        samples = [[], []]
        for rotation in range(6):
            for method in (rotation % 2, 1 - rotation % 2):
                start = process_time()
                value = binary_five((n - 1)//12, n) if method == 0 else staged(r, b, n)
                samples[method].append(1000*(process_time() - start))
                assert value == target
        print("Bits, binary ms, staged ms", n.bit_length(),
              *(round(median(sample), 4) for sample in samples))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    bounds()
    formal_cases()
    reduced()
    sieve()
    timing()
    print("CPU seconds", round(process_time() - start, 3))
