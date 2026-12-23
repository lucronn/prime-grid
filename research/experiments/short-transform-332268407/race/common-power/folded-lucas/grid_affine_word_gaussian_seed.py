"""Elliptic starting points for the four rotations of a Gaussian parent."""
from collections import Counter
from math import gcd, prod
from time import process_time

from flint import ctx, fmpz
from gmpy2 import jacobi, mpz, powmod, primorial

from grid_affine_word_gaussian_check import CASES
from grid_affine_word_gaussian_grid import sign
from grid_affine_word_gaussian_orbit import A, B, P, advance, double, step


# The triple (a,b,c) denotes x=(a+bi)/c on y²=x³−x.
DEFAULT = (3, -2, 1)
SWAPPED = (1, 2, 2)
IMAGINARY = (0, 4, 7)
COMMON = (305, 0, 1)


def choose(h, swapped):
    if swapped and h % 6 not in (0, 1):
        return SWAPPED
    if not swapped and h % 6 == 0:
        return IMAGINARY
    return DEFAULT


def signs(u, v, x):
    """Quadratic characters of x and x²−1 via ordinary reciprocity."""
    n = u*u+v*v
    if x == DEFAULT:
        return jacobi(u+8*v, 13), -1
    if x == SWAPPED:
        return -1, -jacobi(n, 5)*jacobi(u-8*v, 13)
    if x == IMAGINARY:
        return jacobi(n, 7), jacobi(n, 5)*jacobi(n, 13)
    if x == COMMON:
        return jacobi(n, 5)*jacobi(n, 61), jacobi(n, 19)*jacobi(n, 17)
    raise ValueError("Unknown point")


def residue_check():
    classes = set()
    for h in range(12):
        for swapped, (a, b) in enumerate(((A, B), (B, A))):
            t = sign(h)*pow(2, h, 455)
            u, v = 1+t*a, t*b
            if gcd(u*u+v*v, 455) != 1:
                continue
            assert signs(u, v, choose(h, swapped)) == (-1, -1)
            classes.add((h, swapped))
    assert len(classes) == 19
    print("Retained classes", Counter(choose(h, k) for h, k in classes))
    for h, r in CASES:
        s = A+B-r
        assert sign(h) == 1
        t = pow(2, h, 5*61*19*17)
        u, v = 1+t*r, t*s
        assert signs(u, v, COMMON) == (-1, -1)
        print(h, r, "characters for 5, 61, 19, 17",
              [jacobi(u*u+v*v, q) for q in (5, 61, 19, 17)])
    return classes


def obstruction():
    """Show that the three rows in the sign obstruction survived the sieve."""
    wheel = primorial(1 << 18)
    symbols = []
    for h, r in ((166_096_392, A), (166_096_380, B), (166_096_414, A)):
        t = sign(h)*powmod(2, h, wheel)
        u, v = 1+t*r, t*(A+B-r)
        n = u*u+v*v
        assert gcd(wheel, n) == 1
        symbols.append((jacobi(n, 3), -jacobi(n, 5), jacobi(n, 7),
                        jacobi(u+8*v, 13), jacobi(u-8*v, 13)))
    assert all(prod(col) == 1 for col in zip(*symbols, strict=True))
    print("Three character rows", symbols)


def abscissa(x, u, v):
    """Return a projective point (numerator, denominator) at i=−u/v."""
    a, b, c = x
    if not b:
        return mpz(a), mpz(c)
    return mpz(a*v-b*u), mpz(c*v)


def seed(pair, scalar, n):
    """Return the squared abscissa of [scalar]Q via differential addition."""
    t, w = pair
    left = pair
    right = double(left, n)
    for bit in bin(scalar)[3:]:
        x, z = left
        y, v = right
        middle = (w*((x*y+z*v) % n)**2 % n, t*((x*v-z*y) % n)**2 % n)
        if bit == "1":
            left, right = middle, double(right, n)
        else:
            left, right = double(left, n), middle
    x, z = left
    return x*x % n, z*z % n


def add(left, right, p):
    """Ordinary affine group law on y²=x³−x for the independent checks."""
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u:
        if (y+v) % p == 0:
            return None
        slope = (3*x*x-1)*pow(2*y, -1, p) % p
    else:
        slope = (y-v)*pow(x-u, -1, p) % p
    a = (slope*slope-x-u) % p
    return a, (slope*(x-a)-y) % p


def affine_check(n, h, scalar, i, x, pair):
    """Independently verify all eta updates at a prime."""
    y = int(fmpz((x**3-x) % n).sqrtmod(n))
    point = None
    for bit in bin(scalar)[2:]:
        point = add(point, point, n)
        if bit == "1":
            point = add(point, (x, y), n)
    for _ in range(2*h):
        a, b = point
        assert pair[1] and (pair[0]-a*a*pair[1]) % n == 0
        point = add(point, (-a % n, i*b % n), n)
        pair = step(pair, n)
    assert point is None and pair[0] and not pair[1]


def replay_one(h, scalar, u, v, choice, prime, counts):
    from grid_affine_word_gaussian_witness import produce, verify

    n = u*u+v*v
    num, den = abscissa(choice, u, v)
    x = int(num*pow(den, -1, n) % n)
    assert jacobi(x, n) == jacobi(x*x-1, n) == -1
    pair = seed((num, den), scalar, mpz(n))
    top, bottom = advance(pair, 2*h-3, n)
    assert gcd(top+bottom, n) == (n if prime else 1)
    a, b = (u-1) >> h, v >> h
    witness = produce(a, b, h, x)
    assert verify(a, b, h, witness) == prime
    counts["tests"] += 1
    if prime:
        i = -u*pow(v, -1, n) % n
        affine_check(n, h, scalar, i, x, pair)
        counts["prime"] += 1
        counts["affine steps"] += 2*h
        raw = advance((mpz(x*x % n), mpz(1)), 2*h, n)
        counts["odd component present"] += int(bool(raw[1]))


def reduced(classes):
    seen = set()
    all_counts, common_counts = Counter(), Counter()
    parents = 0
    for a in range(A % 455, 6*455, 455):
        for b in range(B % 455, 12*455, 455):
            scalar = a*a+b*b
            if not fmpz(scalar).is_prime():
                continue
            parents += 1
            for h in range(scalar.bit_length(), 111):
                t = sign(h) << h
                for swap, (r, s) in enumerate(((a, b), (b, a))):
                    u, v = 1+r*t, s*t
                    n = u*u+v*v
                    if gcd(n, 455) > 1 or gcd(u, v) > 1:
                        continue
                    prime = bool(fmpz(n).is_prime())
                    if prime:
                        seen.add((h % 12, swap))
                    replay_one(h, scalar, u, v, choose(h, swap), prime, all_counts)
                    if signs(u, v, COMMON) == (-1, -1):
                        replay_one(h, scalar, u, v, COMMON, prime, common_counts)
    assert seen == classes
    print("Parents, prime-covered classes", parents, len(seen))
    print("Three-point rule", all_counts)
    print("Common 305 on eligible subset", common_counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the replay")
    ctx.threads = 1
    started = process_time()
    assert P.bit_length() == 113
    eligible = residue_check()
    obstruction()
    reduced(eligible)
    print("CPU seconds", round(process_time()-started, 3))
