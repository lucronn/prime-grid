"""Eisenstein descent and an elliptic H-torsion certificate for H^8-H^4+1."""

from collections import Counter
from math import gcd, prod

import numpy as np
from flint import arb, fmpz
from gmpy2 import jacobi, mpz, powmod

from grid_eisenstein_curve import add as affine_add
from grid_parallel_pelldiskmiddenserectsign import END, FIRST, ROWS, SHIFT, A, D
from grid_parallel_pelldiskmiddenserectsignbatch import ladder


# Exact pairs a + b*omega, omega^2 + omega + 1 = 0.
def norm(z):
    a, b = z
    return a * a - a * b + b * b


def multiply(x, y):
    a, b = x
    c, d = y
    return a * c - b * d, a * d + b * c - b * d


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def subtract(x, y):
    return x[0] - y[0], x[1] - y[1]


def quotient(x, y):
    value = norm(y)
    if not value:
        return None
    u, v = multiply(x, (y[0] - y[1], -y[1]))
    if u % value or v % value:
        return None
    return u // value, v // value


def mod4(z):
    return z[0] % 4, z[1] % 4


def descent():
    residues = [(a, b) for a in range(4) for b in range(4)]
    squares = {mod4(multiply(z, z)) for z in residues}
    small = [
        (a, b) for a in range(-4, 5) for b in range(-4, 5) if 0 < norm((a, b)) < 16
    ]
    minima = []
    for x in small:
        if norm(x) >= 9:
            continue
        for y in small:
            if norm(y) < norm(x):
                continue
            t = quotient(
                add(multiply(x, x), multiply(y, y)), add(multiply(x, y), (1, 0))
            )
            if t is None or mod4(t) not in squares:
                continue
            if norm(subtract(multiply(t, x), y)) >= norm(y):
                assert multiply(t, y) == x
                minima.append((x, y, t))
    assert len(minima) == 4
    assert squares == {(0, 0), (1, 0), (0, 1), (3, 3)}
    print("Minimal nonzero pairs and parameter", minima)

    ranks = Counter()
    for root in residues:
        if all(c % 2 == 0 for c in root):
            continue
        t = multiply(root, root)
        u, v = (0, 0), (1, 0)
        for j in range(1, 6):
            u, v = v, subtract(multiply(t, v), u)
            if not all(c % 2 == 0 for c in u):
                continue
            # V_j=2U_(j+1)-tU_j.
            assert mod4(subtract(add(v, v), multiply(t, u))) == (2, 0)
            ranks[j] += 1
            break
    assert ranks == {3: 4, 5: 8}
    print("Odd classes by first even U index", ranks)


def roots(r):
    """Possible eigenvalues of omega on a one-dimensional subspace mod r."""
    if r % 3 == 2:
        return ()
    if r == 3:
        return (1,)
    for base in range(2, r):
        c = pow(base, (r - 1) // 3, r)
        if c != 1:
            assert (c * c + c + 1) % r == 0
            return (c, r - 1 - c)
    raise ArithmeticError("Missing primitive cubic root")


def admissible(h):
    return h > 0 and (h & -h) ** 2 > 256 * h


def label(h):
    return h**8 - h**4 + 1


def factors(b):
    return [int(r) for r, _ in fmpz(b).factor()]


def verify(b, exponent, t):
    """Check one supplied x-coordinate. The curve is (t^3+1)y^2=x^3+1."""
    if b < 2 or exponent < 1:
        return False
    h = b**exponent
    n = mpz(label(h))
    if not admissible(h) or not 0 <= t < n or gcd(t**3 + 1, n) != 1:
        return False
    primes = factors(b)
    radical = prod(primes)
    omega = mpz(h**4 - 1)
    short = ladder((mpz(t), mpz(1)), h // radical, n)
    if gcd(short[1], n) != 1:
        return False
    top, bottom = ladder(short, radical, n)
    if bottom or gcd(top, n) != 1:
        return False
    for r in primes:
        x, z = ladder(short, radical // r, n)
        if gcd(z, n) != 1:
            return False
        for c in roots(r):
            u, v = ladder((x, z), c, n)
            if gcd(omega * x * v - u * z, n) != 1:
                return False
    return True


def affine_mul(point, k, p):
    out = None
    for bit in bin(k)[2:]:
        out = affine_add(out, out, p)
        if bit == "1":
            out = affine_add(out, point, p)
    return out


def check_basis(h, t):
    """Independent group law and exhaustive scalar comparison at small r."""
    n = label(h)
    d = (t**3 + 1) % n
    point = (d * t % n, d * d % n)
    assert (point[1] ** 2 - point[0] ** 3 - d**3) % n == 0
    assert affine_mul(point, h, n) is None
    for r in factors(h):
        q = affine_mul(point, h // r, n)
        assert q is not None
        omega_q = (q[0] * (h**4 - 1) % n, q[1])
        current = None
        for _ in range(r):
            assert current != omega_q
            current = affine_add(current, q, n)
        assert current is None


def project(h, seed):
    n = mpz(label(h))
    x, z = ladder((mpz(seed), mpz(1)), h**3, n)
    if gcd(z, n) != 1:
        return None
    return int(x * pow(z, -1, n) % n)


def reduced():
    cases = primes = attempts = composite_trials = 0
    first = None
    for shift in range(6, 28):
        for odd in range(1, 130, 2):
            h = odd << shift
            if not admissible(h):
                continue
            cases += 1
            n = label(h)
            if not fmpz(n).is_prime():
                t = project(h, 2)
                if t is not None:
                    assert not verify(h, 1, t)
                    composite_trials += 1
                continue
            primes += 1
            for seed in range(1, 200):
                if jacobi(seed**3 + 1, n) != (1 if h % 3 == 0 else -1):
                    continue
                attempts += 1
                t = project(h, seed)
                if t is not None and verify(h, 1, t):
                    check_basis(h, t)
                    if not first:
                        first = (h, n, seed, t)
                    x, z = ladder((t, 1), 2, n)
                    assert not verify(h, 1, x * pow(z, -1, n) % n)
                    break
            else:
                raise AssertionError("No reduced certificate")
    assert (cases, primes, attempts, composite_trials) == (907, 55, 136, 564)
    print(
        "Inputs, primes, seed projections at primes, composite projections checked",
        cases,
        primes,
        attempts,
        composite_trials,
    )
    print("First H, N, seed and certificate", first)


def fibers():
    """Count all preimages at a small prime, below the sufficient size condition."""
    h = 6
    n = label(h)
    assert n == 1_678_321 and fmpz(n).is_prime()
    targets = set()
    for seed in range(1, 301):
        if jacobi(seed**3 + 1, n) != 1:
            continue
        t = project(h, seed)
        if t is None:
            continue
        x, z = ladder((t, 1), 2, n)
        if not x or not z or not ladder((t, 1), 3, n)[1]:
            continue
        check_basis(h, t)
        targets.add(t)
    assert len(targets) == 9

    # Two multiplications by sqrt(-3) give the x coordinate of [3]P.
    # The arithmetic below fits in int64, with a reduction before each cube.
    def times_six(x, z):
        u = (x * x % n) * x % n
        v = (z * z % n) * z % n
        x, z = x * (u - 8 * v) % n, 4 * z * (u + v) % n
        for _ in range(2):
            pair = x * x % n
            x, z = -(x * pair + 4 * (z * z % n) * z) % n, 3 * pair * z % n
        return x, z

    hits = np.zeros((4, 9), dtype=np.int64)
    for start in range(0, n, 32768):
        x = np.arange(start, min(n, start + 32768), dtype=np.int64)
        z = np.ones_like(x)
        for j in range(4):
            assert np.all((x != 0) | (z != 0))
            for index, target in enumerate(sorted(targets)):
                hits[j, index] += np.count_nonzero(x == target * z % n)
            if j < 3:
                x, z = times_six(x, z)
    assert np.array_equal(hits, np.repeat([[1], [36], [1296], [46656]], 9, axis=1))
    print("Exact hits over all x for multipliers 1, 6, 36, 216", hits.sum(axis=1))


def control():
    b = 7 << 15
    h = b**32
    n = label(h)
    assert n.bit_length() == 4559
    assert powmod(11, (n - 1) // 2, n) == n - 1
    assert gcd(powmod(11, (n - 1) // 7, n) - 1, n) == 1
    for seed in range(1, 100):
        if jacobi(seed**3 + 1, n) != -1:
            continue
        t = project(h, seed)
        if t is not None and verify(b, 32, t):
            print(
                "Pocklington control bits, H bits, seed",
                n.bit_length(),
                h.bit_length(),
                seed,
            )
            return
    raise AssertionError("No certificate on control prime")


def size():
    assert D % 4 == 0
    lower = A * (FIRST * ROWS[0]) ** 6
    upper = A * ((END - 1) * ROWS[-1]) ** 6
    low = arb(lower).log() * (D // 4) / arb(2).log()
    high = arb(upper).log() * (D // 4) / arb(2).log()
    assert low > 41_530_365 and high < 42_238_260
    assert SHIFT * (D // 4) == 28_203_552
    assert 2 * 28_203_552 > 8 + 42_238_260
    print("H log2 interval", low, high)
    print(
        "Minimum seed two-part loss, degree depth bound",
        3 * 28_203_552,
        6 * 41_530_365 - 65 + 1,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    descent()
    size()
    reduced()
    fibers()
    control()
