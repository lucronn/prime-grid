"""Eisenstein and Gaussian abscissa certificates on the ternary prize grid."""

from itertools import product
from math import gcd
from time import process_time

from flint import ctx, fmpz

from grid_parallel_pellseed import labels
from grid_parallel_pellternary import S, T
from grid_reuse_construct import double_x


def parameters(s, j):
    if s < 4 or s % 24 != 4 or j < 4 or j % 4 == 2:
        raise ValueError("Require s = 4 mod 24 and j >= 4 with j != 2 mod 4")
    power = j if j % 2 else j // 2
    k = (s + 4) // 8
    m = power // 4 + 1 + (power % 4 == 3)
    assert 2 * k <= s // 2 and 2 * m <= power
    assert 4 * k - s // 2 == 2 and (s // 2 - 3 * k) % 3
    assert 4 * m - power in ((3, 5) if j % 2 else (2, 4))
    return power, k, m


def eisenstein_double(point, n):
    x, z = point
    a = x * (x - 2 * z) % n
    b = z * (x + z) % n
    return a * (a + 4 * b) % n, 4 * b * (a + b) % n


def eisenstein_delta(point, n):
    """The abscissa of [sqrt(-3)]P for y² = x³ + 1."""
    x, z = point
    a = (x - 2 * z) ** 2 % n
    b = x * x % n
    denominator = 3 * b * z % n
    return (-a * (x + z) - denominator) % n, denominator


def gaussian_triple(point, n):
    x, z = point
    a, b = x * x % n, z * z % n
    r = (a - b) * (a + b) % n
    q = a * (a - 3 * b) % n
    u = (3 * r - 2 * q) ** 2 % n
    v = (r + 2 * q) ** 2 % n
    return x * u % n, z * v % n


def advance(n, odd, point, doubles, steps):
    double, other = (eisenstein_double, eisenstein_delta) if odd else (double_x, gaussian_triple)
    for _ in range(doubles):
        point = double(point, n)
    for _ in range(steps):
        point = other(point, n)
    return point


def endpoint(n, odd, point):
    x, z = point
    if odd:
        return (x**3 - 8 * z**3) % n == 0
    common = 2 * (x**4 + z**4)
    return ((common - (x + z) ** 4) * (common - (x - z) ** 4)) % n == 0


def verify(s, j, x):
    """The integer x alone is the supplied certificate."""
    _, k, m = parameters(s, j)
    n = (3**j << s) + 1
    last = advance(n, j % 2, (x % n, 1), k - 1, m - 1)
    return endpoint(n, j % 2, last)


def project(s, j, seed):
    power, k, m = parameters(s, j)
    n = (3**j << s) + 1
    x, z = advance(n, j % 2, (seed, 1), s // 2 - k, power - m)
    if gcd(z, n) != 1:
        return None
    return x * pow(z, -1, n) % n


def affine_add(n, odd, left, right):
    """Independent affine addition for prime-field controls on the two curves."""
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x != u:
        slope = (y - v) * pow(x - u, -1, n) % n
    elif (y + v) % n == 0:
        return None
    else:
        slope = (3 * x * x - (not odd)) * pow(2 * y, -1, n) % n
    w = (slope * slope - x - u) % n
    return w, (slope * (x - w) - y) % n


def independent(n, s, j, seed, witness):
    """Check both the projection and final order components with ordinary group addition."""
    power, k, m = parameters(s, j)
    odd = j % 2

    def add(left, right):
        return affine_add(n, odd, left, right)

    def multiply(point, scalar):
        result = None
        for bit in bin(scalar)[2:]:
            result = add(result, result)
            if bit == "1":
                result = add(result, point)
        return result

    def scalar(point, a, b):
        if odd and b % 2:
            omega = (int(fmpz(-3).sqrtmod(n)) - 1) * pow(2, -1, n) % n
            x, y = point
            point = add((omega * x % n, y), (omega**2 * x % n, -y % n))
        return multiply(point, (3 ** (b // 2 if odd else b)) << a)

    value = (seed**3 + (1 if odd else -seed)) % n
    point = seed, int(fmpz(value).sqrtmod(n))
    projected = scalar(point, s // 2 - k, power - m)
    assert projected is not None and projected[0] == witness
    assert scalar(projected, k, m) is None
    two = scalar(projected, k - 1, m)
    other = scalar(projected, k, m - 1)
    assert two is not None and other is not None
    assert two[1] == 0
    if odd:
        assert other[0] == 0
    else:
        assert two[0] in (1, n - 1) and multiply(other, 3) is None


def exhaustive():
    for j in (4, 5, 7, 8):
        n = 1 + 16 * 3**j
        power, k, m = parameters(4, j)
        accepted = sum(verify(4, j, x) for x in range(n))
        projected = sum(
            endpoint(n, j % 2, advance(n, j % 2, (x, 1), 1, power - 1)) for x in range(n)
        )
        norm = 4**k * (3 if j % 2 else 9) ** m
        want = (norm // 4, (n - 1) // 4) if j % 2 else (2 * norm // 9, 2 * (n - 1) // 9)
        if not fmpz(n).is_prime():
            want = (0, 0)
        assert (accepted, projected) == want
        print("j, n, short and projected successes", j, n, accepted, projected)


def direct_seeds(n, s, j):
    """Try the visible roots and the powers used to split the two chains."""
    power, k, m = parameters(s, j)
    root = pow(2, -s // 2, n) * pow(3, -(j // 2), n) % n
    assert (root**2 + (3 if j % 2 else 1)) % n == 0
    bases = [0, 1, 2, 3, 5, 7, 11, 2**k, 3**m, 2 ** (s // 2 - k), 3 ** (power - m), root]
    seeds = set()
    for a, b in product(bases, repeat=2):
        seeds.update(((a + b) % n, (a - b) % n, a * b % n))
        if b:
            seeds.add(a * pow(b, -1, n) % n)
    return seeds


def reduced():
    for odd in (0, 1):
        count = primes = direct = missing = 0
        largest = 0
        for s in range(28, 413, 24):
            for j, label in labels(s):
                if j < 4 or j % 4 == 2 or j % 2 != odd:
                    continue
                n = int(label)
                count += 1
                prime = bool(fmpz(n).is_prime())
                primes += prime
                # Use a single unscreened projection on every composite.
                if not prime:
                    x = project(s, j, 5)
                    assert x is None or not verify(s, j, x)
                    assert all(not verify(s, j, b) for b in (3, 5, 7, 11))
                    continue
                seeds = direct_seeds(n, s, j)
                direct += len(seeds)
                assert all(not verify(s, j, b) for b in seeds)
                for seed in range(2, 257):
                    x = project(s, j, seed)
                    if x is None or not verify(s, j, x):
                        continue
                    independent(n, s, j, seed, x)
                    largest = max(largest, seed)
                    for transform in (
                        (eisenstein_double, eisenstein_delta)
                        if odd
                        else (double_x, gaussian_triple)
                    ):
                        u, v = transform((x, 1), n)
                        assert v and not verify(s, j, u * pow(v, -1, n))
                    break
                else:
                    missing += 1
        assert missing == 0
        assert (count, primes, direct, largest) == (
            (901, 19, 5773, 11) if odd else (459, 11, 3023, 14)
        )
        print(
            "Odd, labels, primes, failed direct guesses on primes, largest working seed",
            odd,
            count,
            primes,
            direct,
            largest,
        )


def production():
    for j in (9, 305, T - 7, T):
        power, k, m = parameters(S, j)
        unit = 4 if j % 2 else 8
        verify_cost = 4 * (k - 1) + unit * (m - 1)
        make_cost = 4 * (S // 2 - k) + unit * (power - m)
        print(
            "j, k, m, verify, produce, total",
            j,
            k,
            m,
            verify_cost,
            make_cost,
            verify_cost + make_cost,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    start = process_time()
    ctx.threads = 1
    exhaustive()
    reduced()
    production()
    print("CPU seconds", process_time() - start)
