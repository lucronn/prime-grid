"""A shared elliptic test on the 2,3-smooth grid, with a fixed twist and point."""

from collections import Counter
from math import prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly
from gmpy2 import gcd as m_gcd
from gmpy2 import mpz, powmod

from grid_eisenstein_curve import add
from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B, direct


def delta(x, z, n):
    """CM multiplication by sqrt(-3), up to sign, on the x-coordinate."""
    square = x * x % n
    return (-(x * square + 4 * z * (z * z % n)) % n, 3 * square * z % n)


def twice(x, z, n):
    a = x * x % n * x % n
    b = z * z % n * z % n
    return x * (a - 8 * b) % n, 4 * z * (a + b) % n


def prefix(n, twos, roots):
    if roots:
        x, z = mpz(-17), mpz(12)
    else:
        x, z = mpz(4), mpz(1)
    # delta(4:1) = (-68:48) = (-17:12).
    for _ in range(1, roots):
        x, z = delta(x, z, n)
    for _ in range(twos):
        x, z = twice(x, z, n)
    return x, z


def half(x, z, n):
    """The quadratic replacement for the last doubling at either sixth root."""
    return (x * x + 2 * z * z) % n, 2 * z * (x + z) % n


def identity():
    # Homogeneous of degree four, so setting Z=1 checks all coefficients.
    u = fmpz_poly([0, 1])
    h1, h2 = u**2 + 2, 2 * (u + 1)
    assert u * (u**3 - 8) == h1 * h1 - h2 * h2
    assert 4 * (u**3 + 1) == 2 * h1 * h2 - h2 * h2


def endpoint(n, x, b):
    return half(*prefix(n, x - 2, b), n)


def root(u, v, n):
    return (u * u - u * v + v * v) % n == 0


def seed_counts(x, b):
    """Enumerate all qualifying affine x-coordinates on the untwisted curve."""
    p = 1 + (3**b << (2 * x))
    assert fmpz(p).is_prime()
    t = (1 << x) * 3 ** ((b - 1) // 2)
    roots = {(1 + sign * 3 * t) * pow(2, -1, p) % p for sign in (-1, 1)}
    squares = {v * v % p for v in range(p)}
    counts = [Counter() for _ in range(b + 1)]
    seeds = 0
    for seed in range(p):
        if (seed + 1) % p in squares or (seed**3 + 1) % p not in squares:
            continue
        seeds += 1
        u, v = seed, 1
        for _ in range(x - 2):
            u, v = twice(u, v, p)
        seen = set()
        for omitted in range(b, -1, -1):
            h, k = half(u, v, p)
            if root(h, k, p):
                value = h * pow(k, -1, p) % p
                assert value in roots
                counts[omitted][value] += 1
                seen.add(value)
            u, v = delta(u, v, p)
        assert len(seen) == 1
    assert seeds == (p - 1) // 4
    for omitted, c in enumerate(counts):
        assert c == {e: (p - 1) // (8 * 3**omitted) for e in roots}
    print(
        "Field, qualifying x, counts per orientation as omissions increase",
        p,
        seeds,
        [sum(c.values()) // 2 for c in counts],
    )


def batch(labels, cut, upper_x, upper_b):
    """The two gcds are nested, including at repeated divisors."""
    modulus = prod(labels, start=mpz(1))
    x, z = prefix(modulus, cut - 1, upper_b)
    early = m_gcd(z, modulus)
    for _ in range(upper_x - cut + 1):
        x, z = twice(x, z, modulus)
    final = m_gcd(z, modulus)
    assert final % early == 0
    return final // early


def full_cut():
    # Work only with one binary window of 3^y. Check every shifted column at once.
    s = 55_379_604
    bits = 44
    x0, y0 = A // 2, (B - 1) // 2
    steps = SIDE - 1
    log3 = arb(3).log() / arb(2).log()
    log_bound = (A + 4 * steps + (B + 4 * steps) * log3 + 1) / 2
    assert log_bound < 166138754 and 166138754 + 4 - 3 * s <= -54
    assert s <= x0
    offset = 2 * s - x0 - 1
    width = 6 * steps + 56
    assert width < offset
    assert width - (2 + 2 * log3) * steps > 54
    start = process_time()
    block = (mpz(3) ** y0 >> (offset - width)) & ((mpz(1) << width) - 1)
    mask = (mpz(1) << width) - 1
    even = ((mpz(1) << (2 * steps + 2)) - 1) // 3
    limit = 2 * steps + bits
    assert 2 * s - 2 > x0 + 2 * steps + 2
    assert 3 * s - 2 > 166138754 + 3
    assert bits - 1 == 32 + 11
    for _ in range(SIDE):
        high = block >> (width - limit)
        # Neighbour equality runs of length 43 are constant 44-bit windows.
        equal = ~(high ^ (high >> 1))
        run = equal
        for r in (1, 2, 4, 8, 16):
            run &= run >> r
        run &= run >> 11
        assert run & even == 0
        block = 9 * block & mask
    print(
        "Grid cutoff, label count, retained width, CPU s",
        s,
        SIDE**2,
        width,
        process_time() - start,
    )


def sign13(t):
    value = pow(7 + 3 * (t % 13), 6, 13)
    assert value in (1, 12)
    return 1 if value == 1 else -1


def predictions():
    counts = Counter()
    assert pow(4, 6, 65) == pow(9, 6, 65) == 1
    for i in range(6):
        for j in range(6):
            a, b = A + 4 * i, B + 4 * j
            t = pow(2, a // 2, 65) * pow(3, (b - 1) // 2, 65) % 65
            assert t % 5 in (2, 3)
            assert (1 + 3 * t * t) % 13 in (0, 5, 11)
            count = len(range(i, SIDE, 6)) * len(range(j, SIDE, 6))
            if (1 + 3 * t * t) % 13 == 0:
                counts["multiple of 13"] += count
            else:
                expected = -1 if t % 5 == 2 else 1
                counts[(sign13(t), expected)] += count
    assert sum(counts.values()) == SIDE**2
    assert counts["multiple of 13"] == 22_369_621
    print("CM and base-five signs with respect to 3t", dict(counts))


def exact_cut(labels):
    """Find a common dyadic cutoff using the prime-independent CM inequalities."""
    min_x = min(x for x, b in labels)
    max_x = max(x for x, b in labels)
    max_t = max((1 << x) * 3 ** ((b - 1) // 2) for x, b in labels)
    for s in range(max_x // 2 + 1, min_x + 1):
        size = 1 << s
        if size < 4 or 4 * (1 << max_x) >= (size - 1) ** 2:
            continue
        if 2 * ((size - 1) ** 2 + 2 * max_t) < size * (size - 1) ** 2:
            return s
    return None


def make_panel(x0, b0, w, h):
    panel = {}
    for i in range(w):
        for j in range(h):
            x = x0 + 2 * i
            b = b0 + 4 * j
            assert x % 2 == 1 and b % 4 == 1
            n = (mpz(3) ** b << (2 * x)) + 1
            if n % 13:
                panel[x, b] = n
    return panel


def affine_check(n, x, b, X, Z):
    """Reference on v²=u³+65³ after scaling by u=65x and v=65²y."""
    point = (260, 65**2)
    q = None
    t = (1 << x) * 3 ** ((b - 1) // 2)
    k = 3 * t // 2
    p = int(n)
    for digit in bin(k)[2:]:
        q = add(q, q, p)
        if digit == "1":
            q = add(q, point, p)
    assert q is not None
    assert q[1] == 0 and (q[0] * Z - 65 * X) % n == 0 and Z % n != 0
    assert (2 * X - (1 + sign13(t) * 3 * t) * Z) % n == 0
    assert (
        powmod(5, (n - 1) // 6, n)
        == (1 + (-1 if t % 5 == 2 else 1) * 3 * t) * ((n + 1) // 2) % n
    )


def individual():
    total = positive = negative = 0
    saved = Counter()
    signs = Counter()
    for (x, b), n in make_panel(3, 5, 49, 37).items():
        total += 1
        prime = bool(fmpz(int(n)).is_prime())
        u, v = prefix(n, x - 2, b)
        X, Z = half(u, v, n)
        U, V = twice(u, v, n)
        t = (1 << x) * 3 ** ((b - 1) // 2)
        signed = (2 * X - (1 + sign13(t) * 3 * t) * Z) % n == 0
        assert root(U, V, n) == root(X, Z, n) == signed == prime, (x, b, n)
        if not prime:
            negative += 1
            continue
        positive += 1
        affine_check(n, x, b, X, Z)
        signs[sign13(t), -1 if t % 5 == 2 else 1] += 1
        x1, z1 = prefix(n, x - 1, 0)
        for k in range(b + 1):
            if root(x1, z1, n):
                saved[b - k] += 1
                break
            x1, z1 = delta(x1, z1, n)
        else:
            raise AssertionError("missing curve endpoint")
    print(
        "Individual labels, primes, composites, signs",
        total,
        positive,
        negative,
        dict(signs),
    )
    print(
        "Omissions of final CM steps",
        sorted(saved.items()),
        "sum",
        sum(k * v for k, v in saved.items()),
    )
    assert (total, positive, negative) == (1209, 31, 1178)
    assert saved == {0: 18, 1: 9, 2: 3, 4: 1}


def compare_panels():
    panels = skipped = trials = prime_hits = multi = 0
    distinct = set()
    for x in range(11, 70, 2):
        for b in range(5, 2 * x, 8):
            entries = make_panel(x, b, 4, 3)
            s = exact_cut(entries)
            if not s:
                skipped += 1
                continue
            upper_x = max(i for i, j in entries)
            upper_b = max(j for i, j in entries)
            labels = list(entries.values())
            primes = [n for n in labels if fmpz(int(n)).is_prime()]
            assert batch(labels, s, upper_x, upper_b) == prod(primes)
            assert direct(labels) == prod(primes)
            panels += 1
            multi += len(primes) > 1
            prime_hits += len(primes)
            trials += len(labels)
            distinct.update(map(int, labels))
    assert (panels, skipped, trials, len(distinct), prime_hits, multi) == (
        291,
        9,
        2328,
        478,
        70,
        6,
    )
    print(
        "Batches, skipped, trials, distinct labels, primes with repeats, multiple",
        panels,
        skipped,
        trials,
        len(distinct),
        prime_hits,
        multi,
    )


def timing():
    entries = make_panel(67, 93, 12, 12)
    labels = list(entries.values())
    s = exact_cut(entries)
    upper_x = max(i for i, j in entries)
    upper_b = max(j for i, j in entries)
    assert s is not None
    print("Timing shape", len(labels), s, upper_x, upper_b)
    expected = prod(n for n in labels if fmpz(int(n)).is_prime())
    assert expected == entries[83, 105]

    def singles():
        result = 1
        for (x, b), n in entries.items():
            if root(*endpoint(n, x, b), n):
                result *= n
        return result

    for name, method in (
        ("individual base 5", lambda: direct(labels)),
        ("individual elliptic", singles),
        ("shared elliptic", lambda: batch(labels, s, upper_x, upper_b)),
    ):
        times = []
        for _ in range(7):
            start = process_time()
            observed = method()
            times.append((process_time() - start) * 1000)
            assert observed == expected
        print(name, "median ms", median(times))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    ctx.prec = 128
    ctx.threads = 1
    identity()
    full_cut()
    predictions()
    seed_counts(2, 3)
    seed_counts(2, 5)
    individual()
    compare_panels()
    timing()
