"""Shared circle sweep for quartic labels, with independent reduced controls."""

import resource
from math import isqrt, prod
from random import Random
from statistics import median
from time import process_time

from flint import ctx, fmpz

from grid_inspector_union import ARCHIVE, VARIABLE, K, P


def strip(length, modulus, slope, intercept, height):
    """Yield x and y = slope*x + intercept mod modulus in a half-open box."""
    if not length or not height:
        return
    slope %= modulus
    intercept %= modulus
    if height >= modulus or not slope:
        if height >= modulus or intercept < height:
            for x in range(length):
                yield x, (slope * x + intercept) % modulus
        return

    reverse = 2 * slope > modulus
    if reverse:
        slope = modulus - slope
        intercept = (intercept - slope * (length - 1)) % modulus

    # First partial run before a wrap.
    end = max(0, (height - intercept + slope - 1) // slope)
    for x in range(min(length, end)):
        yield length - 1 - x if reverse else x, slope * x + intercept

    # In the run after wrap j, the first y equals intercept - j*modulus
    # modulo slope. Recursion finds just the wraps that enter the box.
    wraps = (slope * (length - 1) + intercept) // modulus
    for index, y in strip(wraps, slope, -modulus, intercept - modulus, height):
        x = ((index + 1) * modulus - intercept + y) // slope
        while x < length and y < height:
            yield length - 1 - x if reverse else x, y
            x += 1
            y += slope


def circle_classes(p):
    """Two disjoint charts for x²+y²=1 modulo p², p prime 3 mod 4."""
    q = p * p
    for t in range(q):
        inverse = pow(1 + t * t, -1, q)
        x = (2 * inverse - 1) % q
        y = 2 * t * inverse % q
        yield x, y
        if not t % p:
            yield -x % q, -y % q


def sweep(p, scales):
    """Compute the normalized points for all 1+(p*s)^4 in one box."""
    assert p % 4 == 3 and fmpz(p).is_prime()
    assert all(s > 0 and s % 2 == 0 for s in scales)
    q = p * p
    radius = max(scales) ** 2
    width = radius // 4
    left = 1 - 8 * (q * radius // 8)
    eight = pow(8, -1, q)
    four = pow(4, -1, q)
    output = {s**4: [] for s in scales}
    count = 0
    for u, v in circle_classes(p):
        # x = 1 mod 8 in [-qR,qR], y = 0 mod 4 in (0,qR].
        x = left + 8 * ((u - left) * eight % q)
        y = 4 * ((v * four - 1) % q + 1)
        first, second = 8 * x, 4 * y
        target = -(x * x + y * y - 1) // (2 * q)
        swap = v % p == 0
        if swap:
            first, second = second, first
        inv = pow(second, -1, q)
        for i, j in strip(width, q, -first * inv, target * inv, width):
            # A reduced control can span several periods of the second digit.
            while j < width:
                a, b = (j, i) if swap else (i, j)
                real = x + 8 * q * a
                imag = y + 4 * q * b
                value, rem = divmod(real * real + imag * imag - 1, q * q)
                assert not rem
                count += 1
                if value in output:
                    output[value].append((real, imag))
                j += q
    return output, count


def individual(p, scales):
    output = {s**4: [] for s in scales}
    for s in scales:
        radius = (s * p) ** 2
        n = 1 + radius * radius
        for y in range(4, radius + 1, 4):
            square = n - y * y
            x = isqrt(square)
            if x * x == square:
                output[s**4].append((x if x % 8 == 1 else -x, y))
    return output


def trial(p, scales, repeats):
    times = [[], [], []]
    labels = [1 + (s * p) ** 4 for s in scales]
    for i in range(repeats):
        for method in (0, 1) if i % 2 else (1, 0):
            start = process_time()
            if method == 0:
                shared, count = sweep(p, scales)
            else:
                direct = individual(p, scales)
            times[method].append(process_time() - start)
        start = process_time()
        for _ in range(500):
            flags = [bool(fmpz(n).is_prime()) for n in labels]
        times[2].append((process_time() - start) / 500)
        for s, prime in zip(scales, flags, strict=True):
            points = shared[s**4]
            assert sorted(points) == sorted(direct[s**4])
            assert (1, (p * s) ** 2) in points
            assert (len(points) == 1) == prime
    work = sum((s * p) ** 2 // 4 for s in scales)
    print(
        "p, labels, primes, circle classes, lifts, separate ordinates",
        p,
        len(labels),
        sum(flags),
        p * (p + 1),
        count,
        work,
    )
    print("Point counts", [len(shared[s**4]) for s in scales])
    print(
        "Shared, individual, FLINT in ms",
        [round(1000 * median(data), 6) for data in times],
    )


def audit():
    rng = Random(22)
    for _ in range(2000):
        n, m, k = (rng.randrange(60) for _ in range(3))
        m += 1
        a, b = (rng.randrange(-150, 150) for _ in range(2))
        want = [(x, (a * x + b) % m) for x in range(n) if (a * x + b) % m < k]
        assert sorted(strip(n, m, a, b, k)) == want
    for p in (3, 7, 11, 19):
        q = p * p
        points = list(circle_classes(p))
        assert len(points) == len(set(points)) == p * (p + 1)
        assert set(points) == {
            (x, y) for x in range(q) for y in range(q) if (x * x + y * y) % q == 1
        }
        values = range(2, 26, 2)
        shared, _ = sweep(p, values)
        direct = individual(p, values)
        for s in values:
            assert sorted(shared[s**4]) == sorted(direct[s**4])
            assert (len(shared[s**4]) == 1) == bool(fmpz(1 + (p * s) ** 4).is_prime())


def recover(target):
    """Decode V_A^4 after removing the fixed scale, using only low digits."""
    ring = 1 << (K + 55)
    residue = target % ring
    address = 0
    for i, factor in enumerate(VARIABLE):
        if (residue - 1) >> (K + 2 + 2 * i) & 1:
            residue = residue * pow(factor, -4, ring) % ring
            address |= 1 << i
    if residue != 1:
        return None
    value = prod(f for i, f in enumerate(VARIABLE) if address >> i & 1)
    return address if value**4 == target else None


def prize_scale():
    rng = Random(581)
    for mask in [
        0,
        2**27 - 1,
        *(1 << i for i in range(27)),
        *(rng.getrandbits(27) for _ in range(40)),
    ]:
        target = prod(f for i, f in enumerate(VARIABLE) if mask >> i & 1) ** 4
        assert recover(target) == mask
        assert recover(target + (1 << (K + 55))) is None
    r_bits = 2 * (3 + sum(ARCHIVE) - P + prod(VARIABLE).bit_length())
    assert r_bits == 1_038_594 and 2 * r_bits + 1 < P - 1
    print("Recovered 69 actual addresses and rejected all changed high words")
    print("R bit bound, class count bits", r_bits, 2 * P)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (7, 8))
    ctx.threads = 1
    audit()
    prize_scale()
    trial(67, [2, 4, 6, 10, 12, 20, 30, 60], 3)
    trial(127, [2, 6, 10, 30], 3)
    trial(79, list(range(2, 30, 2)), 3)
