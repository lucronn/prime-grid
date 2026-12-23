"""Independent reduced checks of the ordinary ternary wheel and theta queries."""

from math import exp, isqrt, log, prod
from time import process_time

import gmpy2 as gp
import numpy as np
from flint import fmpz

from grid_sphere_hurwitzproof import witness
from grid_sphere_plain import candidate, draw, parameters
from grid_strip_holdout import small_primes


def read_class(q, top, center, stride, residue, modulus):
    """Read one unrestricted Jacobi product by the sparse pentagonal identity."""
    gap = q * stride * modulus
    t = (1 + 2 * q * (center + stride * residue) + gap) % (2 * gap) - gap
    index = (4 * q * q * top - t * t - 3) // 8
    if 24 * index + 1 >= 2**52:
        raise ValueError("This direct coefficient check requires reduced inputs.")
    period = gap * gap
    first = gap * (gap + t) // 2
    assert 0 < first < period
    if index < 0:
        return 0
    # E(z^8) and E(z). Membership in the latter is the square test.
    u = np.arange(1, isqrt(index // 8) + 2, dtype=np.int64)
    shifts = np.concatenate(([0], 4 * u * (3 * u - 1), 4 * u * (3 * u + 1)))
    parity = 0
    bound = isqrt(2 * index // period) + 2
    for j in range(-bound, bound + 1):
        n = index - period * j * (j - 1) // 2 - first * j
        if n < 0:
            continue
        values = 24 * (n - shifts[shifts <= n]) + 1
        assert int(values.max()) < 2**52
        roots = np.sqrt(values).astype(np.int64)
        assert np.all(roots * roots <= values) and np.all((roots + 1) ** 2 > values)
        parity ^= int(np.count_nonzero(roots * roots == values)) % 2
    return parity


def locate(radius, read):
    """Start with every -radius <= i < radius. All subsequent sets are classes."""
    if radius < 1 or radius & (radius - 1):
        raise ValueError("Use a positive power of two for the radius.")
    residue = 0
    modulus = 1
    while modulus < 2 * radius:
        if not read(residue, 2 * modulus):
            residue += modulus
        modulus *= 2
    return residue if residue < radius else residue - modulus


def direct(n):
    """Positive x^2+2y^2 count, keeping the parity for comparison."""
    y = np.arange(1, isqrt(n // 2) + 1, 2, dtype=np.int64)
    rem = n - 2 * y * y
    x = np.sqrt(rem).astype(np.int64)
    assert np.all(x * x <= rem) and np.all((x + 1) ** 2 > rem)
    return int(np.count_nonzero(x * x == rem)) % 2


def theta():
    # Small analogues chosen to have exactly 2r signed terms and a norm-7 seed.
    rows = (
        (1, 3, 6, 39),
        (1, 4, 6, 75),
        (2, 3, 7, 237),
        (2, 4, 7, 165),
        (4, 3, 8, 705),
        (4, 4, 8, 723),
        (8, 3, 10, 2811),
        (8, 4, 10, 2883),
    )
    total = checks = primes = extra = success = 0
    for radius, center, s, top in rows:
        q = 3**s
        stride = 7
        assert 9 * top < q and top % 18 == 3
        marks = {}
        prime = []
        for i in range(-radius - 1, radius + 1):
            j = center + stride * i
            n = candidate(q, top, j)
            assert (n > 0) == (-radius <= i < radius)
            if n < 0:
                continue
            assert n % 7 == 2 and n % 24 == 11 and 8 * abs(j) < q
            marks[i] = direct(n)
            yes = bool(fmpz(n).is_prime())
            assert yes == witness(n, 7, s)
            if yes:
                assert marks[i]
                prime.append(i)
            extra += int(marks[i] and not yes)
            primes += yes
            total += 1
        replies = {}
        for depth in range((2 * radius).bit_length()):
            modulus = 1 << depth
            for a in range(modulus):
                bit = read_class(q, top, center, stride, a, modulus)
                assert bit == sum(v for i, v in marks.items() if i % modulus == a) % 2
                replies[a, modulus] = bit
                checks += 1
        calls = []

        def read(a, m, log=calls, data=replies):
            log.append((a, m, data[a, m]))
            return data[a, m]

        chosen = locate(radius, read)
        assert len(calls) == radius.bit_length()
        success += chosen in prime
        print(
            "Small grid",
            radius,
            center,
            s,
            top,
            prime,
            calls,
            chosen,
            candidate(q, top, center + stride * chosen),
        )
    print(
        "Direct labels, classes, primes, extra marks, selected",
        total,
        checks,
        primes,
        extra,
        success,
    )


def search_checks():
    patterns = 0
    for radius in (1, 2, 4, 8):
        for mask in range(1 << (2 * radius)):

            def read(a, m, flags=mask, r=radius):
                return (
                    sum((flags >> (i + r)) & 1 for i in range(-r, r) if i % m == a) % 2
                )

            chosen = locate(radius, read)
            # Follow the all-even route independently to identify its groups.
            group = list(range(-radius, radius))
            expected = False
            while len(group) > 1:
                modulus = 4 * radius // len(group)
                discarded = [i for i in group if i % modulus == modulus // 2 - 1]
                if sum((mask >> (i + radius)) & 1 for i in discarded) % 2:
                    expected = True
                    break
                group = [i for i in group if i not in discarded]
            else:
                expected = bool(mask >> (group[0] + radius) & 1)
            assert bool(mask >> (chosen + radius) & 1) == expected
            patterns += 1
    print("Exhaustive patterns", patterns)


def scaled():
    state = gp.random_state(913417)
    labels = primes = grids = occupied = found = 0
    expected = 0.0
    for s, y, r in (
        (36, 7, 16),
        (42, 11, 16),
        (48, 17, 32),
        (54, 19, 32),
        (66, 29, 64),
    ):
        q, wheel, stride = map(int, parameters(s, y, r))
        assert wheel == prod(small_primes(y)) // 6
        mertens = prod(p / (p - 1) for p in small_primes(y))
        for _ in range(24):
            center, top = map(
                int, draw(q, wheel, stride, r, lambda n: gp.mpz_random(state, n))
            )
            assert 3 * stride <= 8 * center < 5 * stride
            assert (r * stride) ** 2 <= top < (r * stride) ** 2 + r * stride**2 // 4
            assert 9 * top < q and top % 18 == 3
            actual = []
            for i in range(-r - 1, r + 1):
                j = center + stride * i
                n = 4 * top * q * q - (1 + 2 * q * j) ** 2
                assert (n > 0) == (-r <= i < r)
                if n <= 0:
                    continue
                assert n % 24 == 11 and n % 7 == 2 and 8 * abs(j) < q
                assert all(
                    (n + 1) % p == 0 for p in small_primes(y) if p >= 5 and p != 7
                )
                yes = bool(fmpz(n).is_prime())
                assert yes == witness(n, 7, s)
                if yes:
                    actual.append(i)
                labels += 1

            def reply(a, m, hits=actual):
                return sum(i % m == a for i in hits) % 2

            grids += 1
            primes += len(actual)
            occupied += bool(actual)
            found += locate(r, reply) in actual
            mu = 2 * r * mertens / log(4 * top * q * q)
            sizes = [1 << b for b in range(r.bit_length())] + [1]
            expected += 1 - prod((1 + exp(-mu * t / r)) / 2 for t in sizes)
    print(
        "Lucas and FLINT labels, primes, grids, occupied, selected, expected",
        labels,
        primes,
        grids,
        occupied,
        found,
        expected,
    )


if __name__ == "__main__":
    begin = process_time()
    theta()
    print("End-to-end CPU", process_time() - begin)
    search_checks()
    scaled()
    print("Total CPU", process_time() - begin)
