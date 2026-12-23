"""Frobenius relations among rotated powers of a primitive root."""

from itertools import combinations
from math import gcd
from time import process_time

from flint import fmpz

P_MIN = 332192831


def cutoff(variables, degree, mass, conjugates):
    gap = (6 * mass**conjugates).bit_length()
    return (variables + 1) * (2 * gap + 1) * (degree * conjugates) ** variables


def limits():
    for terms in range(2, 13):
        low, high = 0, 10000
        while high - low > 1:
            mid = (low + high) // 2
            if cutoff(terms - 1, 1, terms, mid) < P_MIN:
                low = mid
            else:
                high = mid
        assert (
            cutoff(terms - 1, 1, terms, low)
            < P_MIN
            <= cutoff(terms - 1, 1, terms, high)
        )
        print("terms, d cutoff", terms, low)
    for order in (5, 7, 8, 16, 32, 64, 128, 256, 512, 1024):
        d = sum(gcd(j, order) == 1 for j in range(order))
        if order % 8 == 0:
            d //= 2
        cap = (P_MIN - 1) // cutoff(1, 1, 2**32, d)
        assert cutoff(1, cap, 2**32, d) < P_MIN <= cutoff(1, cap + 1, 2**32, d)
        print("order, d, one-variable degree", order, d, cap)


def rotations(p, q):
    # Use a known composite with a supplied split component q. Retain
    # a quadratic algebra on each side and select just one root mod q.
    M = 2**p - 1
    n, rem = divmod(M, q)
    assert rem == 0 and gcd(n, q) == 1 and fmpz(q).is_prime() and q % 8 == 1
    rho = 2 ** ((p + 1) // 2)
    z = next(t for t in range(q) if (t * t - rho * t + 1) % q == 0)
    assert pow(z, 4, q) == q - 1 and M % 8 == 7
    # Coordinates a+bZ modulo n with Z²=rho Z-1,
    # and a scalar modulo q, in the dual numbers over F_q.
    a, b = 1, 0
    points = []
    for j in range(8):
        for i in range(p):
            u = 2**i
            points.append((u * a % n, u * b % n, u * pow(z, j, q) % q))
        a, b = -b % n, (a + rho * b) % n
    assert (a, b) == (1, 0) and len(set(points)) == 8 * p
    images = [points[(-j % 8) * p + i] for j in range(8) for i in range(p)]
    assert all(pow(2**i, M, M) == 2**i for i in range(p))
    return n, points, images


def check(p, q, size):
    n, points, images = rotations(p, q)

    def add(a, b):
        return (a[0] + b[0]) % n, (a[1] + b[1]) % n, (a[2] + b[2]) % q

    def neg(a):
        return (-a[0]) % n, (-a[1]) % n, (-a[2]) % q

    def total(cells, indices):
        v = (0, 0, 0)
        for k in indices:
            v = add(v, cells[k])
        return v

    lookup = {v: i for i, v in enumerate(points)}
    counts = []
    first = None
    for length in range(2, size + 1):
        zero = bad = 0
        # Divide the original sum by its first term. A repeated term
        # can be replaced by a single rotation by one more bit.
        for part in combinations(range(1, len(points)), length - 2):
            prefix = (0, *part)
            last = lookup.get(neg(total(points, prefix)))
            if last is None or last <= prefix[-1]:
                continue
            indices = (*prefix, last)
            assert total(points, indices) == (0, 0, 0)
            zero += 1
            defect = total(images, indices)
            if defect != (0, 0, 0):
                bad += 1
                if first is None:
                    first = ([(i % p, i // p) for i in indices], defect)
        counts.append((zero, bad))
    print(p, "zeros and failures", counts, "first failure", first)
    return counts


if __name__ == "__main__":
    start = process_time()
    limits()
    assert check(11, 89, 5) == [(1, 0), (3, 0), (55, 0), (260, 5)]
    assert check(179, 1433, 4) == [(1, 0), (3, 0), (727, 0)]
    # Directly evaluate the first short counterexample in each component.
    assert 69 % 23 == 3588 % 23 == 0
    assert (69 - 3588 * 12) % 89 == 0 and (69 - 3588 * 52) % 89 == 37
    assert cutoff(2, 1, 3, 2) < 179 and cutoff(3, 1, 4, 2) > 179
    print("CPU", process_time() - start)
