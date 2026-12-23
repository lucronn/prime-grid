"""Rational interpolation after doubling a Mersenne subgroup index."""

import resource
from collections import Counter
from time import process_time

from flint import ctx, fmpz, fmpz_mat


def seed(p, d):
    m = (1 << p) - 1
    x = 1 << d
    norm = 1 + x * x
    trace = 2 * (x * x - 1) * pow(norm, -1, m) % m
    u = pow(2 * d, -1, p)
    sign = (-1) ** u * (1 if 2 * u < p else -1)
    assert sign == fmpz(norm).jacobi(m)
    return x, 1, x, trace, sign


def advance(state, m):
    a, b, y, trace, sign = state
    a, b = (a * a - b * b) % m, 2 * a * b % m
    y = y * y % m
    trace = (trace * trace - 2) % m
    assert (trace * (a * a + b * b) - 2 * (a * a - b * b)) % m == 0
    return a, b, y, trace, sign


def degree_barrier(states, m):
    """Nonzero determinant rules out degree below half the number of inputs."""
    width = len(states) // 2
    assert width and len(states) == 2 * width
    rows = []
    for a, b, y, _, _ in states:
        powers = [pow(y, k, m) for k in range(width)]
        rows.append([v * t % m for v in (b, -a) for t in powers])
    return fmpz_mat(rows).det() % m != 0


def check(p, counts):
    m = (1 << p) - 1
    h = p // 2
    ll = 4
    for _ in range(p - 2):
        ll = (ll * ll - 2) % m
    prime = ll == 0
    kind = "prime" if prime else "composite"
    counts[kind, "inputs"] += 1
    states = [seed(p, d) for d in range(1, p)]
    assert sum(s[-1] < 0 for s in states) == (p - (-1) ** h) // 2
    if p <= 61:
        # At j=0 the original degree-one map fits all rows.
        assert not degree_barrier(states, m)
    for j in range(1, p):
        states = [advance(s, m) for s in states]
        negative = [s for s in states if s[-1] < 0]
        if j == 1:
            for a, b, y, _, _ in states:
                numerator = (1 - pow(y, h, m)) * pow(2, -1, m)
                denominator = (pow(y, h + 1, m) - 1) * pow(y - 1, -1, m)
                assert (b * numerator - a * denominator) % m == 0
        if p <= 61 and j <= p - 2:
            for group, subset in (("all", states), ("negative", negative)):
                assert degree_barrier(subset, m), (p, j, group)
                counts[kind, group, "blocks"] += 1
        if j == p - 2:
            assert all((s[3] == 0) == prime for s in negative)
            counts[kind, "negative seeds"] += len(negative)
            if prime:
                assert 2 * sum(a == b for a, b, *_ in negative) == len(negative)
        if prime and p <= 61 and j == p - 1:
            # Every negative seed now gives the constant -1.
            assert not degree_barrier(negative, m)
    for a, b, _, _, sign in states:
        passed = (a if sign == -1 else b) == 0
        counts[kind, "signs"] += 1
        counts[kind, "matches"] += passed
        assert passed or not prime


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (4, 5))
    ctx.threads = 1
    start = process_time()
    counts = Counter()
    for p in range(5, 128, 2):
        if fmpz(p).is_prime():
            check(p, counts)
    for key, value in counts.items():
        print(*key, value)
    print("CPU seconds", process_time() - start)


if __name__ == "__main__":
    main()
