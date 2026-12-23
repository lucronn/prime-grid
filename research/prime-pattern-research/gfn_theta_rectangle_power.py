"""Pell core bounds and nearby integer-power controls on the shift-44 axis."""

from math import fsum, isqrt, log, pi, sin, sqrt


L = 1 << 22
K = 1 << 44
P = 167_772_161
MIN_D = 39_495_053_633
MAX_D = 46_590_907_271


def prime(q):
    return q > 1 and all(q % d for d in range(2, isqrt(q) + 1))


def log_bound(q, both):
    if both:
        return (log(q) / 6 + (log(7.5) + log(3) / 2 + log(5) / 4) / 3
                + 4 / 171)
    return log(q) / 4 + 0.75 * log(3) + 1 / 38


def constants():
    for bits, divisors, split, multiplier in ((49, (1, 3), 1 / 9, 4 / 3),
                                               (50, (1, 3, 5, 15), 4 / 225, 8 / 5)):
        q = 1 << bits
        total = len(divisors) * sqrt(split)
        for d in divisors:
            sign = 1 if d in (1, 15) else -1
            scale = q / (d * d * split)
            mass = log(scale) / 2 - 1 + 1 / sqrt(scale)
            if sign == 1:
                mass += 2 / 57
            total += sign * mass / d
        bound = log_bound(q, bits == 50)
        assert abs(total / multiplier - bound) < 1e-12
        height = sqrt(q) * bound / (2 * log(2))
        assert height < 166_096_400
        assert sqrt(2 * q) * log_bound(2 * q, bits == 50) / (2 * log(2)) > 166_096_400
        print("Bits, L bound, regulator bits", bits, bound, height)
    tested = both_count = 0
    for q in range(17, 2000, 8):
        if not prime(q) or q % 3 != 2:
            continue
        both = q % 5 in (2, 3)
        squares = {i * i % q for i in range(1, q)}
        observed = -fsum((1 if i in squares else -1) * log(2 * sin(pi * i / q))
                         for i in range(1, q)) / sqrt(q)
        assert 0 < observed < log_bound(q, both)
        tested += 1
        both_count += both
    print("L checks, two signs", tested, both_count)


def core(value):
    odd = []
    divisors = 1
    p = 3
    while p * p <= value:
        e = 0
        while value % p == 0:
            value //= p
            e += 1
        if e % 2:
            odd.append(p)
        divisors *= e + 1
        p += 2
    if value > 1:
        odd.append(value)
        divisors *= 2
    return odd[0] if divisors % 4 == 2 else None


def fundamental(q, x):
    a0 = isqrt(q)
    a, rem, den = a0, 0, 1
    h0, h1, k0, k1 = 0, 1, 1, 0
    while h1 <= x:
        h0, h1 = h1, a * h1 + h0
        k0, k1 = k1, a * k1 + k0
        if h1 * h1 - q * k1 * k1 == -1:
            return h1
        rem = a * den - rem
        den = (q - rem * rem) // den
        a = (a0 + rem) // den
    raise AssertionError((q, x))


def small():
    wrong_five = 0
    for power in (4, 8):
        count = positive = 0
        for b in range(2, 318, 2):
            x = b ** (power // 2)
            if x > 100_000 or b % 3 == 0:
                continue
            count += 1
            n = x * x + 1
            q = core(n)
            odd = sum(isqrt(n - a * a) ** 2 == n - a * a for a in range(2, x + 1, 2)) % 2
            assert bool(q) == bool(odd)
            if not q:
                continue
            positive += 1
            assert q % 3 == 2 and q % 5 in ((2, 3) if b % 5 else (1, 4))
            wrong_five += b % 5 == 0
            a = fundamental(q, x)
            assert (x & -x) == (a & -a)
            if x < 4 * (x & -x) ** 3:
                assert a == x
        print("Power, checks, positives", power, count, positive)
    assert wrong_five and core(268**2 + 1) == 17 and fundamental(17, 268) == 4
    print("Incorrect five sign", wrong_five)


def cover(a, direction):
    pairs = {}
    for j in range(1, 1025):
        k = K + direction * (j << a)
        if k <= 0:
            break
        lift = pow(k, L, P * P)
        if not lift % P:
            continue
        group = pairs.setdefault(lift % P, {})
        if len(group) < 2:
            group.setdefault(lift, k)
        if len(pairs) == 40 and all(len(row) == 2 for row in pairs.values()):
            return j, pairs
    return None, pairs


def nearby():
    assert prime(P) and P - 1 == 40 * L
    roots = {(-pow(d, -L, P)) % P: d for d in range(1, 1025)}
    assert len(roots) == 40
    eligible = []
    total = short = tests = 0
    for a in range(1, 45):
        limits = []
        for direction in (1, -1):
            limit, pairs = cover(a, direction)
            if limit is None:
                short += 1
                continue
            total += 1
            limits.append(limit)
            assert pairs.keys() == roots.keys()
            for key, row in pairs.items():
                k1, k2 = row.values()
                d = roots[key]
                error = (pow(k1 * d, L, P * P) + 1) // P
                lifted = d + P * (error * d * pow(L, -1, P) % P)
                assert pow(k1 * lifted, L, P * P) == P * P - 1
                assert pow(k2 * lifted, L, P * P) != P * P - 1
                assert pow(k2 * lifted, L, P) == P - 1
                tests += 1
        if len(limits) == 2 and 2 * MAX_D * (max(limits) << a) <= (MAX_D - MIN_D) * K:
            eligible.append(a)
        if a in (1, 30, 31, 32, 33, 44):
            print("Step bits, plus/minus prefix", a, limits)
    assert eligible
    print("Complete, short, Hensel controls, largest both", total, short, tests, max(eligible))


if __name__ == "__main__":
    constants()
    small()
    nearby()
