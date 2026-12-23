"""Exhaust raw sign subsets for three parity questions on one orbit."""

from collections import Counter
from math import isqrt


def roll(word, offset, n):
    return (word >> offset) | ((word & ((1 << offset) - 1)) << (n - offset))


def valuation(word, n):
    """Each cyclic first difference raises the valuation by one."""
    value = n
    while word:
        word ^= roll(word, 1, n)
        value -= 1
    return value


def expected(n, a, m, v):
    def at_least(u):
        if u < m // a:
            return None
        q = 1 << (u.bit_length() - 1)
        return max(1, m // q)

    u = v + 1
    period = max(m, 1 << (u - 1).bit_length())
    negative = None
    if period <= n and u % (period // a) == 0:
        negative = 1 << (period - u).bit_count()
    return at_least(v), negative, at_least(u)


def exhaustive(columns, n):
    # Gray-code traversal toggles one sign at a time, keeping both
    # its formal operator and its values on the actual orbit.
    ones = (1 << n) - 1
    best = {}
    operator = output = 0
    for index in range(1, 1 << len(columns)):
        toggle = (index & -index).bit_length() - 1
        mask, word = columns[toggle]
        operator ^= mask
        output ^= word
        if operator and output in (0, ones):
            cost = (index ^ (index >> 1)).bit_count()
            if cost < best.get(output, n + 1):
                best[output] = cost
    return best.get(0), best.get(ones), min(best.values(), default=None)


def euler_word(p, roots, rotation, power):
    word = 0
    for i, root in enumerate(roots):
        difference = 1 - rotation * pow(root, power, p)
        value = pow(difference, (p - 1) // 2, p)
        assert value in (1, p - 1)
        word |= int(value == p - 1) << i
    return word


def compare(n, a, f, counts, field=None):
    v = valuation(f, n)
    columns = []
    m = n
    while m >= a:
        for b in range(a):
            word = mask = 0
            for offset in range(b * (m // a), n, m):
                mask |= 1 << offset
                word ^= roll(f, offset, n)
            if field:
                p, x, roots = field
                direct = euler_word(p, roots, pow(x, b * n, p), n // m)
                assert direct == word
                counts["Euler entries"] += n
                word = direct
            columns.append((mask, word))
        costs = exhaustive(columns, n)
        assert costs == expected(n, a, m, v), (n, a, m, f, v, costs)
        positive, negative, either = costs
        counts["cutoffs"] += 1
        counts["subsets"] += (1 << len(columns)) - 1
        counts["no product"] += either is None
        counts["both unequal"] += bool(positive and negative and positive != negative)
        counts["earlier negative"] += bool(negative and v + 1 > m)
        counts["spacing failure"] += bool(v < n and negative is None)
        m //= 2


def formal():
    counts = Counter()
    for n in (2, 4, 8, 16, 32):
        if n <= 8:
            words = range(1 << n)
        else:
            words = [1]
            for v in range(n):
                words.append(words[-1] ^ roll(words[-1], 1, n))
            assert [valuation(f, n) for f in words] == list(range(n + 1))
        for a in (2, 4, 8, 16):
            if a > n or (n == 32 and a > 4):
                continue
            for f in words:
                compare(n, a, f, counts)
    assert counts["both unequal"] and counts["earlier negative"]
    print("Formal", dict(counts))


def orbits(n, a):
    order = a * n
    p = 1
    for _ in range(4):
        p += order
        while any(p % d == 0 for d in range(2, isqrt(p) + 1)):
            p += order
        x = next(z for z in range(2, p) if pow(z, order // 2, p) == p - 1)
        roots = [pow(x, 1 + a * i, p) for i in range(n)]
        f = euler_word(p, roots, 1, 1)
        yield p, x, roots, f


def fields():
    counts = Counter()
    for n in (2, 4, 8, 16):
        for a in (2, 4, 8):
            if a > n:
                continue
            for p, x, roots, f in orbits(n, a):
                counts["orbits"] += 1
                compare(n, a, f, counts, (p, x, roots))
    print("Primes", dict(counts))


def paired_cutoffs(h, a, left, right, exponent, counts):
    p, x, roots, f = left
    r, y, lifts, g = right
    v = valuation(f, h)
    other = valuation(g, 2 * h)
    columns = []
    m = h
    while m >= a:
        for b in range(a):
            mask = sum(1 << i for i in range(b * (m // a), h, m))
            first = euler_word(p, roots, pow(x, b * h, p), h // m)
            second = euler_word(r, lifts, pow(y, exponent * b * 2 * h, r), 2 * h // m)
            columns.append((mask, first | (second << h)))
            counts["Euler entries"] += 3 * h
        positive, negative, _ = expected(h, a, m, min(v, other))
        if v != other:
            negative = None
        either = min((c for c in (positive, negative) if c), default=None)
        actual = exhaustive(columns, 3 * h)
        assert actual == (positive, negative, either)
        individual = [expected(h, a, m, min(w, h))[2] for w in (v, other)]
        counts["underpriced"] += bool(all(individual) and max(individual) != either)
        counts["common negative"] += negative is not None
        counts["no product"] += either is None
        counts["cutoffs"] += 1
        counts["subsets"] += (1 << len(columns)) - 1
        m //= 2


def common():
    counts = Counter()
    for h, a in ((8, 2), (8, 4), (16, 2), (16, 4), (8, 8)):
        for left in orbits(h, a):
            for right in orbits(2 * h, a):
                for exponent in range(1, a, 2):
                    counts["pairs"] += 1
                    paired_cutoffs(h, a, left, right, exponent, counts)
    print("Common", dict(counts))


if __name__ == "__main__":
    formal()
    fields()
    common()
