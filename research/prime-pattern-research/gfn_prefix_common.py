"""Check shared-witness sign laws at both ends and across the last mixed bit."""

from collections import Counter
from itertools import combinations
from math import gcd, isqrt, lcm

from gfn_prefix_relation import edge_signs
from gfn_transcript_order import has_order


def exponents(h, suffix):
    words = bin(h)[2:] + "0" * suffix
    e = 0
    result = []
    for bit in words:
        e = 2 * e + int(bit)
        result.append(e)
    return result


def ranks():
    counts = Counter()
    for h in range(3, 2048, 2):
        length = h.bit_length()
        sequence = exponents(h, 5)
        for start in range(length - 1):
            j = length - start - 1
            e = sequence[start:start + 7]
            delta = [(h << a) - (value << j) for a, value in enumerate(e)]
            assert len(set(delta[:j])) == min(j, len(e))
            assert all(0 < value < 1 << j for value in delta[:j])
            assert not any(delta[j:])
            differences = {}
            labels = {}
            active = laws = 0
            for end in range(1, 7):
                for a in range(min(j, end)):
                    active += 1
                    gap = e[end] - e[a]
                    k = (1 << end) - (1 << a)
                    scale = gcd(gap, k)
                    slope = gap // scale, k // scale
                    diff = delta[end] - delta[a]
                    assert diff == h * k - (gap << j) and diff
                    assert gap not in differences
                    differences[gap] = (a, end)
                    equal = a > 0 and (e[end] - e[a]) % 2 == 0
                    assert (gap in labels) == equal
                    if equal:
                        assert differences[gap // 2] == (a - 1, end - 1)
                        laws += 1
                    for multiplier in (1, 2):
                        tag = multiplier * gap
                        record = slope, multiplier * scale
                        assert labels.setdefault(tag, record) == record
                    counts["active pairs"] += 1
                    counts["negative differences"] += diff < 0
                assert len(labels) == 2 * active - laws
                counts["windows"] += 1
                counts["reach H"] += end >= j
                counts["past H"] += end > j
            # Compare every pair of undoubled exponents in the longest window.
            triples = [(g, (1 << b) - (1 << a), delta[b] - delta[a])
                       for g, (a, b) in differences.items()]
            for (g, k, diff), (other, step, diff2) in combinations(triples, 2):
                determinant = g * step - other * k
                assert abs(determinant) < 1 << 12
                assert g * diff2 - other * diff == h * determinant
                if determinant:
                    counts["separated"] += 1
    print("Symbolic", dict(counts))


def terminal(level, d, q):
    f = 1 << level
    n = (2 * d) ** level
    p = n + 1
    h = d**level // q
    seq = exponents(h, 0)
    m = gcd(n, f * q * lcm(*seq[:-1]))
    size = n // m
    assert size % q == 0
    counts = Counter()
    for row in range(size):
        x = pow(3, 1 + m * row, p)
        for e in seq[1:]:
            x = x * x * (3 if e % 2 else 1) % p
        sign = pow(x, f * q // 2, p) == p - 1
        retained = sign and pow(x, f // 2, p) != p - 1
        exact = has_order(x, f * q, p, (2, q))
        assert sign == (row * q % size == 0)
        counts["sign"] += sign
        counts["side"] += retained
        counts["order"] += exact
        counts["literal"] += x == pow(3, h, p)
    assert counts == {"sign": q, "side": q - 1, "order": q - 1, "literal": 1}
    print("Literal updates", p, "variants", size, dict(counts))


def common(level, d, q):
    n = (2 * d) ** level
    p = n + 1
    assert all(p % j for j in range(2, isqrt(p) + 1))
    assert has_order(3, n, p, (2, q))
    h, f = d**level // q, 1 << level
    seq = exponents(h, 3)
    length = h.bit_length()
    for m in (2 * q, f * q):
        size = n // m
        counts = Counter()
        for row in range(min(128, size)):
            x = pow(3, 1 + row * m, p)
            state = x
            for i, e in enumerate(seq):
                if i:
                    state = state * state * (x if e % 2 else 1) % p
                assert state == pow(x, e, p)
                assert has_order(state, n // gcd(e, n), p, (2, q))
                assert pow(state, size, p) == pow(3, e * size, p)
                counts["states"] += 1
                if i == length - 1:
                    assert pow(state, f * q // 2, p) == p - 1
                    assert pow(state, f // 2, p) == pow(3, n // (2 * q), p)
                    counts["different H"] += state != pow(3, h, p)
                if i < length - 1 and m == f * q:
                    j = length - i - 1
                    # u^(-2^j)=3^row in the subgroup of odd order size.
                    u = pow(3, -row * pow(1 << j, -1, size), p)
                    for a, exponent in enumerate(seq[i:i + 4]):
                        delta = (h << a) - (exponent << j)
                        assert pow(x, exponent, p) == pow(3, exponent, p) * pow(u, m * delta, p) % p
                        counts["late states"] += 1
        assert bool(counts["different H"]) == (m != f * q)
        print("Common updates", p, m, dict(counts))
    if level == 2:
        signs(p, h, seq, f * q)


def signs(p, h, seq, m):
    blocks = h.bit_length() - 1
    rows = [set() for _ in range(blocks)]
    edges = list(combinations(range(3), 2))
    size = (p - 1) // m
    x, step = 3, pow(3, m, p)
    for _ in range(size):
        states = [x]
        for e in seq[1:blocks + 2]:
            states.append(states[-1]**2 * (x if e % 2 else 1) % p)
        for i, support in enumerate(rows):
            word = edge_signs(states[i:i + 3], p, edges)
            assert word is not None
            if seq[i + 1] % 2 == seq[i + 2] % 2:
                assert (word & 19).bit_count() % 2 == seq[i + 1] % 2
            support.add(word)
        x = x * step % p
    assert x == 3
    for i, support in enumerate(rows):
        fixed = i == blocks - 1
        if fixed:
            assert len({word >> 4 for word in support}) == 1
        same = seq[i + 1] % 2 == seq[i + 2] % 2
        expected = 1 << (6 - 2 * fixed - same)
        assert len(support) <= expected
        print("Prefix, observed, predicted, missing", i + 1, len(support), expected,
              expected - len(support))


def insufficient():
    h = 205
    f = 256
    n = f * h**2
    p = n + 1
    assert has_order(3, n, p, (2, 5, 41))
    assert all(p % j for j in range(2, isqrt(p) + 1))
    v = pow(3, n // h, p)
    assert v == 1525704 and pow(v, h, p) == 1
    seq = exponents(h, 0)
    state = 3 * v % p
    for i, e in enumerate(seq):
        if i:
            state = state**2 * (3 if e % 2 else 1) % p
        if i == 4:
            assert e == 25 and gcd(e, h)**2 < h
            assert has_order(pow(3, e, p), 430336, p, (2, 5, 41))
            assert has_order(state, 2151680, p, (2, 5, 41))
    assert has_order(state, f * h, p, (2, 5, 41))
    print("Small gcd counterexample", p, "passed")


def budgets():
    level = 1 << 23
    n = 2048
    for name, reserve in (("digits", level), ("all", 3148800 + 5027 + 369),
                          ("128", 128 + 5027 + 369)):
        count = 2 * reserve + n + 25
        minimum = 29 * level - 369
        assert count < minimum
        print(name, count, "percent", 100 * count / minimum)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    ranks()
    insufficient()
    for params in ((2, 343, 7), (4, 71, 71)):
        common(*params)
        terminal(*params)
    budgets()
