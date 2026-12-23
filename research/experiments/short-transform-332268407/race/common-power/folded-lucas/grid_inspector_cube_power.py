"""Bounds and a small shared-power implementation in the address variable."""

import resource
from itertools import combinations
from math import lcm, prod
from statistics import median
from time import process_time

from flint import arb, ctx

from grid_inspector_union import ARCHIVE, VARIABLE


def product_list(factors):
    values = [1]
    for v in factors:
        values.extend([x * v for x in values])
    return values


def digits(n, c):
    result = {}
    i = 0
    while n:
        n, d = divmod(n, c)
        if d:
            result[i] = d
        i += 1
    return result


def product(a, c, limit, multiplier):
    # Square the sparse base-c expression and carry terms to the next index.
    raw = [0] * (2 * max(a) + 1)
    for i, x in a.items():
        raw[2 * i] += x * x
    for (i, x), (j, y) in combinations(a.items(), 2):
        raw[i + j] += 2 * x * y
    carry = 0
    for j, x in enumerate(raw):
        carry, raw[j] = divmod(x * multiplier + carry, c)
    while carry:
        carry, r = divmod(carry, c)
        raw.append(r)
    # Folding an overflow via a common exact modulus preserves every label.
    if len(raw) >= limit[0]:
        value = 0
        for x in reversed(raw):
            value = (c * value + x) % limit[1]
        return digits(value, c)
    return {i: x for i, x in enumerate(raw) if x}


def value_at(a, t, n):
    inv = pow(t, -1, n)
    return sum(x * pow(-inv, i, n) for i, x in a.items()) % n


def common(c, addresses, exponent):
    labels = [1 + c * t for t in addresses]
    h = lcm(*labels)
    limit = (max(digits(h, c)) + 1, h)
    a = {0: 3}
    slots = used = peak = 0
    for bit in bin(exponent)[3:]:
        a = product(a, c, limit, 3 if bit == "1" else 1)
        slots += max(a) + 1
        used += len(a)
        peak = max(peak, len(a))
    return [value_at(a, t, n) for t, n in zip(addresses, labels)], (used, slots, peak)


def benchmark():
    c = (8 * (2**31 - 1)) ** 4
    for d in [3, 4, 5, 6]:
        factors = (5, 7, 11, 13, 17, 19)[:d]
        addresses = product_list([r**4 for r in factors])
        labels = [1 + c * t for t in addresses]
        exponent = c * addresses[-1] // 2
        timings = []
        for _ in range(3):
            start = process_time()
            calculated, report = common(c, addresses, exponent)
            mid = process_time()
            separate = [pow(3, exponent, n) for n in labels]
            elapsed = process_time()
            assert calculated == separate
            timings.append((mid - start, elapsed - mid))
        shared, individual = map(median, zip(*timings))
        assert report[0] == report[1]
        print(
            "Labels, filled, slots, peak, shared ms, direct ms",
            len(labels),
            *report,
            shared * 1000,
            individual * 1000,
        )


def bounds():
    ctx.prec = 192
    sizes = [v**4 for v in VARIABLE]
    assert min(sizes) > 2**8800 and prod(sizes) < 2**244100
    assert max(sizes).bit_length() == 9154 and all(
        (t - 1) % 2**2222 == 0 for t in sizes
    )
    # Distinct denominators for unsigned products of (1-1/r^4).
    assert all(pow(a, 4, b) != 1 for a in VARIABLE for b in VARIABLE if a != b)
    lg = arb(2).log()
    c = (
        4 * sum(ARCHIVE)
        + 12
        + 4 * sum((1 - arb(2) ** (-i)).log() for i in ARCHIVE) / lg
    )
    assert 332192819 < c < 332192821
    exponent = c + arb(prod(sizes)).log() / lg - 1

    def prefix(k):
        return int(
            (arb(2) ** (exponent - exponent.floor() + k - 1)).floor().unique_fmpz()
        )

    first = prefix(29)
    last = prefix(40)
    assert first == 275082657 and last == 563369283268
    quotient = first * arb(3).log() / lg - c
    assert 103802875 < quotient < 103802876
    # Any six million masks contain this many of the same Hamming weight.
    m = (6_000_000 + 27) // 28
    h = arb(m) * 332192819**2 / (332436920 + 2222 + m * (arb(9154) * 27 / 4 - 2222))
    z = last * arb(3).log() / lg
    assert 1_805_531_579_151 < h and 892919188037 < z < 892919188038
    assert 2687 * c < z < 2688 * c
    assert z + 2687 * c + 1 < h
    assert z - 2687 * c > 317080697
    assert 400000000 - 332192819 + 2 * (244100 + 27) + 2 < 69_000_000
    assert 103802875 - 244100 - 2 > 103_558_770
    print("log2 quotient", quotient.str(18), "log2 lcm lower", h.str(18))
    print("log2 power", z.str(18), "log2 top coefficient", (z - 2687 * c).str(18))
    print("Boolean PB lower", ((2**27 - 1) * 103_558_770) / (8 * 10**15))
    print("Dense radix GB lower", 2688 * 332192819 / (8 * 10**9))


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (6, 7))
    ctx.threads = 1
    started = process_time()
    bounds()
    benchmark()
    print("CPU seconds", process_time() - started)
