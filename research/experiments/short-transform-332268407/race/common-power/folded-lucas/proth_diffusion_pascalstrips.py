"""Accumulate Pascal probes by a single sweep of the two-square progression."""

from dataclasses import dataclass
from math import gcd, isqrt
from statistics import median
from time import process_time

from flint import ctx, fmpz

from grid_octic_circle import proth
from proth_diffusion_fareyaggregate import direction, restrict
from proth_diffusion_pascal import PLANS, decode, group_parity, shift
from proth_diffusion_scalar import monomials
from proth_diffusion_slope import direct
from proth_eta import COUNT, EXPONENT
from proth_eta_strips import ceil_div, roots


@dataclass
class Work:
    seeds: int = 0
    lines: int = 0
    before: int = 0
    after: int = 0
    pairs: int = 0


def seed_bits(m, size):
    return min((m - 5) // 2, ceil_div(m - 4 + (3 * size - 1).bit_length(), 3))


def norm(a, b):
    return a + 4 * a * a + b * b


def solution_classes(a, b, c, bits):
    """Remove common powers of two, including the all-solutions case."""
    content = a | b | c
    assert a > 0
    order = (content & -content).bit_length() - 1
    if order >= bits:
        yield 0, 1
    elif (a | b) >> order & 1:
        yield from roots(a >> order, b >> order, c >> order, bits - order)


def strips(m, size, work):
    """Clip the lifted lattice and return integral norm quadratics on each line."""
    bits = seed_bits(m, size)
    base = 1 << bits
    modulus = 2 * base
    cap = isqrt(1 + ((3 * size - 1) << m))
    for s in range(base // 2 + 1):
        work.seeds += 1
        # Opposite residues share a row. Only the fixed residues need b > 0.
        inv = pow(1 + 4 * s * s, -1, base)
        a0, b0 = -s * s * inv % base, s * inv % base
        lower = ceil_div(-cap - 1 - 8 * a0, 8 * base)
        upper = (cap - 1 - 8 * a0) // (8 * base)
        first = ceil_div((1 if 2 * s % base == 0 else -cap) - 4 * b0, 4 * base)
        last = (cap - 4 * b0) // (4 * base)
        if first > last or lower > upper:
            continue
        unit = pow(1 + 8 * a0, -1, modulus)
        offset = -(norm(a0, b0) // base) * unit % modulus
        # The term base*y² equals base*y modulo twice the base.
        slope = -(2 * b0 + base) * unit % modulus
        r, q, w = direction(slope, modulus, last - first + 1)
        lo_line = ceil_div(q * (lower - offset) - max(w * first, w * last), modulus)
        hi_line = (q * (upper - offset) - min(w * first, w * last)) // modulus
        if hi_line < lo_line:
            continue
        r_inv = pow(r, -1, q)
        for line in range(lo_line, hi_line + 1):
            y = first + (line * r_inv - first) % q
            x = (q * offset + line * modulus + w * y) // q
            lo, hi = restrict(0, (last - y) // q, x, w, lower, upper)
            if lo > hi:
                continue
            a = a0 + base * (x + lo * w)
            b = b0 + base * (y + lo * q)
            work.lines += 1
            work.before += hi - lo + 1
            leading = 4 * w * w + q * q
            linear, rem = divmod((1 + 8 * a) * w + 2 * b * q, base)
            assert not rem
            constant, rem = divmod(norm(a, b), base * base)
            assert not rem and constant % 2 == 0
            yield a, b, base * w, base * q, hi - lo + 1, leading, linear, constant


def sweep(m, size):
    """Return the raw and primitive parities in the same sweep."""
    assert m & 1 and m >= 9 and 0 < 3 * size - 1 < (1 << m)
    remaining = m - 4 - 2 * seed_bits(m, size)
    raw, primitive = bytearray(size), bytearray(size)
    work = Work()
    for a, b, da, db, length, leading, linear, constant in strips(m, size, work):
        for start, step in solution_classes(leading, linear, constant, remaining):
            for j in range(start, length, step):
                work.after += 1
                h, rem = divmod((leading * j + linear) * j + constant, 1 << remaining)
                assert not rem
                if h % 3 != 2 or h >= 3 * size:
                    continue
                t = h // 3
                work.pairs += 1
                raw[t] ^= 1
                primitive[t] ^= gcd(1 + 8 * (a + da * j), b + db * j) == 1
    return raw, primitive, work


def probes(size, labels):
    """One address XOR per hit, then at most 65 summaries for all the probes."""
    offset = shift(size)
    assert size >= 64
    block = size // 64
    summaries = {}
    for t in labels:
        y = (t + offset) % size
        key = (y < offset, y // block)
        summaries[key] = summaries.get(key, 0) ^ (1 | (y << 1))
    assert len(summaries) <= 65
    answers = {}
    for p in PLANS[0]:
        x = (p + 1) * block - 1
        word = 0
        for (lower, prefix), value in summaries.items():
            if lower == (x < offset) and prefix & ~p == 0:
                word ^= value
        # Convert the parity of each one bit to that of the matching zero bit.
        if word & 1:
            word ^= x << 1
        for j in (-1, *monomials(x)):
            z = x if j < 0 else x ^ (1 << j)
            if z < offset <= x:
                continue
            t = (z - offset) % size
            bit = (word >> (j + 1)) & 1
            previous = answers.setdefault(t, bit)
            assert previous == bit
    return answers


def verify_queries(raw, answers):
    size = len(raw)
    offset = shift(size)
    hits = [(s + offset) % size for s, bit in enumerate(raw) if bit]
    for t, answer in answers.items():
        assert group_parity(hits, (t + offset) % size, offset) == answer
        assert (
            sum(raw[s] for s in range(t + 1) if (t - s) & ~((t + offset) % size) == 0)
            % 2
            == answer
        )


def high_labels():
    """Use the proven high-valuation solutions at all 26 address bits."""
    last = 3 * COUNT - 1
    labels = {(2 * u * u - 2) // 3 for u in range(1, isqrt(last // 2) + 1) if u % 3}
    for e in range(4, 15, 2):
        for u in range(1, isqrt(isqrt(last >> (2 * e - 1))) + 1, 2):
            if u % 3:
                labels.remove(((u**4 << (2 * e - 1)) - 2) // 3)
    assert len(labels) == 6665
    return labels


def target():
    labels = high_labels()
    answers = probes(COUNT, labels)
    assert len(answers) == 191 and sum(answers.values()) == 84
    for t, bit in answers.items():
        x = (t + shift(COUNT)) % COUNT
        assert sum(s <= t and (t - s) & ~x == 0 for s in labels) % 2 == bit
    bits = seed_bits(EXPONENT, COUNT)
    assert bits == 110_730_944
    print("Full seed count = 2^k + 1 with k", bits - 1)
    print(
        "High labels, distinct probes, odd",
        len(labels),
        len(answers),
        sum(answers.values()),
    )


def check_decoder(answers):
    calls = []

    def read(t):
        calls.append(t)
        return answers[t]

    t = decode(read, PLANS[0], 64, None)
    n = 1 + ((2 + 3 * t) << 23)
    assert n == 469_762_049 and len(calls) == 8
    assert pow(3, (n - 1) // 2, n) == n - 1 and fmpz(n).is_prime()
    print("Recovered candidate, queries", n, len(calls))


def controls():
    checked = queries = 0
    for m in range(9, 24, 2):
        for size in (64, 256):
            if 3 * size >= (1 << m):
                continue
            raw, primitive, work = sweep(m, size)
            answers = probes(size, (t for t, bit in enumerate(raw) if bit))
            verify_queries(raw, answers)
            queries += len(answers)
            pairs = 0
            for t in range(size):
                n = 1 + ((2 + 3 * t) << m)
                points = direct(n)
                pairs += len(points)
                assert raw[t] == len(points) % 2
                assert primitive[t] == sum(gcd(x, y) == 1 for x, y in points) % 2
                assert primitive[t] == fmpz(n).is_prime()
                checked += 1
            assert work.pairs == pairs
            if m == 23 and size == 64:
                check_decoder(answers)
    print("Direct square counts and distinct probes", checked, queries)


def benchmark(m, size):
    old_bits = min(m // 2, ceil_div(m + (3 * size - 1).bit_length(), 3))
    times = [[], [], [], []]
    for _ in range(3):
        start = process_time()
        raw, primitive, work = sweep(m, size)
        times[0].append(process_time() - start)
        start = process_time()
        answers = probes(size, (t for t, bit in enumerate(raw) if bit))
        times[1].append(process_time() - start)
        start = process_time()
        expected, pairs, _, old = proth(m, size, old_bits)
        times[2].append(process_time() - start)
        start = process_time()
        flags = bytearray()
        for s in range(size):
            n = 1 + ((2 + 3 * s) << m)
            flags.append(pow(3, (n - 1) // 2, n) == n - 1)
        times[3].append(process_time() - start)
        assert flags == expected == primitive and pairs == work.pairs
    verify_queries(raw, answers)
    print(
        "m, size, queries, raw odd, primes",
        m,
        size,
        len(answers),
        sum(raw),
        sum(primitive),
    )
    print(work, old)
    print(
        "Median ms for strips, queries, old circle, Proth",
        *[round(median(t) * 1000, 4) for t in times],
    )


if __name__ == "__main__":
    start = process_time()
    ctx.threads = 1
    controls()
    for m, size in ((23, 64), (31, 1024), (37, 4096), (45, 64)):
        benchmark(m, size)
    target()
    print("CPU seconds", round(process_time() - start, 4))
