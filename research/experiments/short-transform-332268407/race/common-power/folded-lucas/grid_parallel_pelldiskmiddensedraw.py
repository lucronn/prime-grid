"""Sharp sampling limits and a four-power read for the screened Proth row."""

from fractions import Fraction
from functools import cache
from math import comb, prod
from random import Random
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fq_default_ctx

from grid_parallel_pelldiskmiddense import SIZE, dense_sweep, word_from_poly
from grid_parallel_pelldiskmiddenseprobe import CANDIDATES as C
from grid_parallel_pelldiskmiddenseprobe import (
    HALF,
    HIGH,
    LOW,
    PAIR,
    SQUARE,
    selected_label,
)
from grid_parallel_pelldiskmiddensereuse import replay
from grid_parallel_pelldiskmidpowers import readings, recover, tag
from grid_parallel_pellproject import word
from grid_scalar_double import compile_native

LOW_MEAN, HIGH_MEAN = C * LOW, C * HIGH
F_CAP = C * SQUARE
P4 = (PAIR * LOW_MEAN**2 - 2 * LOW_MEAN) / 4
P3 = (LOW_MEAN - 4 * P4) / 3
P0 = 1 - P3 - P4
LIMIT = 9_156_169
ONE_READ = 9_187_597
BLOCKS = 1024


def falling(n, k):
    return prod(n - i for i in range(k))


def empty(m, t, size=C):
    """Miss all t marked positions in m uniform draws without replacement."""
    return Fraction(falling(size - m, t), falling(size, t))


def expected(m, t):
    """Expected inspections through the first hit or exhaustion of the m draws."""
    return Fraction(C + 1, t + 1) * (1 - empty(m, t + 1, C + 1))


def adversary(with_false):
    """(prime count, extra mark count, mass) at the worst lower endpoint."""
    assert P0 > 0 and P3 > F_CAP and P4 > F_CAP > 0
    assert 3 * P3 + 4 * P4 == LOW_MEAN
    assert 6 * P3 + 12 * P4 == PAIR * LOW_MEAN**2
    if with_false == 3:
        return [(0, 0, P0), (3, 0, P3 - F_CAP), (3, 1, F_CAP), (4, 0, P4)]
    assert with_false == 4
    return [(0, 0, P0), (3, 0, P3), (4, 0, P4 - F_CAP), (4, 1, F_CAP)]


def perfect(m):
    """Best success on the hard law including one uninspected fallback."""
    return sum(
        mass * x * (1 - empty(m + 1, x + f)) / (x + f)
        for x, f, mass in adversary(3)
        if x
    )


def read_credit(m, t, capacity=4):
    """Probability that one read contains between one and capacity marks."""
    return sum(
        Fraction(comb(t, i) * falling(m, i) * falling(C - m, t - i), falling(C, t))
        for i in range(1, min(t, capacity) + 1)
    )


def batches(n):
    size, extra = divmod(LIMIT, n)
    return [size + int(i < extra) for i in range(n)]


def batch_credit(n, t):
    """Claim success on some hit in m+1 unless five marks share a block."""
    collision = sum(
        Fraction(comb(t, 5) * falling(size, 5), falling(C, 5)) for size in batches(n)
    )
    return max(0, 1 - empty(LIMIT + 1, t) - collision)


def lower(credits, active):
    """Minorize all counts by a quadratic in primes and a linear false cost."""
    a = credits[3] - credits[4] / 2
    b = credits[3] / 3 - credits[4] / 4
    penalty = credits[active] - Fraction(active, active + 1) * credits[active + 1]
    assert PAIR * (LOW_MEAN + HIGH_MEAN) < a / b < 7
    assert penalty > Fraction(1, 5)
    for x in range(1, 8):
        value = a * x - b * x * (x - 1)
        assert value <= 1
        for f in range(5):
            assert value - penalty * f <= credits[x + f] * x / (x + f)
    return a * LOW_MEAN - b * PAIR * LOW_MEAN**2 - penalty * F_CAP


def savings_bound(saving):
    """Bound the minimum expected saving using only the prime count moments."""
    a = saving(3) - saving(4) / 2
    b = saving(3) / 3 - saving(4) / 4
    assert PAIR * (LOW_MEAN + HIGH_MEAN) < a / b < 10
    for x in range(11):
        assert a * x - b * x * (x - 1) <= saving(x)
    return a * LOW_MEAN - b * PAIR * LOW_MEAN**2, max(
        a * x - b * x * (x - 1) for x in range(11)
    )


def serial(m):
    @cache
    def saving(t):
        return m - expected(m, t)

    amount, _ = savings_bound(saving)
    hard = sum(p * expected(m, t) for t, p in ((0, P0), (3, P3), (4, P4)))
    assert hard == m - amount
    return hard


def budget(n):
    """Upper bound on expected batched inspections with a sparse decoder."""
    lengths = batches(n)
    assert max(lengths) < 2**23
    weights = []
    done = 0
    for length in lengths:
        weights.append((length, done))
        done += length
    assert done == LIMIT

    @cache
    def ideal(t):
        return sum(length * empty(start, t) for length, start in weights)

    def saving(t):
        return LIMIT - ideal(t)

    amount, maximum = savings_bound(saving)
    # A nonempty first block can return zero only with at least nine marks.
    assert all(length % 4 != 3 for length in lengths)
    assert saving(9) - Fraction(2 * LIMIT, min(lengths)) > maximum
    upper = LIMIT - amount
    assert upper == sum(p * ideal(x) for p, x in ((P0, 0), (P3, 3), (P4, 4)))
    return upper


def report():
    assert LOW_MEAN + F_CAP < 2
    assert perfect(LIMIT - 1) < HALF < perfect(LIMIT)
    for n in (2, 16, BLOCKS):
        score = lower([batch_credit(n, t) for t in range(12)], 3)
        assert score == perfect(LIMIT)
        print(
            "Blocks, longest, credit, expected ceiling",
            n,
            max(batches(n)),
            float(score),
            float(budget(n)),
        )
    for m in (ONE_READ - 1, ONE_READ):
        values = [read_credit(m, t) for t in range(12)]
        score = lower(values, 4)
        witness = sum(p * values[x + f] * x / (x + f) for x, f, p in adversary(4) if x)
        assert witness == score and (score >= HALF) == (m == ONE_READ)
        print("One read support, credit", m, float(score))
    for m in (LIMIT - 1, LIMIT):
        assert lower([1 - empty(m + 1, t) for t in range(12)], 3) == perfect(m)
        # After an empty read, the caller uses the next uninspected rank.
        safe = [read_credit(m, t, 5) + empty(m, t) - empty(m + 1, t) for t in range(12)]
        assert lower(safe, 3) == perfect(m)
    rate = (HALF - perfect(LIMIT - 1)) / (perfect(LIMIT) - perfect(LIMIT - 1))
    floor = serial(LIMIT - 1) + rate * (serial(LIMIT) - serial(LIMIT - 1))
    ceiling = serial(LIMIT)
    print("Randomization", float(rate))
    print("Perfect probabilities", float(perfect(LIMIT - 1)), float(perfect(LIMIT)))
    print(
        "Means, masses",
        float(LOW_MEAN),
        float(HIGH_MEAN),
        float(P3),
        float(P4),
        float(F_CAP),
    )
    print("Work floor, serial ceiling", float(floor), float(ceiling))


def multiply(values, factors, field):
    """Parallel polynomial-basis multiplication for the independent table check."""
    modulus = word_from_poly(field.modulus())
    answer = np.zeros_like(values)
    for _ in range(field.degree()):
        answer ^= values * (factors & 1)
        values = values << 1
        values ^= (values >> field.degree()) * modulus
        factors = factors >> 1
    return answer


def power_table(size, field):
    """Four consecutive odd powers of the nonzero tags, with a zero sentinel."""
    assert size < int(field.order())
    ranks = np.arange(size + 1, dtype=np.uint32)
    square = multiply(ranks, ranks, field)
    table = [ranks]
    for _ in range(3):
        table.append(multiply(table[-1], square, field))
    return np.column_stack(table)


def packed(table, local):
    return tuple(map(int, np.bitwise_xor.reduce(table[local], axis=0)))


def decode_block(values, length, field):
    powers = tuple(tag(field, v) for v in values)
    try:
        marked = recover(powers, field)
    except ValueError:
        return []
    return marked if all(r <= length for r in marked) else []


def propose(block_read, order, lengths, field, rng):
    """Stop even on an invalid nonzero reading. The final rank is unqueried."""
    base = 0
    for length in lengths:
        values = block_read(order[base : base + length])
        if any(values):
            recovered = decode_block(values, length, field)
            if not recovered:
                return None
            return int(order[base + rng.choice(recovered) - 1])
        base += length
    return int(order[base])


def check_tags():
    rng = Random(20261220)
    tests = 0
    for bits, length, capacity in (
        (24, ONE_READ, 4),
        (24, LIMIT, 5),
        (23, max(batches(2)), 4),
        (20, max(batches(16)), 4),
        (14, max(batches(BLOCKS)), 4),
    ):
        field = fq_default_ctx(2, bits, "a")
        for count in range(capacity + 1):
            for _ in range(12):
                sample = sorted(rng.sample(range(1, length + 1), count))
                values = tuple(map(word, readings(sample, field, capacity)))
                assert decode_block(values, length, field) == sample
                tests += 1
        ends = [1, length]
        assert recover(readings(ends, field, capacity), field) == ends
        tests += 1
    print("Sparse decoding controls", tests)


def eligible_marks(clean, marks):
    """Compress the public labels in small chunks to avoid a dense index array."""
    result = np.empty(C, dtype=np.uint8)
    base = 0
    for start in range(0, len(clean), 1 << 17):
        block = slice(start, start + (1 << 17))
        keep = np.unpackbits(clean[block], bitorder="little").view(np.bool_)
        hits = np.unpackbits(marks[block], bitorder="little")[keep]
        result[base : base + len(hits)] = hits
        base += len(hits)
    assert base == C
    return result


def replay_reads():
    clean, _ = replay()
    with TemporaryDirectory() as folder:
        exe = compile_native(folder, "grid_parallel_pelldiskmiddense")
        marks = np.frombuffer(dense_sweep(exe, 4, SIZE), dtype=np.uint8)
    active = eligible_marks(clean, marks)
    lengths = batches(BLOCKS)
    field = fq_default_ctx(2, 14, "a")
    table = power_table(max(lengths), field)
    # Independently construct every table entry in FLINT, including the last tag.
    reference = np.array(
        [[word(value) for value in readings([r], field, 4)] for r in range(len(table))],
        dtype=np.uint32,
    )
    assert np.array_equal(table, reference)
    begin = process_time()
    order = np.arange(C, dtype=np.uint32)
    np.random.default_rng(20261220).shuffle(order)
    start = process_time()
    all_words = []
    count = 0
    base = 0
    for length in lengths:
        local = np.flatnonzero(active[order[base : base + length]]) + 1
        all_words.append(packed(table, local))
        count += len(local)
        base += length
    end = process_time()
    assert base == LIMIT
    print(
        "Permutation and all block reductions in CPU seconds",
        start - begin,
        end - start,
    )
    print(
        "Selected marks at q=4, first and last words",
        count,
        all_words[0],
        all_words[-1],
    )
    # Recheck the block indexing by a separate indexed XOR reduction.
    groups = np.repeat(np.arange(BLOCKS, dtype=np.uint16), lengths)
    starts = np.cumsum([0] + lengths[:-1])
    control = np.zeros((BLOCKS, 4), dtype=np.uint32)
    for first in range(0, LIMIT, 1 << 17):
        last = min(first + (1 << 17), LIMIT)
        positions = np.flatnonzero(active[order[first:last]]) + first
        blocks = groups[positions]
        tags = positions - starts[blocks] + 1
        np.bitwise_xor.at(control, blocks, reference[tags])
    assert np.array_equal(control, all_words)
    rng = Random(20261220)
    # Exercise real batch boundaries and the terminal uninspected rank.
    samples = [
        [],
        [0],
        [lengths[0] - 1],
        [lengths[0]],
        [LIMIT - 1],
        [LIMIT],
        [0, 1, 5, 12, LIMIT - 1],
    ]

    def read(ranks):
        return packed(table, np.flatnonzero(active[ranks]) + 1)

    for indices in samples:
        active.fill(0)
        active[order[indices]] = 1
        result = propose(read, order, lengths, field, rng)
        assert result in set(map(int, order[indices[:4] or [LIMIT]]))
        j = selected_label(result, clean)
        assert clean[j // 8] & (1 << (j % 8))
    print(
        "Packed table entries, block sums, synthetic proposals",
        len(table),
        len(control),
        len(samples),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    report()
    check_tags()
    replay_reads()
