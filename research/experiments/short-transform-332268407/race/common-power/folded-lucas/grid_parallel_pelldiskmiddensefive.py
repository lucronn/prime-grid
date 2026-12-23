"""A single 109-bit weighted answer at the sharp sampling limit."""

from fractions import Fraction
from itertools import combinations
from math import comb, isqrt
from random import Random

import numpy as np
from flint import ctx, fq_default_ctx

from grid_parallel_pelldiskmiddensebits import ceiling
from grid_parallel_pelldiskmiddensedraw import (
    LIMIT,
    C,
    decode_block,
    empty,
    falling,
    lower,
    perfect,
    read_credit,
)
from grid_parallel_pelldiskmiddenselist import (
    CHECK_SIZE,
    FIELD_SIZE,
    SAMPLE_SIZE,
    decode_five,
)
from grid_parallel_pelldiskmidpowers import readings
from grid_parallel_pellproject import word


def certify():
    """Character moment, mean list size and five-mark recovery bounds."""
    q = FIELD_SIZE
    assert SAMPLE_SIZE == LIMIT and q == 2**24 and CHECK_SIZE == 2**13
    assert isqrt(q) ** 2 == q
    bias_squared = q + 4 * (q - 1) * isqrt(q)
    tenth = q**6 + 105 * q**4 * bias_squared
    mean = 1 + Fraction(comb(LIMIT - 5, 5) * tenth, falling(q - 1, 10))
    assert mean < 7464
    tickets = CHECK_SIZE
    credit = Fraction(tickets, 7464) * (
        1 - Fraction(tickets - 1, tickets) ** 7464
    ) - Fraction(1, tickets)
    assert credit > Fraction(656153, 10**6)
    print("Expected list ceiling, five-mark credit", float(mean), float(credit))

    def guarantee(t):
        four = read_credit(LIMIT, t)
        five = read_credit(LIMIT, t, 5) - four
        fallback = empty(LIMIT, t) - empty(LIMIT + 1, t)
        return four + five * Fraction(638586, 10**6) + fallback

    result = lower([guarantee(t) for t in range(12)], 3)
    assert result == perfect(LIMIT) > Fraction(1, 2) > ceiling(C, LIMIT, 1 << 108)
    print(
        "109-bit lower and 108-bit upper",
        float(result),
        float(ceiling(C, LIMIT, 1 << 108)),
    )


def encode(tags, checks, indices, field):
    """Pack five XOR words into one integer, checks in the high 13 bits."""
    points = [int(tags[i]) for i in indices]
    value = 0
    for i in indices:
        value ^= int(checks[i]) << 96
    for j, power in enumerate(readings(points, field, 4)):
        value |= word(power) << (24 * j)
    return value


def choices(tags, checks, answer, field):
    """Return candidate supports on sampled positions, with priority to sizes 0..4."""
    if not 0 <= answer < 1 << 109:
        raise ValueError("Expected an unsigned 109-bit reading")
    if not answer:
        return [()]
    tags = np.asarray(tags, dtype=np.uint32)
    checks = np.asarray(checks, dtype=np.uint16)
    odd = tuple((answer >> (24 * i)) & (FIELD_SIZE - 1) for i in range(4))
    short = decode_block(odd, FIELD_SIZE - 1, field)
    if short:
        positions = np.flatnonzero(np.isin(tags, short, kind="sort"))
        support = tuple(map(int, positions))
        if (
            len(support) == len(short)
            and encode(tags, checks, support, field) == answer
        ):
            return [support]
    return decode_five(tags, checks, odd, answer >> 96)


def propose(tags, checks, answer, field, order, rng):
    """Return one eligible rank, using the next uninspected rank for an empty answer."""
    matches = choices(tags, checks, answer, field)
    if not matches:
        return None
    support = rng.choice(matches)
    return int(order[rng.choice(support) if support else len(tags)])


def controls():
    """Exhaustive short answers, two five-sets with a tie and a four-set alias."""
    field = fq_default_ctx(2, 24, "a")
    rng = Random(20261220)
    root = field.gen() ** ((FIELD_SIZE - 1) // 9)
    roots = [word(root**i) for i in range(9)]
    assert len(set(roots)) == 9
    translated = [v ^ 2 for v in roots + [0]]
    assert 0 not in translated
    a, b = tuple(range(5)), tuple(range(5, 10))
    checks = [0] * 10
    answer = encode(translated, checks, a, field)
    assert answer == encode(translated, checks, b, field)
    assert set(choices(translated, checks, answer, field)) == {a, b}
    checks[0] = CHECK_SIZE - 1
    assert choices(translated, checks, answer, field) == [b]
    order = list(range(11))
    rng.shuffle(order)
    assert propose(translated, checks, answer, field, order, rng) in {
        order[i] for i in b
    }
    # The nine roots sum to zero in each of the four powers.
    short = tuple(range(5, 9))
    checks = [0] * 9
    answer = encode(roots, checks, a, field)
    assert answer == encode(roots, checks, short, field)
    assert choices(roots, checks, answer, field) == [short]
    checks[0] = 1
    answer = encode(roots, checks, a, field)
    assert choices(roots, checks, answer, field) == [a]
    assert propose(roots, checks, 0, field, order, rng) == order[9]
    # Exercise general positions, bit packing, and conditional fallback.
    checks = [rng.randrange(CHECK_SIZE) for _ in translated]
    tested = 0
    for k in range(6):
        for indices in combinations(range(10), k):
            reading = encode(translated, checks, indices, field)
            assert indices in choices(translated, checks, reading, field)
            tested += 1
    print("Distinct supports tested, deliberate tie and priority verified", tested)


def full_size():
    """Run the packed decision rule on a planted sample at the target size."""
    field = fq_default_ctx(2, 24, "a")
    rng = np.random.default_rng(20261220)
    tags = np.arange(1, FIELD_SIZE, dtype=np.uint32)
    rng.shuffle(tags)
    tags.resize((LIMIT,))
    checks = rng.integers(CHECK_SIZE, size=LIMIT, dtype=np.uint16)
    planted = tuple(sorted(map(int, rng.choice(LIMIT, 5, replace=False))))
    answer = encode(tags, checks, planted, field)
    # Fix the physical order in this control. The theorem randomizes it.
    order = range(LIMIT + 1)
    pick = propose(tags, checks, answer, field, order, Random(20261220))
    assert pick in planted
    print("Planted 109-bit answer and sampled index", hex(answer), pick)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    certify()
    controls()
    full_size()
