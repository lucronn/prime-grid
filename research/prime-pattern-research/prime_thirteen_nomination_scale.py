"""Check the largest historical panels and apply the rule to the saved prize grid."""
from collections import Counter
from hashlib import sha256
from math import gcd

from flint import ctx, fmpz
import numpy as np
from sympy.ntheory.primetest import MERSENNE_PRIME_EXPONENTS

from mersenne import screened_probability
from prime_thirteen_directions import STEP
from prime_thirteen_euler import checked_prime, digits
from prime_thirteen_exponents import EXAMPLE, WIDTH, segment
from prime_thirteen_line_check import first_hit
from prime_thirteen_line_screen import prepare
from prime_thirteen_nomination import SHALLOW, first_divisor, lower_tail, ranks
from prime_thirteen_nomination_check import panel


def same_support(m):
    while gcd(m, STEP) != 1:
        m //= gcd(m, STEP)
    return m == 1


def large_reports():
    cases = sorted(p for p in MERSENNE_PRIME_EXPONENTS if digits(p) > 10_000_000)
    assert len(cases) == 8
    scales = [m for m in range(1, 129) if same_support(m)]
    offsets = sorted({sign * j * m for m in scales for j in range(1, 7) for sign in (-1, 1)})
    results = {m: [] for m in scales}
    for p in cases:
        block = p // WIDTH * WIDTH
        pool = [x for x in panel(p) if first_divisor(x) > SHALLOW]
        pool.remove(p)
        choices = np.array([p, *pool])
        columns = {}
        for r in offsets:
            low = block + r * STEP
            flags = segment(low, low + WIDTH)
            marks = flags[choices - block]
            assert marks.tolist() == [int(fmpz(x).is_prime()) for x in (choices + r * STEP).tolist()]
            columns[r] = marks
        for m in scales:
            scores = sum(columns[m * j] for j in range(-6, 7) if j).tolist()
            values, _, _ = ranks(scores)
            ordered = sorted(scores, reverse=True)
            assert values[0] == 2 * ordered.index(scores[0]) + ordered.count(scores[0]) + 1
            results[m].append(values)
        print("Report, survivors, D and 2D midranks", p, len(choices),
              results[1][-1][0] / 2, results[2][-1][0] / 2)
    sums = {m: sum(row[0] for row in rows) / 2 for m, rows in results.items()}
    print("Scales, distinct offsets, uniform positions", len(scales), len(offsets),
          sum(len(row) + 1 for row in results[1]) / 2)
    for m in (1, 2):
        print("Scale, positions, lower tail, as good incl self", m, sums[m],
              float(lower_tail(results[m])), sum(total <= sums[m] for total in sums.values()))


def prize_demonstration():
    lines, pairs, _ = prepare()
    scores = {p: sum(checked_prime(p + r * STEP) for r in range(-6, 7) if r) for p in pairs}
    order = sorted(scores, key=lambda p: (-scores[p], p))
    assert order[:3] == [332_292_043, 382_516_889, 397_502_563]
    assert [scores[p] for p in order[:4]] == [8, 8, 8, 7]
    digest = sha256()
    hits = {}
    for p, c in pairs.items():
        hits[p] = first_hit(p)
        digest.update(f"{p},{c},{hits[p]},{first_hit(c)}\n".encode("ascii"))
    assert digest.hexdigest() == "99af3e6e2db20def21fe1e9d65b9a2aaa935885bed5a8150d0b739e28d683118"
    print("Score counts", sorted(Counter(scores.values()).items()))
    quarter = order[:len(order) // 4]
    for group in (quarter, order):
        print("Selected and passed", len(group), sum(hits[p] == 0 for p in group))
    for p in order[:3]:
        print("Rank, p, digits, score, k", order.index(p) + 1, p, digits(p), scores[p], hits[p])
        print("Rows", [r for r in range(-6, 7) if r and checked_prime(p + r * STEP)])
        print("Original line start, spacing, row (1-based)",
              [(row[0], row[1] - row[0], row.index(p) + 1) for row in lines if p in row])
        assert hits[p] == 0
        assert all(pow(2, p, 2 * k * p + 1) != 1 for k in range(1, SHALLOW + 1))

    # PrimeNet status from 2026-12-23. Recheck the two witnesses offline.
    for p, k, q in ((order[0], 1_223_477, 813_103_343_787_023),
                    (EXAMPLE, 25_500, 17_055_644_349_001)):
        assert fmpz(q).is_prime() and 1 < q == 2 * k * p + 1 and q.bit_length() < p
        assert pow(2, p, q) == 1 and pow(fmpz(2), p, fmpz(q)) == 1
        assert pow(2, p, q + 2) != 1
        print("Verified p, digits, k, divisor", p, digits(p), k, q)
    for p in order[1:3]:
        print("TF76 heuristic only, p and inverse probability", p, 1 / screened_probability(p, 76))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    ctx.threads = 1
    large_reports()
    prize_demonstration()
