"""Which endpoint powers can help with a fourth-root GFN checkpoint?"""

import sys
from bisect import bisect_right
from collections import Counter
from itertools import pairwise
from math import gcd, prod
from pathlib import Path

from flint import arb, ctx
from gmpy2 import jacobi, mpz, powmod

from grid_census import STEPS, check_results, read, records, restore
from grid_external_reuse import read_bases
from grid_parallel_pelldiskmiddensequarter import (
    covered,
    full_order_control,
    order_parts,
    verify,
)

LENGTH = 1 << 22
GROUP = 5


def archive_inputs():
    parents = check_results()
    assert (len(parents), min(parents), max(parents)) == (
        3536,
        332_192_831,
        1_000_000_007,
    )
    prior, _ = restore()
    prp = records(read("all-prp.csv.gz"))
    assert Counter((row[5], row[6]) for _, row in prp) == {
        ("1", "3"): 2769,
        ("4", "3"): 35,
        ("0", "3"): 2,
    }
    cf = records(prior["all-prpcf.csv.gz"])
    assert len(cf) == 6 and all(tuple(row[6:8]) == ("5", "3") for _, row in cf)
    assert len(records(prior["all-ll.csv.gz"])) == 1072
    pairs = {
        (int(row[0]), int(row[3], 16))
        for status, row in prp
        if status.startswith("Verified") and row[5] == "1" and "_" not in row[3]
    }
    words = dict(pairs)
    assert len(pairs) == len(words) == 2134 and min(words) == min(parents)

    folder = Path(__file__).resolve().parents[2] / "gfn24"
    sys.path.insert(0, str(folder / "products"))
    import run as archive

    _, ordinary, _, digest = archive.reference.history()
    assert digest == "faaaa31788434999dbc1f0cbd325b5ad40baad1b34b8b269dd9fb1f7d167e19b"
    _, packed, _ = read_bases()
    live = sorted(set(ordinary) | packed)
    assert len(live) == 6688 and all(covered(b, LENGTH) for b in live)
    return live, words


def symbol_check(words):
    for alias, count in [(1088, 1081), (1100, 1059), (1120, 1061), (1160, 1040)]:
        symbols = Counter()
        for word in words.values():
            odd = word // (word & -word)
            symbols[int(jacobi(1 + pow(alias, 1 << 25, odd), odd))] += 1
        assert symbols[-1] == count and symbols[0] == 0
        print(
            "Literal 64-bit inputs, alias, negative, positive",
            alias,
            symbols[-1],
            symbols[1],
        )


def odd_parts(b):
    radical, parts = order_parts(b)
    u = radical // 2
    return u, prod(parts) // u


def split(b):
    a = (b & -b).bit_length() - 1
    return a, b >> a


def block_starts(positions, bits, width):
    """Cover [positions[0], positions[0]+bits) with the available starts."""
    starts = [positions[0]]
    while starts[-1] + width < positions[0] + bits:
        pos = positions[bisect_right(positions, starts[-1] + width) - 1]
        assert pos > starts[-1]
        starts.append(pos)
    return [p - starts[0] for p in starts]


def census(live, positions):
    rows = {}
    odd = []
    for b in live:
        a, d = split(b)
        assert a <= 18 and 4 * a * LENGTH < positions[0]
        if a <= 2:
            odd.append(d)
        u, extra = odd_parts(b)
        assert extra < 1 << 650
        log_s = (3 * LENGTH * arb(d).log() - arb(extra).log()) / arb(2).log()
        bit_s = int(log_s.floor().unique_fmpz()) + 1
        bit_su = int((log_s + arb(u).log() / arb(2).log()).floor().unique_fmpz()) + 1
        rows[b] = 3 * a * LENGTH, bit_s, bit_su

    assert len(set(odd)) == len(odd) == 3445
    assert max(odd) < 5 * min(odd) and 5 * min(odd) > 2**20
    limit = 20 * 4 * LENGTH - 1300
    assert sum(p < limit for p in positions) == 1594
    print("Two-target exclusion", len(odd), min(odd), max(odd), limit)

    span = max(row[2] for row in rows.values())
    end = positions[0] + span
    available = [p for p in positions if p < end] + [end]
    gap = max(b - a for a, b in pairwise(available))
    assert (span, gap) == (244_234_717, 16_386_360)
    print(
        "Bits, largest gap, starts",
        span,
        gap,
        [p + positions[0] for p in block_starts(positions, span, gap)],
    )
    ordinary = squares = products = tight = 0
    uses = Counter()
    for b, (low, bit_s, bit_su) in rows.items():
        width = max(low + 1, gap)
        starts = block_starts(positions, bit_su, width)
        uses[len(starts)] += 1
        groups = (len(starts) + GROUP - 1) // GROUP
        ordinary += low + bit_s - 1
        squares += width - 1
        products += width - 1 + groups * (2**GROUP + min(width, bit_su))
        tight += width - 1 == low
        if b == 1088**2:
            assert (low, bit_s, bit_su, len(starts)) == (
                150_994_944,
                102_864_244,
                102_864_248,
                1,
            )
    assert max(uses) == 18 and tight == 4939
    assert (ordinary, squares, products) == (
        1_691_421_359_317,
        256_662_107_331,
        728_456_450_111,
    )
    print(
        "Ordinary squares, conditional squares, total product cap",
        ordinary,
        squares,
        products,
    )
    print("Tight labels, starts by count", tight, sorted(uses.items()))
    assert STEPS == 19575
    print(
        "Minimum remaining from freely moved prefix",
        min(r[0] for r in rows.values()) - STEPS,
    )


def combine(g, low, high, shifts, value, n):
    """Joint binary powering with tables of at most 32 products each."""
    limits = shifts[1:] + [max(shifts[-1] + 1, value.bit_length())]
    digits = [
        (value >> start) % (1 << (end - start)) for start, end in zip(shifts, limits)
    ]
    assert value == sum(d << shift for d, shift in zip(digits, shifts))
    tables = []
    for i in range(0, len(high), GROUP):
        table = [1]
        for x in high[i : i + GROUP]:
            table += [a * x % n for a in table]
        tables.append((table, digits[i : i + GROUP]))
    result = mpz(1)
    for bit in reversed(range(max(low + 1, max(d.bit_length() for d in digits)))):
        if result != 1:
            result = result**2 % n
        if bit == low:
            result = result * g % n
        for table, chunk in tables:
            index = sum(((d >> bit) & 1) << j for j, d in enumerate(chunk))
            if index:
                result = result * table[index] % n
    return result


def controls(real_position):
    # Synthetic short gaps stress splitting, with a true 3^T checkpoint for comparison.
    cases = hits = blocks = corrupted = 0
    labels = [(b, 64) for b in (10, 14, 20, 22, 26, 28)]
    labels += [(b, 64) for b in (278, 614, 892, 898)] + [(46, 128)]
    for b, length in labels:
        prime = full_order_control(b, length)
        f = b**length
        n = mpz(f) ** 4 + 1
        a, d = split(b)
        low = 3 * a * length
        u, extra = odd_parts(b)
        s = d ** (3 * length) // extra
        assert s * extra == d ** (3 * length)
        modulus = s * u
        first = 4 * a * length + 1
        shifts = list(range(0, modulus.bit_length(), 89))
        value = ((s - 1) * pow(2, low - first, modulus)) % modulus
        exponent = 2**low + (value << first)
        mult, rem = divmod(exponent, s << low)
        assert not rem and gcd(mult, b) == 1
        for g in (3, 3 * 2**2, 3**3):
            granted = [powmod(g, 1 << first, n)]
            for previous, current in pairwise(shifts):
                granted.append(powmod(granted[-1], 1 << (current - previous), n))
            result = combine(g, low, granted, shifts, value, n)
            direct = powmod(g, s << low, n)
            assert result == powmod(direct, mult, n)
            flag = verify(b, length, result)
            assert flag == verify(b, length, direct)
            assert not flag or prime
            if g == 3:
                assert flag == prime
            if prime:
                # Once independently proved prime, reduce the true exponent modulo n-1.
                exact = powmod(g, powmod(2, real_position, n - 1), n)
                real_value = (s - 1) * pow(2, low - real_position, modulus) % modulus
                actual = combine(g, low, [exact], [0], real_value, n)
                assert verify(b, length, actual) == flag
                # Multiplication by B changes the representative but leaves z unchanged.
                twists = [x * b % n for x in granted]
                changed = combine(g, low, twists, shifts, value, n)
                assert verify(b, length, changed) == flag
                neighbors = [
                    combine(g, low + j, granted, shifts, value, n) for j in (-1, 1)
                ]
                assert all(not verify(b, length, y) for y in neighbors)
                corrupted += len(neighbors)
            cases += 1
            hits += flag
            blocks = max(blocks, len(shifts))
    print(
        "Reduced checkpoints, passes, maximum blocks, rejected wrong shifts",
        cases,
        hits,
        blocks,
        corrupted,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    live, words = archive_inputs()
    symbol_check(words)
    census(live, sorted(words))
    controls(min(words))
