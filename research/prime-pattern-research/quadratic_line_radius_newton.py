"""Sharp low-bit product filters and sparse alias witnesses for the cubic trace."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from itertools import product
from math import isqrt

from flint import arb, ctx, fmpz

from quadratic_line_middle import divisors
from quadratic_line_radius import X_BITS
from quadratic_line_radius_boxes import in_box
from quadratic_line_radius_code import Decoder
from quadratic_line_radius_orientation import selected
from quadratic_line_radius_ternary import admitted, first_power
from smooth import row_rank


@dataclass(frozen=True)
class Filter:
    drop: int
    limit: Fraction
    negative: int
    positive: int
    size: int
    support: tuple
    full_rank: int
    selected_rank: int


FULL = Filter(3, Fraction(2), 9, 18, 32, (0, 20), 28, 16)
TRIM = Filter(7, Fraction(23, 16), 729, 1049, 2048, (0, 1056, 1280, 1312), 1760, 883)
POWER = 209_590_343
GF4 = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
PHASE = (1, 2, 3)


def optimum(s, t):
    return 1+max(j for j in range(s, s+t+1) if j & s == s)


def pascal_rank(rows, size, width):
    """Rank on the given row set of the first width binary Pascal columns."""
    if not width or not rows:
        return 0
    if width == size:
        return len(rows)
    half = size//2
    low = {i for i in rows if i < half}
    high = {i-half for i in rows if i >= half}
    if width <= half:
        return pascal_rank(low | high, half, width)
    return len(low | high)+pascal_rank(low & high, half, width-half)


def selected_rows(size, sign):
    # All lifts are required to be units at three. Include the high-valuation ends.
    rows = set()
    for i in range(size):
        for lift in range(1, 13):
            d = sign+8*(i+size*lift)
            if d % 3 and selected(d):
                rows.add(i)
                break
    assert len(rows) == size//2+1
    return rows


def product_rows(size, step, support, sign):
    """Each set bit indexes a possible cofactor in the same sign class."""
    modulus = 8*size
    rows = []
    for i in range(size):
        inverse = pow(sign+8*i, -1, modulus)
        columns = [(((1+8*step*k)*inverse-sign)//8) % size for k in support]
        rows.append(sum(1 << j for j in columns))
    return rows


def check_optima():
    stats = Counter()
    for size, step in product((2, 4, 8), (1, 3, 5, 27)):
        selected_set = selected_rows(size, 1)
        ranks = {}
        for mask in range(1, 1 << size, 2):
            support = [k for k in range(size) if mask >> k & 1]
            rows = product_rows(size, step, support, 1)
            rank = row_rank(rows)
            ranks[mask] = rank
            assert row_rank(rows[i] for i in selected_set) == pascal_rank(
                selected_set, size, rank)
            # Independently build both orientation blocks by actual products.
            for left, right in ((9, 25), (7, 23)):
                ds = [left+32*i for i in range(size)]
                es = [right+32*i for i in range(size)]
                ds = [d if d % 3 else d+32*size for d in ds]
                es = [e if e % 3 else e+32*size for e in es]
                assert all(map(selected, ds)) and not any(map(selected, es))
                inverse = pow(step, -1, size)
                block = []
                for d in ds:
                    offsets = [((d*e-1)//32)*inverse % size for e in es]
                    block.append(sum(((mask >> k) & 1) << j for j, k in enumerate(offsets)))
                assert row_rank(block) == rank
                stats["orientation blocks"] += 1
            stats["masks"] += 1
        for s in range(size):
            for t in range(size-s):
                forbidden = sum(1 << (k % size) for k in range(-s, t+1) if k)
                best = min(r for m, r in ranks.items() if not m & forbidden)
                assert best == optimum(s, t) >= max(s, t)+1
                stats["minima"] += 1
                stats["below dyadic"] += best < 1 << max(s, t).bit_length()
    print("Exhaustive product masks", dict(stats))


def gf4_rank(rows):
    pivots = {}
    for row in rows:
        for j in range(len(row)):
            value = row[j]
            if not value:
                continue
            if j not in pivots:
                inverse = (0, 1, 3, 2)[value]
                pivots[j] = [GF4[inverse][v] for v in row]
                break
            row = [x ^ GF4[value][y] for x, y in zip(row, pivots[j])]
    return len(pivots)


def cocycles():
    stats = Counter()
    for size in (2, 4, 8):
        for values in product(PHASE, repeat=size-1):
            b = (1,)+values
            inverse = [(0, 1, 3, 2)[v] for v in b]
            # Two-term kernel on the group in exponent coordinates.
            weight = [int(i in (0, size-1)) for i in range(size)]
            twisted = []
            ordinary = []
            for i in range(size):
                products = [(i+j) % size for j in range(size)]
                row = [weight[k]*inverse[k] for k in products]
                ordinary.append(row)
                twisted.append([GF4[GF4[b[i]][b[j]]][v] for j, v in enumerate(row)])
            assert gf4_rank(twisted) == gf4_rank(ordinary)
            stats["multiplicative"] += 1
        for carry in (0, 1):
            for bits in product((0, 1), repeat=size):
                # Choose the entire row correction from the fiber i+j=0.
                matrix = []
                for i in range(size):
                    a = bits[-i] ^ (carry and i != 0)
                    matrix.append([a ^ bits[j] ^ (carry and i+j >= size)
                                   for j in range(size)])
                if len({matrix[i][(1-i) % size] for i in range(size)}) == 1:
                    assert not carry
                    assert all(matrix[i][j] == matrix[0][(i+j) % size]
                               for i, j in product(range(size), repeat=2))
                    stats["two constant fibers"] += 1
                stats["additive"] += 1
    print("Cocycle controls", dict(stats))


def dense_checks():
    stats = Counter()
    for h, size, sign in product((3, 9), (4, 8), (1, -1)):
        units = [d for d in range(3*h) if d % 3]
        indices = selected_rows(size, sign)
        for support in ((0,), (0, 2)):
            binary = product_rows(size, h, support, sign)
            expected = row_rank(binary[i] for i in indices)*(2*h//3)
            rows = []
            for i, d in product(indices, units):
                phases = [PHASE[((d*e-1)//h) % 3] if (d*e-1) % h == 0 else 0
                          for e in units]
                rows.append([value*((binary[i] >> j) & 1)
                             for j in range(size) for value in phases])
            assert gf4_rank(rows) == expected
            stats["periodic matrices"] += 1
            stats["field rank sum"] += expected
    print("Dense trace controls", dict(stats))


def target_witnesses(rule, sign):
    """For every alias force a selected prime at shell 32 in some allowed draw."""
    limit = int(rule.limit*2**32)
    witnesses = []
    for p in range(limit-32+(8+sign), limit-2**16, -32):
        if not fmpz(p).is_prime():
            continue
        a = (pow(2, X_BITS, p)-1) % p
        if a:
            assert selected(p) and p > 2**20
            step = 8*pow(3, POWER-1-rule.drop, p) % p
            witnesses.append((p, a*a % p, step))
    used = set()
    for k in range(-rule.negative, rule.positive+1):
        for p, constant, step in witnesses:
            value = (constant+k*step) % p
            if pow(value, (p-1)//2, p) == 1:
                if k % 4 == 0:
                    assert pow(p, -1, 32) == (25 if sign == 1 else 23)
                used.add(p)
                break
        else:
            raise AssertionError((rule.drop, sign, k))
    return len(used)


def target_checks():
    low, high = Fraction(112372, 100000), Fraction(112373, 100000)
    with ctx.workprec(128):
        ratio = (POWER*arb(3).log()-2*X_BITS*arb(2).log()).exp()
        assert low.numerator < ratio*low.denominator
        assert high.numerator > ratio*high.denominator
    for rule in (FULL, TRIM):
        s, t, size = rule.negative, rule.positive, rule.size
        for ratio_bound in (low, high):
            step = 8*ratio_bound/3**(rule.drop+1)
            assert 1//step == s and rule.limit//step == t
            assert s*step < 1-Fraction(1, 2**25)
            assert t*step+Fraction(1, 8192) < rule.limit-Fraction(1, 2**16)
        assert optimum(s, t) == rule.full_rank
        assert all(k % size not in rule.support for k in range(-s, t+1) if k)
        h = pow(3, POWER-1-rule.drop, size)
        for sign in (1, -1):
            selected_set = selected_rows(size, sign)
            reference = product_rows(size, h, (0,), sign)
            rows = product_rows(size, h, rule.support, sign)
            assert row_rank(rows) == rule.full_rank
            assert row_rank(reference[i] for i in selected_set) == size//2+1
            rank = row_rank(rows[i] for i in selected_set)
            assert rank == rule.selected_rank == pascal_rank(selected_set, size, rule.full_rank)
            inverse_columns = sum(reference[i] for i in selected_set)
            pruned = row_rank(rows[i] & inverse_columns for i in selected_set)
            complete = row_rank(rows[i] for i in range(1, size, 4))
            assert complete == optimum(s//4, t//4) == rule.full_rank//4
            used = target_witnesses(rule, sign)
            print("Drop, sign, full, selected, pruned, block, offsets, witness primes",
                  rule.drop, sign, rule.full_rank, rank, pruned, complete, s+t+1, used)


@cache
def coefficient(m, a, trimmed):
    bit = 0
    for d in divisors(m):
        e = m//d
        if d % 8 == e % 8 and d % 8 in (1, 7) and selected(d):
            bit ^= admitted(d, e, a) if trimmed else in_box(d, e, a)
    return bit


def literal_products(a):
    table = bytearray(2 << (2*a))
    for j in range(1, 2*a):
        for d in range(2**j+1, 2**(j+1), 2):
            if d % 3 and d % 8 in (1, 7) and selected(d):
                for e in range(d % 8, 2**(2*a-j), 8):
                    if e % 3:
                        table[d*e] ^= 1
    return table


def projected(n, a, rule, h, size, support, table):
    step = 8*h
    cap = int(rule.limit*2**(2*a))
    start = -((n-1)//step)
    end = (cap-1-n)//step
    answer = 0
    aliases = []
    for residue in support:
        for k in range(start+(residue-start) % size, end+1, size):
            m = n+step*k
            bit = coefficient(m, a, rule == TRIM)
            if table is not None:
                assert table[m] == bit
            answer ^= bit*PHASE[8*k % 3]
            if k and bit:
                aliases.append((k, m))
    return answer, aliases


def miniature():
    decoder = Decoder(362)
    field = decoder.field
    omega = field.generator(3)
    for rule in (FULL, TRIM):
        size = rule.size
        stats = Counter()
        failures = {}
        for a in range(9, 20, 2):
            x = 2**a
            if x < 8*size:
                continue
            table = literal_products(a) if a == 9 else None
            h = first_power(x*x)//3**(rule.drop+1)
            safe = x*x < 8*h*(rule.negative+1) and rule.limit*x*x < 8*h*(rule.positive+1)
            if not safe:
                stats["outside heights"] += 1
            for wheel, u in product((1, 7), range(1, 12, 2)):
                slopes = range(1, isqrt(x-2)//(wheel*u)+1, 2)
                if not slopes:
                    continue
                actual = wanted = wrong = 0
                for i, t in enumerate(slopes):
                    n = (x-1)**2-x*(wheel*u*t)**2
                    answer = len(divisors(n))//2 % 2
                    assert n % (8*size) == 1 and n % 3
                    value, aliases = projected(n, a, rule, h, size, rule.support, table)
                    control, _ = projected(n, a, rule, h, size//2, (0,), table)
                    guard, _ = projected(n, a, rule, h, size, (0,), table)
                    assert guard == answer
                    if value != answer:
                        assert not safe and aliases
                        failures.setdefault(a, (n, aliases))
                    stats["labels"] += 1
                    stats["literal labels"] += table is not None
                    stats["label misses"] += value != answer
                    stats["control misses"] += control != answer
                    tag = decoder.tags[i]
                    high = field.mul(tag, omega)
                    phases = (0, tag, high, tag ^ high)
                    wanted ^= tag*answer
                    actual ^= phases[value]
                    wrong ^= phases[control]
                stats["batches"] += 1
                stats["word misses"] += actual != wanted
                stats["control word misses"] += wrong != wanted
        if rule == FULL:
            assert stats["labels"] == 1528 and stats["batches"] == 65
        print("Miniature drop", rule.drop, dict(stats), "first misses", failures)
        coefficient.cache_clear()


if __name__ == "__main__":
    ctx.threads = 1
    check_optima()
    cocycles()
    dense_checks()
    target_checks()
    miniature()
