"""Finite register fold for two translated slabs, with priced truncations."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import floor, isqrt
from time import process_time

from prime_moment_row import monomial
from prime_norm_half_fiber import euler7
from prime_norm_half_jump import positive
from prime_norm_half_lottery import L, PAIR, V
from prime_norm_half_lottery_slope import MODULUS, SEED
from prime_norm_half_lottery_window import WIDTH, advance, projected_floor, quotient, read, window
from primitive import divide, multiply


def jump(seed, steps):
    return divide(multiply(seed, monomial(steps, MODULUS)), MODULUS)[1]


def taps(mask):
    return [i for i in range(mask.bit_length()) if mask >> i & 1]


def reciprocal(denominator, length):
    """Divide in the index variable. Never expand a physical shift."""
    mask = (1 << length) - 1
    result = 1
    shifts = 0
    for bit in range((length - 1).bit_length()):
        previous = result
        for i in taps(denominator)[1:]:
            shift = i << bit
            if shift < length:
                result ^= previous << shift
                shifts += 1
        result &= mask
    assert multiply(result, denominator) & mask == 1
    return result, shifts


def masks(rows, bits):
    length = rows - bits + 1
    denominator = quotient(SEED, MODULUS)[1]
    inverse, shifts = reciprocal(denominator, length)
    result = []
    for offset in (bits - 1, rows + bits - 1):
        first = quotient(jump(SEED, offset), MODULUS)[0]
        last = quotient(jump(SEED, offset + length), MODULUS)[0]
        finite = multiply(inverse, first) & ((1 << length) - 1)
        assert multiply(finite, denominator) == first ^ (last << length)
        result.append((finite, first, last))
    return result, denominator, shifts


def parity_masks(rows, skip, offsets):
    """Even-stride impulse numerators for the original slot order."""
    length = rows - skip
    denominator = quotient(SEED, MODULUS)[1]
    inverse, shifts = reciprocal(denominator, length)

    def numerator(offset):
        raw = window(jump(SEED, offset), MODULUS, 137)
        even = sum(((raw >> (2 * j)) & 1) << j for j in range(69))
        return multiply(even, denominator) % 2**69

    result = []
    for extra in offsets:
        first = numerator(2 * skip + extra)
        last = numerator(2 * rows + extra)
        finite = multiply(inverse, first) & ((1 << length) - 1)
        assert multiply(finite, denominator) == first ^ (last << length)
        result.append((finite, first, last))
    return result, shifts


def frobenius(value, iterations):
    for _ in range(iterations):
        value = divide(multiply(value, value), MODULUS)[1]
    return value


def physical_parity():
    rows = WIDTH // 2
    for skip, phases in ((0, 2), (31, 3)):
        start = process_time()
        data, shifts = parity_masks(rows, skip, range(phases))
        elapsed = process_time() - start
        print("even stride skip, cpu, shifts, weights, taps", skip, round(elapsed, 6), shifts,
              [m.bit_count() for m, _, _ in data],
              [(a.bit_count(), b.bit_count()) for _, a, b in data])
        if skip:
            counts = []
            for slab, boundary in product((0, 1), (1, 2)):
                indices = {i + j for q in range(2) for i in taps(data[q + slab][boundary])
                           for j in range(32)}
                counts.append(len(indices))
            print("shared parity rational queries", counts, sum(counts))
    for power in range(6):
        for positions in ((0,), (WIDTH - 1,), (1, 7777, WIDTH - 1)):
            raw = transformed = 0
            for index in positions:
                raw ^= monomial(WIDTH - 1 - index, MODULUS)
                transformed ^= monomial((WIDTH - 1 - index) << power, MODULUS)
            assert frobenius(raw, power) == transformed
            assert frobenius(transformed, 23 - power) == raw
    packed, _, triple, _, _ = projected_floor(WIDTH, 64, guard=False)
    eta = 2 * 31**2 * (1 + F(1, 2**820)) / (83_048_000 * F(".69314"))**2
    exact = packed - WIDTH * (F(1, 2) - triple / 3) * (eta - PAIR / L**2)
    print("124-debit floor", float(exact - 124 * V / L))
    main = {(k - 2 * p, p) for k in range(1, 65) for p in range(k // 2 + 1)}
    edges = {(i, j) for p in range(1, 33) for i in (p - 1, rows - 1 + p)
             for j in range(65 - 2 * p)}
    assert len(main) == 1088 and len(edges) == 2048
    print("feedback targets, edge slots", len(main), len(edges))


def expanded_support(mask):
    for step in (1, 2, 4, 8, 16, 32):
        mask |= mask << step
    return mask


def physical():
    rows = WIDTH // 2
    length = rows - 63
    start = process_time()
    data, denominator, shifts = masks(rows, 64)
    elapsed = process_time() - start
    first, second = [m for m, _, _ in data]
    weights = first.bit_count() + second.bit_count()
    assert 3_701_601 - 126 <= weights <= 4_198_400
    assert all(jump(state, rows) >= 32 for state in range(1, 32))
    covered = [expanded_support(m) for m in (first, second)]
    all_slots = sum(m.bit_count() for m in covered)
    all_rows = (covered[0] | covered[1]).bit_count()
    assert WIDTH - 252 - 31 <= all_slots <= WIDTH
    assert rows - 126 <= all_rows <= rows
    print("mask cpu, inverse shifts, denominator", round(elapsed, 6), shifts, denominator.bit_count())
    print("single weights, row union, all slots, all rows", first.bit_count(),
          second.bit_count(), (first | second).bit_count(), all_slots, all_rows)
    rational = [poly for _, first, last in data for poly in (first, last)]
    query_counts = [len({i + j for i in taps(poly) for j in range(64)}) for poly in rational]
    print("rational weights, query counts, total", [p.bit_count() for p in rational],
          query_counts, sum(query_counts))
    period = 2**23 - 1
    prefix = (3 * 2**76 // period) * (2**23 - 8192) // 2
    years = F(prefix, 8 * 320 * 10**9 * 365 * 86400)
    assert prefix > 2**76
    print("upper slab prefix nonzeros lower, years", prefix, float(years))
    packed, _, triple, _, _ = projected_floor(WIDTH, 64, guard=False)
    eta = 2 * 31**2 * (1 + F(1, 2**820)) / (83_048_000 * F(".69314"))**2
    exact = packed - WIDTH * (F(1, 2) - triple / 3) * (eta - PAIR / L**2)
    edge = exact - 252 * V / L
    assert edge > F(".50016")
    print("exact and edge-debited floor", float(exact), float(edge))
    base = (365 - 75) * 86400 - 10800 - 2 * 546_863_877 * F(".0066899224")
    for visits in (WIDTH, 64 * weights, 64 * 4_198_400):
        # A sequential register pass supplies both masks, skipping their 63-bit gap.
        net = base - F(WIDTH + 69 + visits, 1000)
        print("visits, slow, fast", visits, floor(net - 80 - 2 * 761_534_917 * F(".001")),
              floor(net - 16))


def register(flags):
    state = 0
    for mark in flags:
        state = advance(state, MODULUS) ^ (SEED if mark else 0)
    return state


def toy():
    bits = 6
    gap = 2048
    limit = 2 * gap - 1
    counts = positive(24 * limit + 7)
    tape = euler7(limit)
    packed = sum(bit << i for i, bit in enumerate(tape))
    stats = Counter()
    for rows in (8, 11):
        length = rows - bits + 1
        data, denominator, _ = masks(rows, bits)
        phases, _ = parity_masks(rows, bits // 2 - 1, range(3))
        for a, b in product(range(3), repeat=2):
            shift = 20 * (2 * b + 1)
            origin = 5 + 20 * a
            end = origin + (rows - 1) * shift
            assert end < gap
            filtered = read(packed, shift, 1, denominator, limit)
            flags = [[counts[24 * (origin + shift * i + slab * gap) + 7] % 2
                      for i in range(rows)] for slab in range(2)]
            original = register(mark for pair in zip(*flags) for mark in pair)
            permuted = register(flags[0] + flags[1])
            direct = 0
            for j in range(rows):
                for slab in (0, 1):
                    if tape[end + slab * gap - j * shift]:
                        direct ^= jump(SEED, 2 * j + 1 - slab)
            assert direct == original
            stats["rows"] += 1
            stats["permutation changes"] += original != permuted
            targets = [end + gap - (bits - 1 - i) * shift for i in range(bits)]
            for depth in range(12):
                residues = {t % (1 << depth) for t in targets}
                assert len(residues) == min(bits, 2**max(0, depth - 2))
                stats["depths"] += 1
            for i, target in enumerate(targets):
                t, phase = divmod(i, 2)
                original_bit = 0
                for slab in (0, 1):
                    mask = phases[phase + slab][0]
                    short = rows - bits // 2 + 1
                    for h in taps(mask):
                        original_bit ^= tape[origin + (short - 1 + t - h) * shift + (1 - slab) * gap]
                    for row, mark in enumerate(flags[1 - slab]):
                        if mark and not t <= row < t + short:
                            state = jump(SEED, 2 * (rows - 1 - row) + slab + i)
                            original_bit ^= state >> 68
                assert original_bit == (window(original, MODULUS, bits) >> i) & 1
                finite = rational = initial = reversed_slabs = missing = 0
                for slab, (mask, first, last) in enumerate(data):
                    degree = target - slab * gap
                    for j in taps(mask):
                        finite ^= tape[degree - j * shift]
                        reversed_slabs ^= tape[target - (1 - slab) * gap - j * shift]
                    for j in taps(first):
                        if degree >= j * shift:
                            initial ^= filtered[degree - j * shift]
                    for j in taps(last):
                        if degree >= (j + length) * shift:
                            rational ^= filtered[degree - (j + length) * shift]
                    for row, mark in enumerate(flags[1 - slab]):
                        if mark and not i <= row < i + length:
                            state = jump(SEED, slab * rows + rows - 1 - row + i)
                            missing ^= state >> 68
                assert finite == rational ^ initial
                assert finite ^ missing == (window(permuted, MODULUS, bits) >> i) & 1
                stats["bits"] += 1
                stats["edge errors"] += missing
                stats["infinite errors"] += finite != initial
                stats["reversed errors"] += reversed_slabs != finite
    assert all(stats[name] for name in ("edge errors", "infinite errors", "reversed errors"))
    print("controls", dict(stats))


def feedback():
    gap = 8192
    limit = 65 * gap - 1
    counts = positive(24 * limit + 7)
    # Enumerate the small quadratic supports directly. Looking up each
    # bit by shifting an entire packed tape would cost quadratic time.
    tape = bytearray(limit + 1)
    for u in range(-isqrt(limit), isqrt(limit) + 1):
        degree = 2 * u * (3 * u - 1)
        if degree > limit:
            continue
        for v in range(isqrt(2 * (limit - degree)) + 1):
            index = degree + v * (v + 1) // 2
            if index <= limit:
                tape[index] ^= 1
    stats = Counter()
    for rows in (8, 11):
        data, _ = parity_masks(rows, 0, range(2))
        word = window(SEED, MODULUS, 2 * rows + 65)
        for a, b in product(range(3), repeat=2):
            origin = 5 + 20 * a
            shift = 20 * (2 * b + 1)
            end = origin + (rows - 1) * shift
            assert end + 32 * shift < gap
            for k in range(1, 65):
                control = main = upper = lower = 0
                for h in range(rows):
                    for j in range(k + 1):
                        label = 24 * (end - h * shift + j * gap) + 7
                        control ^= (counts[label] & 1) & (word >> (2 * h + k - j))
                for p in range(k // 2 + 1):
                    level = k - 2 * p
                    for phase in range(min(2, level + 1)):
                        degree = end + p * shift + (level - phase) * gap
                        for h in taps(data[phase][0]):
                            main ^= tape[degree - h * shift]
                    if p:
                        for j in range(level + 1):
                            base = end + p * shift + j * gap
                            upper ^= tape[base] & (word >> (level - j))
                            lower ^= tape[base - rows * shift] & (word >> (2 * rows + level - j))
                assert control == main ^ upper ^ lower
                stats["bits"] += 1
                stats["omitted upper"] += upper
                stats["omitted lower"] += lower
                stats["omitted both"] += upper ^ lower
    assert all(stats[name] for name in ("omitted upper", "omitted lower", "omitted both"))
    print("feedback", dict(stats))


if __name__ == "__main__":
    physical()
    toy()
    physical_parity()
    feedback()
