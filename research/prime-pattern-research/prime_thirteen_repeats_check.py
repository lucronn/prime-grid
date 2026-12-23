"""Independent checks for repeats of the prime square at spacing 30,030.

Use circular distances between marked residues to test regular copies.
A single CRT sieve followed by periodic checks on consecutive blocks
locates the first gap without presupposing a search limit.
"""

from collections import Counter
from itertools import combinations, product
from math import isqrt, prod


CENTER = 15_113_803
STEP = 30_030
FRAME = {row * STEP + x for row in range(-6, 7) for x in range(-6, 7)}
SPAN = max(FRAME) - min(FRAME)
LIMIT = 13 * 35
BLOCKS = 2048


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


PRIMES = [p for p in range(2, LIMIT + 1) if prime(p)]


def small_starts(shape):
    """A marked integer divisible by a screening prime could equal it."""
    offsets = sorted(z - min(shape) for z in shape)
    for first in range(2, LIMIT + 1):
        assert not all(prime(first + z) for z in offsets), (first, offsets)


def check_union(union):
    assert len(union) <= LIMIT
    for p in PRIMES:
        if p > len(union):
            break
        assert len({z % p for z in union}) < p, p


def circular_tests(shape):
    """With unit step, k copies occupy intervals [z,z+k-1] modulo p.

    The union misses a residue precisely when some circular gap between
    consecutive starting residues exceeds k. Scale by the inverse step
    to apply the same criterion to any nonzero spacing modulo p.
    """
    tests = {k: {} for k in range(2, 14)}
    for p in PRIMES:
        if p > 13 * len(shape):
            break
        residues = {z % p for z in shape}
        assert len(residues) < p
        distances = {}
        for d in range(1, p):
            inverse = pow(d, -1, p)
            starts = sorted(r * inverse % p for r in residues)
            starts.append(starts[0] + p)
            distances[d] = max(b - a for a, b in zip(starts, starts[1:]))
        for k, constraints in tests.items():
            if p <= k * len(shape):
                allowed = {0} | {d for d, gap in distances.items() if gap > k}
                if len(allowed) < p:
                    constraints[p] = allowed
    return tests


def pair_tests(left, right):
    """Directly test all center differences modulo each prime."""
    constraints = {}
    for p in PRIMES:
        if p > len(left) + len(right):
            break
        occupied = {z % p for z in left}
        allowed = {d for d in range(p)
                   if len(occupied | {(z + d) % p for z in right}) < p}
        if len(allowed) < p:
            constraints[p] = allowed
    return constraints


def block_masks(period, p, allowed):
    """For a start s, bit j permits s + j*period modulo p."""
    inverse = pow(period, -1, p)
    cycle = sum(1 << (r * inverse % p) for r in allowed)
    repetitions = 1 + (BLOCKS + p - 1) // p
    repeated = cycle * (((1 << (p * repetitions)) - 1) // ((1 << p) - 1))
    mask = (1 << BLOCKS) - 1
    return [(repeated >> (s * inverse % p)) & mask for s in range(p)]


def minima(constraints, lower_bounds):
    """Combine selective primes first, then check every remaining lift."""
    if any(not allowed for allowed in constraints.values()):
        return [None] * len(lower_bounds)
    period, classes = 1, [0]
    rest = []
    for p in sorted(constraints, key=lambda p: len(constraints[p]) / p):
        allowed = constraints[p]
        if len(classes) * len(allowed) > 100_000:
            rest.append((p, allowed))
            continue
        inverse = pow(period, -1, p)
        classes = [s + period * ((r - s) * inverse % p)
                   for s in classes for r in allowed]
        period *= p

    checks = [(p, block_masks(period, p, allowed)) for p, allowed in rest]

    def first(low):
        # One representative of each class in [low,low+period), followed
        # by BLOCKS-1 more lifts, covers a full consecutive search band.
        while True:
            best = low + period * BLOCKS
            for s in classes:
                start = low + (s - low) % period
                if start >= best:
                    continue
                valid = (1 << BLOCKS) - 1
                for p, table in checks:
                    valid &= table[start % p]
                    if not valid:
                        break
                if valid:
                    index = (valid & -valid).bit_length() - 1
                    best = min(best, start + index * period)
            if best < low + period * BLOCKS:
                return best
            low = best

    return [first(low) for low in lower_bounds]


def regular(shape):
    small_starts(shape)
    limits = [1, SPAN + 1] if len(shape) == 35 else [1]
    for k, tests in circular_tests(shape).items():
        mandatory = prod(p for p, choices in tests.items() if choices == {0})
        gaps = minima(tests, limits)
        for gap in gaps:
            assert gap % mandatory == 0
            check_union({z + j * gap for z in shape for j in range(k)})
        print(len(shape), k, "mandatory", mandatory, "minima", *gaps)


def paired(left, right, signs):
    small_starts(right)
    tests = pair_tests(left, right)
    for direction in (1, -1):
        signed = {p: {direction * d % p for d in allowed}
                  for p, allowed in tests.items()}
        distances = minima(signed, [1, SPAN + 1])
        gaps = [direction * d if d is not None else None for d in distances]
        for gap in gaps:
            if gap is not None:
                check_union(left | {gap + z for z in right})
        print("axes", signs, "direction", direction, "minima", *gaps)

    # Every frame collision and every mark collision occurs at a difference.
    frames = Counter(a - b for a in FRAME for b in FRAME)
    marks = Counter(a - b for a in left for b in right)
    assert len(frames) == 25 ** 2
    for gap, count in sorted(frames.items()):
        if not all(gap % p in allowed for p, allowed in tests.items()):
            continue
        shifted = {gap + z for z in right}
        check_union(left | shifted)
        common = FRAME & {gap + z for z in FRAME}
        assert len(common) == count and len(left & shifted) == marks[gap]
        conflicts = (left ^ shifted) & common
        print("axes", signs, "gap", gap, "frame", count,
              "shared", marks[gap], "blank conflicts", len(conflicts))


def admissible(sites):
    assert len(sites) <= LIMIT
    return all(len({z % p for z in sites}) < p for p in PRIMES if p <= len(sites))


def clusters(original):
    """Build ordered placements by appending the next center on the right."""
    shapes = {sign: {sign * z for z in original} for sign in (1, -1)}
    gaps = {}
    for a, b in product(shapes, repeat=2):
        tests = pair_tests(shapes[a], shapes[b])
        # For equal centers order the signs to avoid counting the pair twice.
        allowed = {d for d in range(0 if a < b else 1, SPAN + 1)
                   if all(d % p in choices for p, choices in tests.items())}
        for d in allowed:
            check_union(shapes[a] | {d + z for z in shapes[b]})
        gaps[a, b] = allowed
        print("pair", a, b, "count", len(allowed), "gaps", sorted(allowed))

    counts = Counter()
    fixed = Counter()
    pending = [((0, a),) for a in shapes]
    while pending:
        placements = pending.pop()
        counts[len(placements)] += 1
        if all(sign == 1 for _, sign in placements):
            fixed[len(placements)] += 1
        if len(placements) >= 3:
            print("joint", placements)
        last, a = placements[-1]
        for b in shapes:
            for jump in gaps[a, b]:
                position = last + jump
                if any(position - x not in gaps[s, b] for x, s in placements):
                    continue
                extended = (*placements, (position, b))
                sites = {x + z for x, s in extended for z in shapes[s]}
                if admissible(sites):
                    pending.append(extended)
    print("by size, fixed", sorted(fixed.items()), "both", sorted(counts.items()))


def subset_table(n):
    """Bits enumerate actual side subsets of selected sizes in order."""
    selections = []
    levels = {}
    for k in (2, 3, 4, 5, 19, 20, 21):
        start = len(selections)
        selections.extend(combinations(range(n), k))
        levels[k] = (start, len(selections))
    used = [bytearray((len(selections) + 7) // 8) for _ in range(n)]
    for bit, chosen in enumerate(selections):
        for i in chosen:
            used[i][bit // 8] |= 1 << (bit % 8)
    full = (1 << len(selections)) - 1
    absent = [full ^ int.from_bytes(bits, "little") for bits in used]
    return selections, levels, full, absent


def collision_options(centers, left, right, full, absent):
    """Test each subset's occupied residues directly, in parallel across bits."""
    sites = centers | set(left) | set(right)
    possible = full
    for p in PRIMES:
        if p > len(sites):
            break
        if len({z % p for z in sites}) < p:
            continue
        # For each residue track which selections leave it empty.
        empty = [full] * p
        for z in centers:
            empty[z % p] = 0
        for a, b, removed in zip(left, right, absent, strict=True):
            empty[a % p] &= removed
            empty[b % p] &= removed
        passes = 0
        for mask in empty:
            passes |= mask
        possible &= passes
        if not possible:
            break
    return possible


def frame_guarantees(pixels, line):
    side = sorted((r, x) for r, x in pixels if x)
    forms = [[a * r * STEP + b * x for r, x in side]
             for a, b in product((1, -1), repeat=2)]
    selections, levels, full, absent = subset_table(len(side))
    fixed = any_axes = 0
    for d in sorted({x - y for x in FRAME for y in FRAME if x >= y}):
        centers = line | {d + z for z in line}
        if not admissible(centers):
            continue
        for i, left in enumerate(forms):
            for j, form in enumerate(forms):
                if not d and i == j:
                    continue
                right = [d + z for z in form]
                bad = collision_options(centers, left, right, full, absent)
                any_axes |= bad
                if i == j == 0:
                    fixed |= bad

    # Failure is downward closed. Adjacent complete levels certify each
    # extremum even though the middle levels are not tabulated.
    for title, failures in (("fixed", fixed), ("any", any_axes)):
        for label, mask, choose, neighbor in (
            ("sufficient", full ^ failures, min, -1),
            ("insufficient", failures, max, 1),
        ):
            by_size = {k: (mask >> lo) & ((1 << (hi - lo)) - 1)
                       for k, (lo, hi) in levels.items()}
            size = choose(k for k, bits in by_size.items() if bits)
            assert by_size[size + neighbor] == 0
            bits = by_size[size]
            first = levels[size][0] + (bits & -bits).bit_length() - 1
            witness = [(side[i][0] + 7, side[i][1]) for i in selections[first]]
            print(title, label, size, "count", bits.bit_count(), "example", witness)


def main():
    pixels = {(row, x) for row, x in product(range(-6, 7), repeat=2)
              if prime(CENTER + row * STEP + x)}
    original = {row * STEP + x for row, x in pixels}
    line = {row * STEP for row in range(-6, 7)}
    triplets = {row * STEP + 4 for row in (-5, -4, -3, 0, 1, 2)}
    assert len(original) == 35 and line | triplets <= original
    print("positive prime labels", sorted(CENTER + z for z in original))
    for shape in (line, line | triplets, original):
        regular(shape)
    for rows, columns in product((1, -1), repeat=2):
        other = {rows * r * STEP + columns * x for r, x in pixels}
        paired(original, other, (rows, columns))
    clusters(original)
    frame_guarantees(pixels, line)


if __name__ == "__main__":
    main()
