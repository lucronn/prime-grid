"""Full-stride sums, wrong mixed phases, and a second affine congruence."""

from collections import Counter, defaultdict
from itertools import product
from math import isqrt

from prime_cache_edges import actual_points
from prime_norm_blocks import branches
from prime_norm_reader import cases
from prime_norm_tree import moments, operands, reductions
from prime_row_origin import H, K_LOG


def residuals(group, size, residue, dyadic, first):
    """Recover the branch derivative from its signed coordinate at n0."""
    divisor, shift, leading = (24, 1, 6) if first else (32, 9, 8)
    alpha = leading * size
    for n, exponent in group:
        z, n0 = divmod(n, dyadic)
        coord = isqrt(divisor * exponent + shift)
        if n < 0:
            coord = -coord
        beta = coord - 2 * alpha * n
        derivative = beta + 2 * alpha * n0
        base = ((derivative**2 - shift) // divisor - residue) // size
        value = base + dyadic * (derivative * z + alpha * dyadic * z**2)
        assert size * value + residue == exponent
        block, offset = divmod(z, 4)
        mixed = 2 * alpha * dyadic * (4 * block) * offset
        yield value % dyadic, value // dyadic, mixed, n


def left_by_slot(anchor, step, length, size):
    points = actual_points([anchor + i * step for i in range(length)])
    slots = defaultdict(list)
    for i, x, _ in points:
        slots[((x * x - 1) // 24) % size].append(i)
    return {a: moments(slots[a]) for a in range(size)}


def node(stride, address, length, size, a, stats):
    c = (address - a) % size
    shortened = (address - a - c) // size
    short_stride = stride // size
    dyadic = short_stride & -short_stride
    odd = short_stride // dyadic
    inverse = pow(odd, -1, 4)
    lower, upper, right = branches(size, a, c, length * stride)
    targets = defaultdict(list)
    for eta, base, mixed, m in residuals(right, size, c, dyadic, False):
        targets[eta].append((base, mixed, m))
    if shortened < 0:
        stats["negative addresses"] += 1
    exact, deleted = [], []
    lifted = Counter()
    for group in (lower, upper):
        for xi, base, mixed, n in residuals(group, size, a, dyadic, True):
            bias, eta = divmod(shortened - xi, dyadic)
            for other, cross, m in targets.get(eta, ()):
                value = base + other - bias
                wrong = value - mixed - cross
                assert (value - wrong) % 4 == 0
                slot, remainder = divmod(value, odd)
                stats["dyadic pairs"] += 1
                stats["changed selections"] += (remainder == 0) != (wrong % odd == 0)
                if not remainder:
                    assert 0 <= slot < 2 * length
                    assert value * inverse % 4 == slot % 4
                    exact.append(slot)
                if wrong % odd == 0:
                    deleted.append(wrong * inverse % 4)
                if size == 1:
                    candidate = (value * pow(odd, -1, dyadic)) % dyadic
                    for i in range(candidate, length, dyadic):
                        lifted[xi] += 1
                        assert (value - i * odd) % dyadic == 0
    stats["nodes"] += 1
    stats["moment errors mod four"] += any(
        (x - y) % 4 for x, y in zip(moments(exact), moments(deleted)))
    low = [i for i in exact if i < length]
    if size == 1:
        stats["true points"] += len(low)
        stats["lifted survivors"] += lifted.total()
        stats["mixed or repeated fibers"] += sum(count > 1 for count in lifted.values())
        assert lifted.total() >= len(low)
    return moments(exact), moments(low)


def rows():
    yield from cases()
    for p, odd, length in product(range(2, 6), (5, 11, 29, 101), (3, 7, 15)):
        stride = (1 << p) * odd
        for address in (0, stride // 16):
            yield 31 + 96 * address, 96 * stride, length


def check_rows():
    stats = Counter()
    for index, (anchor, step, length) in enumerate(rows()):
        stride, address = step // 96, (anchor - 31) // 96
        left, right = operands(stride, length)
        for size in (1, 2, 4):
            reference = reductions(stride, address, length, left, right, size, Counter())
            positive = left_by_slot(anchor, step, length, size)
            for a in range(size):
                full, low = node(stride, address, length, size, a, stats)
                assert full == reference[a] and low == positive[a]
                if index < 24:
                    assert full == low
        if index == 23:
            print("guarded", dict(stats))
            stats.clear()
    print("supplementary", dict(stats))
    assert stats["moment errors mod four"] and stats["negative addresses"]


def check_line(pairs, modulus):
    """The determinant is a multiple of modulus, and at most twice the box area."""
    (x, y), (u, v), *tail = pairs
    for a, b in tail:
        determinant = (u - x) * (b - y) - (v - y) * (a - x)
        assert determinant % modulus == 0
        if 2 * 4**2 < modulus:
            assert determinant == 0


def check_lifts():
    stats = Counter()
    offsets = list(product(range(-2, 3), repeat=2))
    for p in range(5, 11):
        modulus = 1 << p
        slopes = range(modulus) if p <= 7 else (0, 1, 2, 3, 7, 15)
        third = pow(3, -1, modulus)
        second = {(3 * m + 8 * m * m) % modulus: m for m in range(modulus)}
        assert len(second) == modulus
        for n in range(modulus):
            m = second[-(n + 2 * n * n) * third % modulus]
            x, y = 1 + 4 * n, 3 + 16 * m
            base, rem = divmod(4 * x**2 + 3 * y**2 - 31, 32 * modulus)
            assert rem == 0
            classes = defaultdict(list)
            for d, e in offsets:
                rhs = (base + x * d + 3 * y * e) * third % modulus
                a, b = x + 4 * modulus * d, y + 16 * modulus * e
                assert (4 * a**2 + 3 * b**2 - 31 - 96 * modulus * rhs) % (32 * modulus**2) == 0
                classes[rhs].append((d, e))
            for group in classes.values():
                if len(group) >= 3:
                    check_line(group, modulus)
                    stats["determinant groups"] += 1
                    stats["strict bound groups"] += 2 * 4**2 < modulus
            for slope in slopes:
                hits = Counter()
                for slot in range(3):
                    for rhs, group in classes.items():
                        hits[(rhs - slot * slope) % modulus] += len(group)
                assert hits.total() == 3 * len(offsets)
                stats["fiber-slope pairs"] += 1
                stats["all anchor lifts"] += modulus
                stats["triples"] += hits.total()
                stats["occupied lifts"] += len(hits)
                stats["non-unique lifts"] += sum(count > 1 for count in hits.values())
    print("affine lifts including unused x classes", dict(stats))
    assert stats["strict bound groups"]


def physical():
    p = 111_070_071 - 4
    k = H // 2
    assert K_LOG - 35 >= p
    assert (21 << 21) + 32 < 1 << 26
    excess = 3 * p - H
    assert excess == 1_017_361
    bad = 24 - excess
    assert 6 * 1.176 * (2**21 - 1) / .803 < 2**25
    print("log2 exceptional fraction, six reads, fibers", bad, bad + 25, p)
    print("log2 interior lifted lower, box upper", 2 * (k - p - 9) + 19, 2 * (k - p) + 21)


if __name__ == "__main__":
    check_rows()
    check_lifts()
    physical()
