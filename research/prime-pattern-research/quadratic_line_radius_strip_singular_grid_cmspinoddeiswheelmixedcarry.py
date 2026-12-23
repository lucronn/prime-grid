"""Even sectors from odd data and a genuine two-input carry at one height."""

from collections import Counter, defaultdict
from functools import reduce
from math import isqrt
from operator import xor

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmixedtower import (
    MAX_ENERGY, MASK, frobenius, unit_product, units,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelthirdcheck import squares, inverse
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregular import rectangle
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear import line, universal


def fold(vector, half):
    out = [0]*(half//2)
    for c in units(half):
        out[c] = vector[c] ^ vector[half-c]
    return out


def lifted_square(vector, m):
    out = [0]*(m//2)
    for c in units(m//2):
        k = c*c % m
        out[min(k, m-k)] = frobenius(vector[c], 2)
    return out


def inverse_tower(odd, m, stats):
    if m == 4:
        result = [0, inverse(odd[1]) & MASK]
    else:
        lower = inverse_tower(fold(odd, m//2), m//2, stats)
        result = unit_product(odd, lifted_square(lower, m), m)
    identity = unit_product(odd, result, m)
    assert identity[1] == 1 and sum(identity) == 1
    stats["inverse classes"] += m//4
    return result


def all_sectors():
    m = 128
    stats = Counter()
    unary = [0]*(m//2)
    for c in units(m):
        unary[c] = squares(1, m, c, 1) & MASK
    odd = unit_product(unary, [frobenius(v, 2) for v in unary], m)
    inv = inverse_tower(odd, m, stats)
    current = odd
    for j in range(6):
        exponent = 2 << (2*j)
        raw = [0]*(m//2)
        for a in range(1, isqrt(MAX_ENERGY//exponent+1)+1, 2):
            remaining = MAX_ENERGY-exponent*(a*a-1)
            for b in range(1, isqrt(remaining+1)+1, 2):
                c = a*b % m
                raw[min(c, m-c)] ^= 1 << (b*b-1+exponent*(a*a-1))
        assert raw == current
        stats["sector bits"] += m//4*(MAX_ENERGY+1)
        if m == 4:
            break
        m //= 2
        odd, inv, current = (fold(v, m) for v in (odd, inv, current))
        ratio = unit_product(odd, [frobenius(v, 2) for v in inv], m)
        current = unit_product(ratio, [frobenius(v, 4) for v in current], m)
    print("Inverse descent", dict(stats))


def starts(h, size, d):
    lo, hi = rectangle(2*h//size, 1, 1)
    stride = (hi-lo)*size//8
    for edge in (lo, -hi):
        first = edge*size//4
        for t in range(first+1, first+stride, 4):
            norm = h*h-2*t*t
            if norm % (2*d) == d-1 and norm % 3 == 1:
                yield t, t+stride


def split(terms, scale, base):
    groups = defaultdict(list)
    for a, b in terms:
        high, low = divmod(scale*a*b, base)
        groups[low].append(high)
    return groups


def contract(terms, h, base, residues, stats):
    # Each energy pair is used only once for all requested residues on this row.
    result = defaultdict(set)
    support = defaultdict(set)
    for energy in range(1, 2*h//3+1, 2):
        left = terms.get(2*h-3*energy, ())
        right = terms.get(energy, ())
        if not left or not right:
            continue
        stats["input terms"] += len(left)+len(right)
        stats["raw pairs"] += len(left)*len(right)
        first = split(left, 1, base)
        second = split(right, 3, base)
        for r in residues:
            for x, xs in first.items():
                ys = second.get((r-x) % base)
                if not ys:
                    continue
                carry = int(x > r)
                support[r].add(x)
                stats["energy joins"] += 1
                for a in xs:
                    for b in ys:
                        result[r].symmetric_difference_update({(x, carry, a+b)})
                        stats["matched pairs"] += 1
    stats["low indices"] += sum(map(len, support.values()))
    stats["peak low indices"] = max(stats["peak low indices"], max(map(len, support.values()), default=0))
    stats["states"] += sum(map(len, result.values()))
    return result


def single_height(d):
    size = 12*d
    terms = universal(2*size)
    stats = Counter()
    for h in range(1, size, 2):
        if h % 8 not in (1, 7):
            continue
        blocks = list(starts(h, size, d))
        if not blocks:
            continue
        stats["heights"] += 1
        stride = blocks[0][1]-blocks[0][0]
        base = stride & -stride
        residues = {t % base for t, _ in blocks}
        states = contract(terms, h, base, residues, stats)
        row = line(terms, h, stats, False)
        for block in blocks:
            for part in (block, block[:1], block[1:]):
                targets = {t//base for t in part}
                r = part[0] % base
                values = states[r]
                direct = reduce(xor, (row[t] & 1 for t in part), 0)
                actual = sum(high+carry in targets for _, carry, high in values) % 2
                assert actual == direct
                omitted = sum(high in targets for _, _, high in values) % 2
                zeros = sum(high+carry == 0 for _, carry, high in values)*len(part) % 2
                stats["no carry"] += omitted != direct
                stats["ignored high"] += (len(values) % 2) != direct
                stats["zero high"] += zeros != direct
                stats["nonzero"] += direct
                stats["nodes"] += 1
    assert all(stats[key] for key in ("no carry", "ignored high", "zero high"))
    print("D", d, dict(stats))


if __name__ == "__main__":
    all_sectors()
    for d in (16, 32, 64):
        single_height(d)
