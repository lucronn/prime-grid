"""Align both ends of the signed branch lists and test their folded moments."""

from collections import Counter
from itertools import product
from math import isqrt

import numpy as np

from prime_norm_reader import cases
from prime_norm_tree import operands
from prime_row_origin import H, K_LOG


def branches(size, a, c, end):
    root = next(x for x in range(1, 4*size, 4) if (x*x-1-24*a) % (8*size) == 0)
    roots = [x for x in range(root, 12*size, 4*size) if x % 3]
    assert len(roots) == 2
    other = next(y for y in range(3, 16*size, 16) if (y*y-9-32*c) % (32*size) == 0)
    for origin, delta, divisor, shift, residue in (
            (roots[0], 12*size, 24, 1, a), (roots[1], 12*size, 24, 1, a),
            (other, 16*size, 32, 9, c)):
        bound = isqrt((end-1)*divisor+shift)
        first = -((bound+origin)//delta)
        last = (bound-origin)//delta
        groups = []
        for j in range(first, last+1):
            raw = ((origin+delta*j)**2-shift)//divisor
            value = (origin*origin-shift)//divisor+size*(origin*j+(delta//2)*j*j)
            assert raw == value and value % size == residue and 0 <= value < end
            groups.append((j, value))
        yield groups


def trim(rows, block):
    if not rows:
        return [], [], []
    start = -(-rows[0][0]//block)*block
    stop = (rows[-1][0]+1)//block*block
    lower = [v for j, v in rows if j < start]
    kept = [v for j, v in rows if start <= j < stop]
    upper = [v for j, v in rows if j >= max(start, stop)]
    assert len(kept) % block == 0
    assert len(kept)+len(lower)+len(upper) == len(rows)
    return lower, kept, upper


def low(left, right, stride, address, length):
    counts = Counter()
    for e in left:
        for f in right:
            slot, rem = divmod(e+f-address, stride)
            if not rem and 0 <= slot < length:
                counts[slot] += 1
    return counts


def panel():
    stats = Counter()
    rows = list(cases())
    rows.extend((31+96*r, 96*stride, length)
                for stride, length in product((128, 256, 512, 1024), (3, 7, 15))
                for r in (0, stride//16))
    for anchor, step, length in rows:
        stride, address = step//96, (anchor-31)//96
        left, right = operands(stride, length)
        limit = (length-1)*stride+address
        for size in (1, 2, 4):
            if stride % size:
                continue
            for a in range(size):
                c = (address-a) % size
                groups = list(branches(size, a, c, length*stride))
                expected_l = [v for v in left if v % size == a]
                expected_r = [v for v in right if v % size == c]
                assert sorted(e for group in groups[:2] for _, e in group) == expected_l
                assert sorted(f for _, f in groups[2]) == expected_r
                expected = low(expected_l, expected_r, stride, address, length)
                for block in (16, 8, 4, 2, 1):
                    cut = [trim(group, block) for group in groups]
                    if all(v > limit for lo, _, hi in cut for v in lo+hi):
                        break
                assert low(cut[0][1]+cut[1][1], cut[2][1], stride, address, length) == expected
                stats["nodes"] += 1
                stats["block", block] += 1
                stats["lower clipped"] += sum(len(lo) for lo, _, hi in cut)
                stats["upper clipped"] += sum(len(hi) for lo, _, hi in cut)
                wrong = [trim(group, 8)[1] for group in groups]
                stats["uncertified errors"] += low(wrong[0]+wrong[1], wrong[2], stride,
                                                    address, length) != expected
    print("signed intervals", dict(stats))
    assert stats["uncertified errors"]


def projection(values, stride, modulus):
    turns, residues = np.divmod(values, stride)
    counts = np.bincount(residues, minlength=stride)
    first = np.bincount(residues, weights=turns, minlength=stride)
    second = np.bincount(residues, weights=turns*(turns-1)//2, minlength=stride)
    return tuple(row.astype(np.int64) % modulus for row in (counts, first, second))


def complete():
    stats = Counter()
    for t, p, odd, coefficient in product(range(1, 6), range(9), (1, 3, 5, 7), (6, 8)):
        modulus, stride = 1 << t, odd << p
        period = stride*2*modulus
        # The choice includes nonzero lower terms, negative j and both signs.
        j = np.arange(-period//2, period//2, dtype=np.int64)
        linear = 5 if coefficient == 6 else 3
        poly = (coefficient*4*j*j+linear*j+9) % period
        assert len(set((poly[:1 << p] % (1 << p)).tolist())) == 1 << p
        full = projection(poly, stride, modulus)
        assert all(not row.any() for row in full)
        half = projection(poly[:period//2], stride, modulus)
        assert not half[0].any() and half[1].any()
        omitted = projection(poly[1:], stride, modulus)
        assert omitted[0].any()
        stats["periods"] += 1
        stats["terms"] += period
        stats["turn residues"] += stride
    print("completed projections", dict(stats))


def physical():
    k = H//2
    exponent = 111070072
    maximum = exponent+127
    assert K_LOG-35 > 128
    room = k-31-(maximum-5)-62
    assert room == 55026133 and room > 3023362
    assert H-maximum-24 == 221122617
    assert H-maximum-24-room == k+64
    # Remove at most one block from either end of each progression.
    assert 12*2//24 == 16*2//32 == 1
    assert 2**31*15 > 16*2**29
    print("log2 allowed odd part, remaining odd lower, gap", room, H-maximum-24, k+64)


if __name__ == "__main__":
    panel()
    complete()
    physical()
