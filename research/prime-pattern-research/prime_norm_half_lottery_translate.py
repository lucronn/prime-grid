"""Check translated inverse words, endpoint cancellations and rank bounds."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import reduce
from itertools import combinations, product
from operator import xor

from prime_norm_half_jump import positive, rank
from prime_norm_half_lottery_pull import encode, first, inverse_table, second
from theta_decode import Field


def physical():
    s = 166_096_400
    g = 2*s-17
    low = 111_059_515-4
    fine = 2*111_019_983
    assert Fraction(3, 2)+8*Fraction(33, 64)**2+Fraction(1, 1000) < Fraction("3.629")
    assert (Fraction("3.629")-Fraction(".749"))*2**17 < 393_217
    assert 8*Fraction(31, 64)**2 > 1
    assert s+4 > s and g-s-2 == s-19
    # Pair of channels, then choices of difference or sum, then t and v lifts.
    collisions = 2*27+(s-low+4)+13+19
    assert collisions < 55_037_000
    fine_count = 2*s-6-fine
    assert fine_count == 110_152_828
    for bits in (s, 221_461_922, 221_461_924, 221_461_926, fine):
        assert g <= 2*bits+3 and bits <= fine
        if bits != s:
            p = bits//2
            assert 110_730_947 <= p <= 111_019_983
            error = p-Fraction(p, 128)+100
            assert error < 2*s-6-bits-88
        assert collisions < fine_count-90
        if bits < fine:
            print("strip, residual, covered class bits, rank exponent above",
                  bits, g-bits, fine-bits, fine-bits-27)


def tags():
    field = Field(3)
    return [sum(value << (3*index) for index, value in enumerate(encode(field, [i], 3)))
            for i in range(4)]


def valuation(value):
    assert value
    return (value & -value).bit_length()-1


def collision_check(events, n, size, divisor, step, stats):
    """Check the fixed sum/difference reduction against actual endpoint pairs."""
    seen = defaultdict(set)
    for (e, j), items in events.items():
        for left, right in combinations(sorted(items), 2):
            i, branch, side, v = left
            other, other_branch, other_side, w = right
            t = -n//2+e+side*n
            u = (other_side-side)*n
            x, xx = 12*v+6*branch-1, 12*w+6*other_branch-1
            delta = first(w, other_branch)-first(v, branch)
            assert (delta+second(t+u)-second(t)-(other-i)*step) % size == 0
            stats["colliding pairs"] += 1
            if not delta:
                assert branch == other_branch and v == w
                stats["zero toy differences"] += 1
                continue
            c = valuation(delta)
            if branch == other_branch:
                offset = w-v
                slope = 12*offset
            else:
                offset = x+xx
                slope = -offset
            assert valuation(slope) == c+2
            if (16*u) % (1 << (c+3)) or size <= 1 << (c+2):
                stats["outside affine conditions"] += 1
                continue
            scale = 1 << (c+2)
            modulus = size//scale
            linear = -16*u//scale*pow(slope//scale, -1, modulus)
            assert linear % 2 == 0
            key = (left[:3], right[:3], offset)
            seen[key].add(((v-linear*t) % modulus, t % min(divisor, modulus)))
            assert len(seen[key]) == 1
            assert 0 <= j < size//divisor
            stats["affine checks"] += 1


def strips(n, size, divisor, targets, codes, band, stats):
    """Build the initial tape and its endpoint differences from signed integers."""
    length = size//divisor
    base = -n//2
    tape, raw = [0]*length, [0]*length
    changes = [[0]*length for _ in range(band)]
    lower = [[0]*length for _ in range(band)]
    events = defaultdict(list)
    inverse = [pow(16*t+3, -1, length) for t in range(base, base+n+band)]
    for branch, v in product((0, 1), range(base, base+n)):
        a = first(v, branch)
        for t in range(base, base+n+band):
            total = a+second(t)
            for i, target in enumerate(targets):
                delta = total-target
                if delta % divisor:
                    continue
                q = delta//divisor % length
                j = -q*inverse[t-base] % length
                if t < base+n:
                    tape[j] ^= codes[i]
                    raw[q] ^= codes[i]
                side, e = divmod(t-base, n)
                if e < band:
                    events[e, j].append((i, branch, side, v))
                    changes[e][j] ^= codes[i]
                    if not side:
                        lower[e][j] ^= codes[i]
    stats["unscaled errors"] += sum(a != b for a, b in zip(tape, raw))
    stats["one endpoint errors"] += sum(a != b for a, b in zip(lower, changes))
    collision_check(events, n, size, divisor, targets[1]-targets[0], stats)
    counts = Counter(e for e, j in events for _ in events[e, j])
    assert max(counts.values(), default=0) <= 4*len(targets)
    pairs = sum(len(records)*(len(records)-1) for records in events.values())
    odd = sum(value & 1 for row in changes for value in row)
    assert sum(counts.values())-pairs <= odd
    stats["events"] += sum(counts.values())
    stats["odd differences"] += odd
    stats["word differences"] += sum(bool(value) for row in changes for value in row)
    rows = [tape]
    for change in changes:
        rows.append([a ^ b for a, b in zip(rows[-1], change)])
    return rows


def check_rows(n, size, divisor, targets, codes, inverse, rows, stats):
    """Index actual inverse values in translated disjoint intervals."""
    base = -n//2
    length = size//divisor
    tau = [(inverse[(target-first(v, branch)) % size], code)
           for target, code in zip(targets, codes)
           for v in range(base, base+n) for branch in (0, 1)]
    for e, row in enumerate(rows):
        direct = [0]*length
        for t, code in tau:
            j, remainder = divmod((t-base-e) % size, divisor)
            if remainder < n:
                direct[j] ^= code
        assert direct == row
        stats["inverse coefficients"] += length
        stats["nonzero words"] += sum(bool(value) for value in row)
        stats["odd coefficients"] += sum(value & 1 for value in row)
        stats["changed targets"] += row[0] != rows[0][0]
        if n == 16:
            for j in range(length):
                start = base+e+divisor*j
                counts = Counter((first(v, branch)+second(t)) % size
                                 for v in range(base, base+n)
                                 for t in range(start, start+n) for branch in (0, 1))
                word = reduce(xor, (code for target, code in zip(targets, codes)
                                    if counts[target % size] % 2), 0)
                assert word == row[j]
                stats["direct coefficients"] += 1
    parity = [sum((value & 1) << j for j, value in enumerate(row)) for row in rows]
    changes = [a ^ b for a, b in zip(parity, parity[1:])]
    dimension = rank(changes)
    union = reduce(int.__or__, changes, 0)
    assert union.bit_count() <= 4*len(targets)*dimension
    assert dimension <= rank(parity) <= dimension+1
    stats["rank panels"] += 1
    stats["total difference rank"] += dimension
    stats["total parity rank"] += rank(parity)


def grids():
    codes = tags()
    stats = Counter()
    for n in (16, 32, 64, 128):
        for size in (n*n//2, 2*n*n, 4*n*n):
            inverse = inverse_table(size)
            for stride, adjustment in product((n//4, n, 3*n), (-3, 0, 5)):
                targets = [3*n*n//4+adjustment+i*stride for i in range(4)]
                previous = None
                for divisor in (n, 4*n, 16*n):
                    if size % divisor:
                        continue
                    rows = strips(n, size, divisor, targets, codes, n//8, stats)
                    check_rows(n, size, divisor, targets, codes, inverse, rows, stats)
                    if previous:
                        for fine, coarse in zip(previous, rows):
                            assert fine[::4] == coarse
                            stats["decimations"] += 1
                            stats["wrong step"] += fine[::2][:len(coarse)] != coarse
                    previous = rows
    print("translated panels", dict(stats))
    for test in ("unscaled errors", "one endpoint errors", "wrong step",
                 "affine checks", "changed targets"):
        assert stats[test] > 0


def protected():
    stats = Counter()
    for n in (64, 128):
        size = 2*n*n
        start = 3*n*n//4
        origins = [e for e in range(start, start+100) if (96*(e+size)+31) % 25 == 5]
        assert len(origins) == 4
        counts = positive(96*(start+175)+31)
        inverse = inverse_table(size)
        for origin in origins:
            for i in range(4):
                target = origin+i*25
                assert (96*(target+size)+31) % 25 == 5
                for e in range(n//64+1):
                    solutions = sum((inverse[(target-first(v, branch)) % size]+n//2-e) % size < n
                                    for branch in (0, 1) for v in range(-n//2, n//2))
                    assert solutions == counts[96*target+31]
                    stats["guarded counts"] += 1
                    stats["representations"] += solutions
    print("protected", dict(stats))


def orbits():
    stats = Counter()
    for r in range(4, 11):
        size = 1 << r
        units = range(1, size, 16)
        derivatives = range(3, size, 16)
        classes = {frozenset(a*j % size for a in units) for j in range(size)}
        assert len(classes) == 8*r-16
        collapsed = Counter()
        for q in range(size):
            positions = {-q*pow(y, -1, size) % size for y in derivatives}
            assert frozenset(positions) in classes
            collapsed[min(positions)] += 1
        assert len(collapsed) == len(classes)
        for h in range(r+1):
            modulus = 1 << h
            for j in range(modulus):
                values = {-y*j % modulus for y in derivatives}
                assert (len(values) == 1) == (16*j % modulus == 0)
                if len(values) == 1:
                    assert sum(count for index, count in collapsed.items()
                               if index % modulus == j) == size//modulus
                stats["coarse classes"] += 1
        stats["formal positions"] += size
        stats["collapsed positions"] += len(collapsed)
    print("coarse classes", dict(stats))


if __name__ == "__main__":
    physical()
    grids()
    protected()
    orbits()
