"""Two independent coded checks supplement the first five direct GFN rows."""

from itertools import product
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

import gfn_stream as stream
from gfn_checks import SPAN
from gfn_coded_rows import accumulate_rows, transition_controls
from gfn_joint_rows import MIXED, TOTAL, joint, maximum_correction, rhs_cost


# Row exponents k and the extra shift log2(weight) for each code.
U = ((0, 0), (2, 1), (4, 0))
V = ((1, 0), (2, 0), (3, 0))
INDICES = (*range(5), *(k for k, _ in U), *(k for k, _ in V))


def weighted(code, values):
    return sum(values[k] << extra for k, extra in code)


def cyclic():
    tested = wrong = 0
    for m, positions in product((3, 4, 5, 7, 8), ((0, 1, 2, 3, 4), (1, 2, 4, 7, 10))):
        powers = [[pow(2, t*k, m) for t in positions] for k in (*range(5), 2372, 2842, 2444)]
        for errors in product(range(m), repeat=5):
            rows = [sum(x*y for x, y in zip(errors, row)) % m for row in powers]
            tested += 1
            if any(rows[5:]):
                wrong += 1
                fails = sum(bool(x) for x in rows[:5])
                fails += sum(weighted(code, rows) % m != 0 for code in (U, V))
                assert fails >= max(2, 6-sum(x != 0 for x in errors))
    # Two errors at distances 0,1 evade three lost checks at every odd spacing.
    rows = [(1-pow(2, k, 3)) % 3 for k in range(5)]
    assert rows + [weighted(code, rows) % 3 for code in (U, V)] == [0, 2, 0, 2, 0, 0, 1]
    # A common corrupted J2 could spoof both checks of the single-code design.
    distances = (0, 1, 2, 15, 23)
    errors = (10, 20, 58, 41, 48)
    rows = [sum(x*pow(2, t*k, 59) for t, x in zip(distances, errors)) % 59
            for k in (0, 1, 2, 3, 4, 5, 2372)]
    assert rows == [0, 0, 1, 0, 0, 0, 56]
    assert (rows[2] + 37*(4-pow(2, 2372, 59))) % 59 == 0
    print("Cyclic patterns, wrong for at least one even spacing", tested, wrong)


def grouped(code, seed, end, values, first, n, block, corrections, p):
    x, y, z = (values[k] for k, _ in code)
    if code == U:
        left = pow(pow(z*z*y, 2, p)*end, 4, p)*x % p
        packed = x*y*y*z % p
    else:
        left = pow(pow(z*z*y, 2, p)*x*end, 2, p)*end % p
        packed = x*y*z % p
    shifts = [first+k*n+extra for k, extra in code]
    inserts = sorted([(block, packed)]+[(shift, seed) for shift in shifts])
    h = weighted(code, corrections)
    top = max(inserts[-1][0], h.bit_length()-1)
    value = 3 % p if (h >> top) else None
    products = 0
    for j in range(top, -1, -1):
        if j < top:
            value = value*value*(3 if (h >> j) & 1 else 1) % p
        while inserts and inserts[-1][0] == j:
            _, base = inserts.pop()
            products += value is not None
            value = base if value is None else value*base % p
    s, m = rhs_cost(block, 0, max(shifts), h, False)
    assert not inserts and (top, products) == (s, m+2)
    return left, value


def check_products():
    rng = Random(20261221)
    checked = 0
    for code, (b, n), p in product((U, V), ((6, 1), (20, 4), (2842, 368), (2444, 429)),
                                    (8, 25, 77, 1_000_000_007)):
        for first in sorted({1, b-1, b, (SPAN-1) % b + 1}):
            maxima = [maximum_correction(b, k, first, n) for k in range(5)]
            for corr in ([0]*5, maxima, [rng.randrange(x+1) for x in maxima]):
                seed, end, *values = [rng.randrange(p) for _ in range(7)]
                left = right = 1
                for k, extra in code:
                    lhs = end*pow(values[k], 1 << k, p)
                    rhs = pow(values[k], 1 << b, p)*pow(seed, 1 << (first+k*n), p)
                    rhs = rhs*pow(3, corr[k], p) % p
                    left = left*pow(lhs, 1 << extra, p) % p
                    right = right*pow(rhs, 1 << extra, p) % p
                assert grouped(code, seed, end, values, first, n, b, corr, p) == (left, right)
                checked += 1
    print("Grouped integer checks", checked)


def checked(samples, seed, span, odd, damaged=None, change_word=False):
    assert span.block >= 6 and span.block % 2 == 0 and span.interiors > 0
    end, states, corrections = accumulate_rows(samples, span, odd, INDICES)
    if damaged is not None:
        if change_word:
            corrections[damaged] ^= 1
        else:
            for state, p in zip(states, stream.MODULI, strict=True):
                state[damaged] = 3*state[damaged] % p
    masks = []
    for i, p in enumerate(stream.MODULI):
        row = states[i]
        mask = 0
        for k in range(5):
            shift = span.first+k*span.interiors
            rhs = joint(row[k], seed[i], k, shift, span.block, corrections[k], p, True)
            mask |= int(rhs != end[i]) << k
        for bit, start, code in ((5,5,U), (6,8,V)):
            values = {k:row[j] for j,(k,_) in enumerate(code,start)}
            words = {k:corrections[j] for j,(k,_) in enumerate(code,start)}
            left, right = grouped(code, seed[i], end[i], values, span.first, span.interiors,
                                  span.block, words, p)
            mask |= int(left != right) << bit
        masks.append(mask)
    return end, tuple(masks)


def replay(step, odd):
    data = odd.to_bytes((MIXED+8)//8, "big")
    offset = 8*len(data)-MIXED
    state = (3,3)
    for i,start in enumerate(range(0,TOTAL,SPAN),1):
        seed = state
        block = 2842 if start < MIXED else 2444
        span = stream.Interval(start,min(SPAN,TOTAL-start),block,5)
        samples = stream.records(step,data,offset,seed,span)
        state,masks = checked(samples,seed,span,odd)
        assert masks == (0,0) and state == stream.independent(seed,odd,start,span.size)
        if i in stream.BOUNDARIES:
            assert (seed,state) == stream.BOUNDARIES[i]
            for slot,bit in ((2,2),(6,5),(9,6)):
                assert INDICES[slot] == 2
                for change_word in (False,True):
                    records = stream.records(step,data,offset,seed,span)
                    result = checked(records,seed,span,odd,slot,change_word)
                    assert result == (state,(1 << bit,1 << bit))
            transition_controls(checked,step,data,offset,seed,span,odd,state)
        if start < MIXED < start+span.size:
            edge, mixed = divmod(MIXED-start-span.first,block)
            print("Crossing interval, transition, mixed and plain bits",i,edge+2,mixed,block-mixed)
    assert i == 318 and (span.first,span.interiors) == (2389,324)
    print("Terminal residues",state)


def interval(size, b, mixed):
    n, rem = divmod(size-1, b)
    first = rem+1
    assert n >= 1 and b >= 6 and b % 2 == 0
    bounds = [maximum_correction(b, k, first, n) if mixed else 0 for k in range(5)]
    squares = 22*(n-1)+8
    products = 11*(n-1)+11+1  # left sides, packed terms, one spare per span
    for k, correction in enumerate(bounds):
        s, m = rhs_cost(b, k, first+k*n, correction, True)
        squares += s
        products += m
    for code in (U, V):
        last = max(first+k*n+extra for k, extra in code)
        s, m = rhs_cost(b, 0, last, weighted(code, bounds), False)
        squares += s
        products += m+2  # three seed insertions instead of one
    return squares, products, n+2, 8


def price(mixed, plain):
    full, tail = divmod(TOTAL, SPAN)
    mixed_count = (MIXED+SPAN-1)//SPAN
    charges = (interval(SPAN, mixed, True), interval(SPAN, plain, False), interval(tail, plain, False))
    counts = [mixed_count*a + (full-mixed_count)*b + c for a, b, c in zip(*charges)]
    nanos = (6_885_231, 11_020_750, 917_122, 803_926)
    seconds = 10*(full+1) + sum(n*t for n, t in zip(counts, nanos, strict=True))/1e9
    print("Spacing, squares, products, widenings, comparisons, seconds", mixed, plain, *counts, seconds)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run controls with assertions enabled")
    cyclic()
    check_products()
    with TemporaryDirectory() as folder:
        replay(stream.build(Path(folder)),stream.verified_odd(stream.D,stream.L))
    for pair in ((2372, 2372), (2606, 2606), (2842, 2444)):
        price(*pair)
