"""Lift complete paired Prime Grid parity tables to long binary paths."""
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_parallel_sqjointgold import core_marks, viewer_lines
from grid_parallel_sqjointgoldlift import independently_lift, lift

ODD_BLOCK_128 = 0x53fd0a254edbcc325939807c66660bf4


def logarithms(length):
    """All units 1 mod 8 as powers of nine, modulo 8*length."""
    index = {}
    value = 1
    for i in range(length):
        index[value] = i
        value = (9*value) % (8*length)
    assert len(index) == length and value == 1
    return index


def projective_rows(length, last):
    """Return path counts mod 2, packed at address t mod length."""
    assert 2 <= length and length & (length-1) == 0
    index = logarithms(length)
    modulus = 2*length
    period = 8*length
    bits = (1 << length)-1

    def edges(state):
        b, c, d = state
        choices = []
        for w in (1+2*d, 1-2*d):
            inv = pow(w, -1, modulus)
            child = (-c*inv % modulus, (2*inv-1) % modulus, -b*inv % modulus)
            choices.append((child, index[w*w % period]))
        return choices

    def read(states):
        # The running exponent is log_9(a²). Multiply by 1+2B² at the end.
        grouped = {}
        for (b, c, d), row in states.items():
            grouped[b] = grouped.get(b, 0) ^ row
        powers = 0
        third = pow(3, -1, period)
        for b, row in grouped.items():
            shift = index[(1+2*b*b)*third % period]
            powers ^= ((row << shift) & bits) | (row >> (length-shift))
        out = 0
        for value, i in index.items():
            out |= ((powers >> i) & 1) << ((3*value % period)//8)
        return out

    states = {(1, 1, 1): 1}
    cache = {}
    for j in range(last+1):
        if j >= 2*length.bit_length():
            assert len(states) == (length//2)**2
        yield read(states)
        if j == last:
            break
        target = {}
        for state, row in states.items():
            if state not in cache:
                cache[state] = edges(state)
            for child, shift in cache[state]:
                shifted = ((row << shift) & bits) | (row >> (length-shift))
                target[child] = target.get(child, 0) ^ shifted
        states = target


def parity_bits(positions, mask):
    counts = np.bincount(positions & mask, minlength=mask+1)
    return sum(1 << int(i) for i in np.flatnonzero(counts & 1))


def fold(table, mask):
    result = 0
    while table:
        bit = table & -table
        result ^= 1 << ((bit.bit_length()-1) & mask)
        table ^= bit
    return result


def check_lift(source, target, depth, k):
    """Every high submask must have exactly the same low k-entry table."""
    hi = depth & -k
    low = (1 << k)-1
    source = fold(source, 2*k-1)
    block = source & low
    assert (source >> k) & low == block
    expected = 0
    r = hi
    while True:
        expected |= block << r
        if r == 0:
            break
        r = (r-1) & hi
    assert fold(target, hi | (k-1)) == expected


def controls():
    p, q = viewer_lines(23)
    left, right = core_marks(p, 3), core_marks(q, 5)
    rows = list(projective_rows(64, 23))
    checks = 0
    for j, row in enumerate(rows):
        size = 1 << j
        marks = np.flatnonzero(left[:size] & right[:size][::-1])
        assert parity_bits(marks, 63) == row
        for k in [1, 2, 4, 8, 16]:
            if 2*k <= j:
                check_lift(rows[k+j%k], row, j, k)
                checks += 1
    short = fold(rows[16], 31) & 65535
    assert short == 0x6fe6
    print("Viewer rows, actual depth lifts, 16-entry table", len(rows), checks,
          hex(short))
    return short


def target(depth, k, block):
    """Count groups and sizes directly from the short table."""
    assert depth % k == 0 and block.bit_length() <= k
    mask = depth+k-1
    groups = 1 << depth.bit_count()
    marked = groups*block.bit_count()
    assert block.bit_count() % 2
    assert max(i.bit_count() for i in range(depth, mask+1)) == mask.bit_count()
    log2 = arb(2).log()/arb(10).log()
    low = int(((depth+2)*log2).floor().unique_fmpz())+1
    high = int(((depth+3)*log2).floor().unique_fmpz())+1
    assert low > 100_000_000
    print("Depth, larger digits, original groups, refined odd groups, log2 slots per group",
          depth, (low, high), groups, marked, depth-mask.bit_count())
    if fmpz(depth+1).is_prime():
        exponent = depth+1
        assert exponent % 8 == 1
        bits = mask.bit_length()
        address = lift(0, 1, exponent, bits)
        assert address == independently_lift(0, 1, exponent, bits)
        assert address != 0 and (-8*address-3-5) % (8 << bits) != 0
        odd = (block >> (address % k)) & 1
        print("Inherited group, parity before removal, full-order odd groups",
              address & mask, odd, marked+1-2*odd)


def run():
    start = process_time()
    small = controls()
    print("Controls CPU seconds", round(process_time()-start, 3))
    target(335_544_304, 16, small)
    start = process_time()
    rows = list(projective_rows(256, 128))
    checks = 0
    for j in range(2, 129):
        for k in (1, 2, 4, 8, 16, 32, 64):
            if j >= 2*k:
                check_lift(rows[k+j%k], rows[j], j, k)
                checks += 1
    assert fold(rows[16], 31) == small | (small << 16)
    block = rows[128] & ((1 << 128)-1)
    assert rows[128] == block | (block << 128)
    assert block == ODD_BLOCK_128
    print("Larger depth lifts, 128-entry table, CPU seconds", checks, hex(block),
          round(process_time()-start, 3))
    for depth in [335_544_192, 333_447_040]:
        target(depth, 128, block)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    run()
