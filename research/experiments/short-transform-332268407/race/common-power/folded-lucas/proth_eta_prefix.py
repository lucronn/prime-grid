"""Exact short quotient and integer log bins on dyadic inverse edges."""

from collections import Counter
from time import process_time

from proth_eta_erasure import COUNT, EXPONENT, trial_support, selected, verified_tile
from proth_eta_poles import coefficient_records


def quotient(left, right, s, width, step, bits=26):
    """Return the rounded h or an overflow marker of at least 3T. Step 3 assumes ab=2 mod 3."""
    if s > bits+1:
        return 3 << bits
    shift = 2*(width-1)-s
    rounded = ((left*right-1) >> shift)+1
    return rounded+(2-rounded) % step


def log_fraction(x, depth, precision):
    """Return depth fractional binary log bits using normalized fixed-point squaring."""
    state = x << (precision+1-x.bit_length())
    result = 0
    for _ in range(depth):
        square = state*state
        bit = square >> (2*precision+1)
        state = square >> (precision+bit)
        result = 2*result+bit
    return result


def sum_index(left, right, s, bits=26):
    return ((s << (bits+1))+log_fraction(left, bits+1, bits+5)
            +log_fraction(right, bits+1, bits+5))


def label_bins(t, bits=26):
    """At most three consecutive integer sum indices for this label."""
    h = 2+3*t
    precision = bits+5
    code = ((h.bit_length()-1) << precision)+log_fraction(h, precision, precision)
    return range((code-40+15)//16, (code+2)//16+1)


def prize_prefixes(a, h):
    """Get 31 leading bits of b=(1+Wh)/a without constructing b or W."""
    assert a.bit_length() == 31 and 0 < h < a
    assert (1+h*pow(2, EXPONENT, a)) % a == 0
    delta = -((a-1)//h).bit_length()
    assert 30-delta < EXPONENT
    right = (h << (30-delta))//a
    assert right.bit_length() == 31
    return a, right, 30+delta


def archived():
    mask = trial_support()
    rows = set(verified_tile(mask))
    rows.update((q, t) for t, q, value in coefficient_records())
    failures = Counter()
    for a, t in rows:
        h = 2+3*t
        left, right, s = prize_prefixes(a, h)
        assert 0 <= s <= 27
        assert quotient(left >> 3, right >> 3, s, 28, 3) == h
        assert quotient(left >> 1, right >> 1, s, 30, 1) == h
        idx = sum_index(left, right, s)
        assert idx in label_bins(t)
        assert idx not in label_bins(t-1) and idx not in label_bins(t+1)
        narrow = quotient(left >> 4, right >> 4, s, 27, 3)
        plain = quotient(left >> 2, right >> 2, s, 29, 1)
        if narrow != h:
            assert narrow == h-3
            failures[27] += 1
            failures["also clean"] += bool(selected(mask, t-1))
        if plain != h:
            assert plain == h-1
            failures[29] += 1
        if a == 1_073_890_991:
            assert (t, narrow, plain) == (62_036_008, h-3, h-1)
    assert (1_073_890_991, 62_036_008) in rows
    assert len(rows) == 8_592 and failures == {27: 585, 29: 27, "also clean": 36}
    print("Archived pairs", len(rows), "narrower failures", dict(failures))


def overhang():
    # Inverse pairs outside the search interval, including unsieved operands.
    checked = split = 0
    last = label_bins(COUNT-1)[-1]
    for a in range(2**30+1, 2**30+4096, 2):
        h = -pow(2, -EXPONENT, a) % a
        if h < 3*COUNT:
            continue
        left, right, s = prize_prefixes(a, h)
        assert quotient(left >> 1, right >> 1, s, 30, 1) >= 3*COUNT
        checked += 1
        if h % 3 == 2:
            assert quotient(left >> 3, right >> 3, s, 28, 3) >= 3*COUNT
            assert sum_index(left, right, s) > last
            split += 1
    print("Prize-width overhang checks, including residue-2 cases", checked, split)

    # For x=3*2^s use a=x-1 and b=W-1-x-x^2. Then ab=1+W(x-55).
    s = (EXPONENT+2)//3
    assert 3*s-EXPONENT == 1 and 2*s+5 < EXPONENT-31
    left, right = 3*(1 << 29)-1, (1 << 31)-1
    assert quotient(left >> 1, right >> 1, s, 30, 1) >= 3*COUNT
    assert quotient(left >> 3, right >> 3, s, 28, 3) >= 3*COUNT
    assert sum_index(left, right, s) > last


def small(m, bits):
    """Check every inverse pair in the operand range before any roughness sieve."""
    w, count = 1 << m, 1 << bits
    prefix = bits+5
    y = 1 << (bits+4)
    table = {}
    for t in range(count):
        bins = label_bins(t, bits)
        assert len(bins) <= 3
        for idx in bins:
            assert idx not in table
            table[idx] = t
    checked = split = inside = 0
    for a in range(y+1, 1 << ((m+bits+3)//2), 2):
        b = pow(a, -1, w)
        if b <= y:
            continue
        left = a >> (a.bit_length()-prefix)
        right = b >> (b.bit_length()-prefix)
        s = a.bit_length()+b.bit_length()-2-m
        h = (a*b-1)//w
        plain = quotient(left >> 1, right >> 1, s, bits+4, 1, bits)
        assert min(h, 3*count) == min(plain, 3*count)
        checked += 1
        if a*b % 3 != 2:
            continue
        candidate = quotient(left >> 3, right >> 3, s, bits+2, 3, bits)
        assert min(h, 3*count) == min(candidate, 3*count)
        expected = h//3 if h < 3*count else None
        assert table.get(sum_index(left, right, s, bits)) == expected
        split += 1
        inside += expected is not None
    print("Depth, label bits, all edges, residue-2, retained", m, bits, checked, split, inside)


if __name__ == "__main__":
    start = process_time()
    assert COUNT == 2**26
    archived()
    overhang()
    small(23, 6)
    small(25, 7)
    print("CPU seconds", round(process_time()-start, 3))
