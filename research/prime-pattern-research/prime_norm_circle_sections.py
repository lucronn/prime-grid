"""Actual binary sections, shared-stride ranks and short anchor-filter controls."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from math import comb
from operator import xor
from time import process_time

from prime_norm_deleted_pairs import WIDTH, tag_power
from prime_norm_half_fiber import euler7
from prime_norm_half_jump import positive, rank
from prime_norm_half_lottery_fold import reciprocal, taps
from prime_norm_one_index import Q, reciprocal_factor
from prime_norm_slope_order import BITS, K, inert_supply
from primitive import multiply


POLY = 0x120400400409
DEGREE = 44
ORDER = Q+1
TAPS = taps(POLY)


def divide_series(numerator, stride):
    """Low coefficients of numerator/F(z^stride), including the constant term."""
    out = numerator.copy()
    for j in range(len(out)):
        for tap in TAPS[1:]:
            if j < tap*stride:
                break
            out[j] ^= out[j-tap*stride]
    return out


def odd_numerator(series, stride, bit, control=None):
    out = series[bit::2]
    for tap in TAPS[1:]:
        carry, parity = divmod(tap*stride, 2)
        shift = carry+parity*(1-bit)
        source = bit ^ parity
        if control == "carry":
            shift = carry
        if control == "branch":
            source = bit
        for j in range(shift, len(out)):
            pos = 2*(j-shift)+source
            if pos < len(series):
                out[j] ^= series[pos]
    return out


def grouped(tape, target, stride, groups, lags):
    """Collect ages by Euler residue, retaining the exact quotient for each branch."""
    result = 0
    for age in range(min(groups, 1+target//stride)):
        index, residue = divmod(target-age*stride, groups)
        branch = tape[residue::groups]
        for t, pos in enumerate(range(index, -1, -stride)):
            if branch[pos]:
                result ^= lags[age+t*groups]
    return result


def toy_sections():
    limit = 5+20*(7+72*8)
    norms = positive(24*limit+7)
    euler = euler7(limit)
    mask, _ = reciprocal(POLY, 74)
    lags = [sum((mask >> (age-j) & 1) << j for j in range(min(age+1, DEGREE)))
            for age in range(74)]
    stats = Counter()
    for delta in range(3, 9):
        gap = 20*delta
        power = gap & -gap
        odd = gap//power
        for width in (9, 45, 73):
            original = divide_series(euler[:5+20*(delta-1)+gap*(width-1)+1], gap)
            for anchor in range(delta):
                top = 5+20*anchor+gap*(width-1)
                labels = [24*(top-age*gap)+7 for age in range(width)]
                expected = reduce(xor, (lags[t] for t, label in enumerate(labels) if norms[label] & 1), 0)
                actual = sum(original[top-j*gap] << j for j in range(min(width, DEGREE)))
                assert actual == expected
                stats["registers"] += 1
                index, residue = divmod(top, power)
                tape = euler[residue:top+1:power]
                assert divide_series(tape, odd) == original[residue:top+1:power]
                assert grouped(tape, index, odd, 1, lags) == expected
                stats["truncated"] += bool(norms[labels[-1]] & 1)
                for r in range(1, 9):
                    assert grouped(tape, index, odd, 2**r, lags) == expected
                    stats["grouped"] += 1
                # A complete two-child check after peeling all even steps.
                parent = divide_series(tape, odd)
                for bit in (0, 1):
                    reference = parent[bit::2]
                    filtered = odd_numerator(tape, odd, bit)
                    assert divide_series(filtered, odd) == reference
                    stats["odd"] += len(reference)
                    for control in ("carry", "branch"):
                        bad = divide_series(odd_numerator(tape, odd, bit, control), odd)
                        stats[control] += sum(x != y for x, y in zip(bad, reference))
    assert stats["carry"] and stats["branch"] and stats["truncated"]
    print("Euler", dict(stats))


def lag_support():
    started = process_time()
    mask, shifts = reciprocal(POLY, ORDER)
    elapsed = process_time()-started
    stop = (1 << WIDTH)-1
    assert mask >> (ORDER-43) == 0
    union = 0
    weights = []
    for j in range(DEGREE):
        live = (mask << j) & stop
        union |= live
        weights.append(live.bit_count())
        if j == 42:
            assert union == stop
    assert weights == [2_096_186]*42+[2_096_185]*2
    print("mask", shifts, mask.bit_count(), sum(weights), sum(weights[:43]),
          union.bit_count(), "packed CPU", round(elapsed, 6))
    for r in (1, 2, 16, 17, 18, 19, 20, 21, 22):
        # F(T)^(M-1) = F(T^M)/F(T), clipped at the oldest input.
        step = 2**r
        cleared = reduce(xor, (mask << (step*t) for t in TAPS if step*t < WIDTH)) & stop
        end = cleared >> (WIDTH-DEGREE)
        weight = cleared.bit_count()
        counts = [weight-(end >> (DEGREE-j)).bit_count() for j in range(DEGREE)]
        if r >= 21:
            assert counts == weights
        print("cleared", r, counts[0], sum(counts), counts[-1])
    return mask.to_bytes((ORDER+7)//8, "little")


def powers_by_bit(groups, length):
    """Bit i of each returned integer gives one coordinate at exponent (i-43)*length."""
    size = groups+43
    inverse, _ = reciprocal(POLY, size)
    terms = [tag_power(((j-43)*length) % ORDER, POLY) for j in range(DEGREE)]
    prefix = (1 << DEGREE)-1
    keep = (1 << size)-1
    planes = []
    for bit in range(length-1, DEGREE):
        low = sum(((word >> bit) & 1) << j for j, word in enumerate(terms))
        numerator = multiply(low, POLY) & prefix
        planes.append(multiply(inverse, numerator) & keep)
    return planes


def zero_positions(depth, missing, planes):
    # Membership in the polynomial span of length t requires coordinates >=t zero.
    groups = 2**depth
    indices = [43-missing+j for j in TAPS if j <= missing]
    high = [reduce(xor, (bits >> i for i in indices)) for bits in planes]
    violations = reduce(int.__or__, high[1:], 0)
    # The last group has only t-1 columns.
    violations |= high[0] & (1 << (groups-1))
    return ((1 << groups)-1) & ~violations


def direct_rank(raw, depth, age, missing):
    # Rebuild a class using lag windows from the scalar reciprocal only.
    columns = []
    for h in range(age, WIDTH, 2**depth):
        start = max(0, h-43)
        window = int.from_bytes(raw[start//8:h//8+1], "little") >> (start % 8)
        window = (window << max(0, 43-h)) & ((1 << DEGREE)-1)
        columns.append(window & ~(1 << (43-missing)))
    return len(columns)-rank(columns)


def physical_ranks(raw):
    assert reciprocal_factor(22, ORDER) == POLY and POLY >> 1 == tag_power(ORDER-1, POLY)
    stats = Counter()
    for depth in (17, 18):
        groups = 2**depth
        length = Q//groups
        planes = powers_by_bit(groups, length)
        counts = []
        for missing in range(DEGREE):
            exceptions = zero_positions(depth, missing, planes)
            counts.append(exceptions.bit_count())
            positions = []
            remaining = exceptions
            while remaining:
                lowest = remaining & -remaining
                positions.append(lowest.bit_length()-1)
                remaining -= lowest
            controls = [0, 1, 2, groups-2, groups-1]+[(8191*i+73*missing) % groups for i in range(19)]
            for u in set(positions+controls):
                expected = exceptions >> u & 1
                assert direct_rank(raw, depth, u, missing) == expected
                stats["checked"] += 1
                stats["rank loss"] += expected
        print("depth", depth, "raw omissions", counts)
        assert counts[-1] == (38 if depth == 17 else 0)
        if depth == 18:
            assert [j for j, hits in enumerate(counts) if hits] == [0, 1, 2, 41]
    print("direct checks", dict(stats))
    # Six disjoint translates into V_37 within a single multiplicative coset.
    copies = 6
    upper = (2**37*ORDER+92_701*(Q**2-2**37))//(Q**2*copies)
    assert copies <= 32 and upper < WIDTH//200
    print("arbitrary missing direction, rank loss at most", upper)
    for depth in (0, 10, 16, 17, 18, 22):
        full = min(44*2**depth, WIDTH)
        reduced = full-(2**depth if depth <= 16 else 38 if depth == 17 else 0)
        time = []
        for ms in (1, 0):
            path = 546_863_877*F(".0066899224")+761_534_917*F(ms, 1000)
            free = 290*86400-10800-60-F(2*WIDTH, 1000)-4-2*path
            time.append(round(float(free/(2*reduced)), 4))
        print("split, ranks, seconds per remaining bit", depth, full, reduced, *time)


def filters():
    # Group by low 96 bits. Count distinct slope offsets by tied polynomial degrees.
    s = K+270
    window = s-44
    degree = s-260
    assert BITS-96 == s+34 and BITS-32-96 == s+2
    assert inert_supply(25, 33) > s+1
    assert degree < window and 2**(s-window) > comb(WIDTH, 2)+WIDTH-1+WIDTH
    assert 96+degree+5+22-window == -93
    assert F(1, 2**93)+F(1, 2**74) < F(1, 2**73)
    # Compare the finite-prefix bound with the extra cofactor column included.
    assert (2**34-1)*2**(s-window) <= 2**(BITS-96-window)-2**(s-window)
    # A kernel supported at two positions can now tie on 2d+1 consecutive offsets.
    for d in (1, 2, 7, 23):
        for h in range(2*d+1):
            left = max(h-d, 0)
            right = max(d-h, 0)
            assert max(left, right) <= d and left+d == h+right
    print("shift log, scalar log, valuation cutoff", degree, s, 74)
    # A small common-residue experiment on physical-form labels, no fitted rates.
    labels = positive(127+480*(255+7*39))
    stats = Counter()
    for b in range(16):
        for alpha in range(4):
            columns = [sum((labels[127+480*(a+i*(24+b))] & 1) << j
                           for j, a in enumerate(range(alpha, 256, 4))) for i in range(8)]
            for length in (8, 32, 63):
                mask = (1 << length)-1
                shifted = [(c >> shift) & mask for c in columns for shift in (0, 1)]
                stats[length] += rank(shifted) == len(shifted)
    assert stats[8] == 0 and stats[63] > 0
    print("full shifted rank among 64 classes", dict(stats))


if __name__ == "__main__":
    toy_sections()
    physical_ranks(lag_support())
    filters()
