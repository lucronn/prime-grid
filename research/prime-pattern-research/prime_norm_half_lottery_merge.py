"""Whole-stride Euler joins, a packed filter, and ordered-support controls."""

from collections import Counter
from fractions import Fraction as F
from itertools import product as pairs
from math import ceil, gcd, isqrt
from time import process_time

from prime_moment_row import evaluate, monomial
from prime_norm_half_fiber import euler7
from prime_norm_half_jump import positive
from prime_norm_half_lottery_window import WIDTH, advance, quotient, read, window
from primitive import divide, multiply
from theta_decode import Field


MODULUS = 0x20820CD24A0C145433
SEED = 0x15A8326CA3182974DB
DEGREE = MODULUS.bit_length()-1


def residue(a):
    return divide(a, MODULUS)[1]


def product(a, b):
    return residue(multiply(a, b))


def read_section(payload):
    """First flag is the highest bit of the first byte. Pad on the left."""
    spill = [residue(i << DEGREE) for i in range(256)]
    keep = (1 << (DEGREE-8))-1
    state = 0
    for byte in payload:
        state = ((state & keep) << 8) ^ spill[state >> (DEGREE-8)] ^ byte
    return state


def word(core, guards):
    """Emit the first core tap, then append one real guard bit per tap."""
    state = product(core, SEED)
    answer = state >> (DEGREE-1)
    for i, guard in enumerate(guards, 1):
        state = advance(state, MODULUS) ^ (SEED if guard else 0)
        answer |= (state >> (DEGREE-1)) << i
    return answer


def physical_filter():
    block = bytes.fromhex("a7 19 d3 45 6b")
    count = WIDTH//(8*len(block))
    payload = block*count
    assert len(payload)*8 == WIDTH
    start = process_time()
    state = read_section(payload)
    result = word(state, [0]*63)
    cost = process_time()-start
    jump = monomial(40, MODULUS)
    repeat = int.from_bytes(block, "big")
    expected = 0
    copies = count
    while copies:
        if copies & 1:
            expected = product(expected, jump) ^ repeat
        repeat ^= product(repeat, jump)
        jump = product(jump, jump)
        copies >>= 1
    assert expected == state
    field = Field(23)
    for power in (1, 3, 5):
        root = field.power(2, power)
        denominator = 1 ^ field.power(root, 40)
        base = evaluate(field, int.from_bytes(block, "big"), root)
        value = field.mul(base, field.mul(1 ^ field.power(root, WIDTH), field.inverse(denominator)))
        assert value == evaluate(field, state, root)
    assert window(product(state, SEED), MODULUS, 64) == result
    print("supplied bytes, state, response, filter CPU", len(payload), hex(state), hex(result), cost)


def unary(limit):
    left = []
    right = []
    for u in range(-isqrt(limit)-1, isqrt(limit)+2):
        a = 2*u*(3*u-1)
        if a <= limit:
            left.append((u, a))
    for v in range(isqrt(2*limit)+1):
        b = v*(v+1)//2
        if b <= limit:
            right.append((v, b))
    return left, right


def group(terms, gap, offset=None):
    groups = {}
    for _, degree in terms:
        turn, key = divmod(degree, gap)
        if offset is not None:
            key = (offset-key) % gap
        groups[key] = groups.get(key, 0) ^ (1 << turn)
    return groups


def joined(left, right, origin, length, stats):
    section = no_carry = distinct = 0
    keep = (1 << length)-1
    for key in left.keys() & right.keys():
        turns = multiply(left[key], right[key])
        carry = int(key > origin)
        term = (turns << carry) & keep
        section ^= term
        no_carry ^= turns & keep
        stats["matches by key"] += 1
        stats["carry keys"] += carry
        if left[key].bit_count() == right[key].bit_count() == 1:
            distinct ^= term
        else:
            stats["repeated keys"] += 1
            stats["live repeats"] += bool(term)
    stats["carry errors"] += section != no_carry
    stats["distinct errors"] += section != distinct
    return section


def ordered_runs(left, right, modulus, unit, translation):
    """Charge a joint key on its own, otherwise take maximal one-color runs."""
    colors = {}
    for i, side in enumerate((left, right)):
        for x in side:
            key = (unit*x+translation) % modulus
            colors[key] = colors.get(key, 0) | (1 << i)
    last = 0
    cost = 0
    for key in sorted(colors):
        color = colors[key]
        cost += color == 3 or color != last
        last = color
    return cost, sum(value == 3 for value in colors.values())


def rows():
    stats = Counter()
    numerator, denominator = quotient(SEED, MODULUS)
    for slope in (1, 2, 3, 5, 7, 11, 47):
        gap = 20*slope
        end = 75*gap-1
        ordinary = euler7(end)
        full = sum(bit << i for i, bit in enumerate(ordinary))
        filtered = read(full, gap, numerator, denominator, end)
        counts = positive(24*end+7)
        for anchor in (range(slope) if slope < 47 else (0, 46)):
            origin = 5+20*anchor
            for length in (1, 8, 17, 64, 75):
                bound = origin+(length-1)*gap
                first, second = unary(bound)
                left = group(first, gap)
                right = group(second, gap, origin)
                section = joined(left, right, origin, length, stats)
                flags = ordinary[origin:bound+1:gap]
                assert all(counts[24*(origin+i*gap)+7] % 2 == flag for i, flag in enumerate(flags))
                assert section == sum(bit << i for i, bit in enumerate(flags))
                stats["sections"] += 1
                stats["values"] += length
                shorter = group([(u, a) for u, a in first if a < (length-1)*gap], gap)
                shortened = joined(shorter, right, origin, length, Counter())
                stats["end clip errors"] += shortened != section
                if length >= 64:
                    core = flags[:-63]
                    packed = int("".join(map(str, core)), 2).to_bytes(ceil(len(core)/8), "big")
                    result = word(read_section(packed), flags[-63:])
                    index = origin+(length-64)*gap
                    expected = sum(filtered[index+i*gap] << i for i in range(64))
                    assert result == expected
                    stats["windows"] += 1
                    wrong = residue(section & ((1 << len(core))-1))
                    stats["reversal errors"] += word(wrong, flags[-63:]) != expected
                    stats["shared factor"] += gcd(gap, 2**23-1) > 1
                if (slope <= 3 or slope == 11) and length == 17:
                    orders(left, right, gap, stats)
    assert all(stats[key] for key in ("distinct errors", "live repeats", "carry errors",
                                      "end clip errors", "reversal errors", "nonunit aliases",
                                      "shared factor"))
    print("actual tapes", dict(stats))


def orders(left, right, modulus, stats):
    lhs = [x for x, poly in left.items() if poly.bit_count() == 1]
    rhs = [x for x, poly in right.items() if poly.bit_count() == 1]
    overlap = len(set(lhs) & set(rhs))
    original, _ = ordered_runs(lhs, rhs, modulus, 1, 0)
    best = original
    for unit in range(modulus):
        if gcd(unit, modulus) != 1:
            _, intersections = ordered_runs(lhs, rhs, modulus, unit, 0)
            stats["nonunit aliases"] += intersections != overlap
            continue
        # A joint key must be isolated. A single-color arc starts at a change.
        circle = sorted((unit*x % modulus, (x in lhs, x in rhs)) for x in set(lhs+rhs))
        cyclic = sum(all(color) or color != circle[i-1][1] for i, (_, color) in enumerate(circle))
        cyclic = max(int(bool(circle)), cyclic)
        cuts = range(modulus) if modulus <= 60 else [(-x) % modulus for x, _ in circle]
        local = original+len(circle)
        for offset in cuts:
            cost, intersections = ordered_runs(lhs, rhs, modulus, unit, offset)
            assert intersections == overlap
            local = min(local, cost)
            stats["unit orders"] += 1
        assert local == cyclic
        stats["cyclic checks"] += 1
        best = min(best, cyclic)
    assert best >= overlap
    stats["original runs"] += original
    stats["minimum runs"] += best


def major_arcs():
    """Enumerate common points of two continuous arcs, then round the two inverses."""
    stats = Counter()
    panels = [(1, gap) for gap in (410173, 455501, 1500001, 47*4093)]
    panels.extend([(10, 14_000_000), (10, 8_900_000)])
    for sign in (-1, 1):
        for scale, gap in panels:
            u, v = 142*sign*scale, 703*scale
            a_star, b_star = 2*u*(3*u-1), v*(v+1)//2
            total = a_star+b_star
            origin = total % gap
            left_turn, right_turn = a_star//gap, b_star//gap
            carry = total//gap-left_turn-right_turn
            start, width = (origin, gap-origin) if carry else (0, origin)
            midpoint = 2*(left_turn*gap+start)+width
            stats["carry one"] += carry
            stats["both later with carry"] += carry and min(left_turn, right_turn) > 0
            stats["shared divisor"] += gcd(gap, 2**23-1) > 1
            stats["later turn"] += total >= gap
            for d, direction in pairs((2, 3, 5), (-1, 1)):
                a = 1
                h = round(F(2*gap*a, d))+direction
                while gcd(h, gap) > 1 or d*h == 2*gap*a:
                    h += direction
                # Integer differences in the doubled exponents stay fixed modulo d.
                delta = F(h, 2*gap)-F(a, d)
                assert delta
                assert delta*direction > 0
                rational = F(a*4*u*(3*u-1), d)
                center = -round(gap*(rational+delta*midpoint))
                for offset in (0, gap//2, center):
                    base = rational+F(offset, gap)
                    middle = base+delta*midpoint
                    radius = abs(delta)*width/2
                    lo, hi = middle-radius, middle+radius
                    stats["crossings"] += lo < 0 < hi
                    for j in range(8):
                        z = lo+(hi-lo)*F(2*j+1, 16)
                        degree = (z-base)/(2*delta)
                        root = isqrt(int(1+6*degree))
                        crude = (root+sign)//6
                        first = abs(u)+((crude-abs(u))//d)*d
                        target = total-degree
                        v0 = (isqrt(int(1+8*target))-1)//2
                        second = v+((v0-v)//d)*d
                        left = [2*t*(3*t-sign) for t in (first, first+d)]
                        right = [total-t*(t+1)//2 for t in (second, second+d)]
                        for neighbors in (left, right):
                            for test in neighbors:
                                difference = F(2*a*test, d)-rational
                                assert difference.denominator == 1
                            errors = [abs(base+2*delta*test-z) for test in neighbors]
                            stats["one-sided misses"] += errors[0] >= (hi-lo)/16
                            assert min(errors) < (hi-lo)/16
                            closest = neighbors[errors.index(min(errors))]
                            assert closest//gap == left_turn
                            assert (total-closest)//gap == right_turn
                            stats["inverses"] += 1
    assert stats["crossings"] and stats["shared divisor"] and stats["later turn"]
    assert stats["carry one"] and stats["both later with carry"]
    print("common arc", dict(stats))


def physical_bounds():
    k, d = 166_096_420, 117_521_799
    w, r = 49_000_000, 13_500_000
    # R disjoint open cells in the equidistributed or rational branch.
    qbits = 64+2*r
    step = 6+2*r+4+2*w+qbits
    assert step+40+r+4 < k
    assert 160+2*r+2*w+r+4 < k
    assert 2*k-29 > step
    assert k-w-40 > qbits+60
    assert 2**40*5 < 2**(64-4)
    # For the repeated residues the divisor estimate is applied just to Delta.
    tau = 560_000*5+ceil((k+435)/21)
    duplicate = tau+2_063_688+28+23+23+5
    assert duplicate < 13_000_000
    assert duplicate-d-396+23 < -104_000_000
    loss = F(WIDTH+63, 2**36)
    net = F(".50019250")-loss-F(1, 2**100)
    assert net > F(".500077")
    print("spacing slack, duplicate power, rare, cap loss, net, us per emission",
          k-step-40-r, duplicate, duplicate-d-396+23,
          float(loss), float(net), 16_197_196*10**6/2**36)


if __name__ == "__main__":
    physical_bounds()
    physical_filter()
    rows()
    major_arcs()

