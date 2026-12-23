"""An exact exponent reduction for two upper digit blocks in the 102-band sum."""

from functools import cache
from itertools import product
from time import process_time
from unittest.mock import patch

from flint import ctx

import proth_diffusion_normalize as aligned
from proth_diffusion_bands import monomials, radix_rows
from proth_diffusion_boundary import N, fixed_length, small_hits, transpose, zeros
from proth_diffusion_compose import apply
from proth_diffusion_contract import high
from proth_diffusion_highdigits import branches
from proth_diffusion_jointmask import EXTENDED, ZERO, build
from proth_diffusion_scalar import check_zero, multiply, power, square

L = N//2
SQUARE_BYTES = tuple(square(i).to_bytes(2, 'little') for i in range(256))
OFFSETS = (1, 3, 5, 9, 11, 13, 15)


def check_prefix(pairs, width):
    """Independent check in (x,16A-8x), using four upper digits at scale R/16."""
    with patch.object(aligned, "SELECTED", pairs), patch.object(aligned, "HEIGHT", max(d for d, _ in pairs)):
        machine = aligned.initial(False)
        for i in range(2):
            machine = aligned.digit(machine, i, False)
    edges, ends = machine
    reverse = list(map(transpose, zip(*edges)))
    # The x head is zero in both projected ranges.
    aligned_bound = max(d for d, _ in pairs)//3
    goals = [sum(((val >> j) & 1) << i for i, val in enumerate(ends))
             for j in range(aligned_bound+1)]
    row = radix_rows((4**5-1)//3)
    prefixes = {p for u in range(width) for v in monomials(row(u))
                for p in range(2*v, 2*v+width-u)}
    adjusted = prefixes | {p-1 for p in prefixes if p}
    for p in adjusted:
        assert p//64 <= aligned_bound
        assert not high(reverse, goals[p//64], 6, p)
    print("Aligned prefix check, bands, dimension, prefixes, with borrow",
          len(pairs), len(edges), len(prefixes), len(adjusted))


def check_window(machine, root, length):
    """Prove b < x, and x < 32 times the next power-of-two bound for x-b."""
    cols, reverse, _ = machine
    assert zeros(root, reverse[0], 2) == root

    def step(flags, pos, x, b):
        large, larger = flags
        return large or (pos >= 2 and b), larger if x == b else x > b

    space = fixed_length(cols, length, step, 2, (False, False))[True, False]
    assert not any((v & root).bit_count() % 2 for v in space)
    assert small_hits(cols, root, length) == [(1, 1), (2, 2)]

    # Above a power of two bounding x-b, the two high parts are equal or adjacent.
    for initial in (root, apply(root, reverse[0])):
        equal = {apply(initial, reverse[3])}
        adjacent = {apply(initial, reverse[2])}
        for _ in range(5):
            adjacent = ({apply(v, reverse[1]) for v in adjacent}
                        | {apply(v, reverse[2]) for v in equal})
            equal = {apply(v, reverse[i]) for v in equal for i in (0, 3)}
        assert equal == adjacent == {0}
    print("Rows for x <= b", len(space))


def check_heads(machine, upper_weight, upper_prefix, prefix_bits, low_bits, limit):
    """Exclude large heads and check the first block’s four empty-path terms."""
    cols, reverse, goal = machine
    root = high(reverse, goal, prefix_bits, upper_prefix)
    length = N-prefix_bits
    check_window(machine, root, length)
    size = 5+(upper_weight-1).bit_length()
    start = zeros(root, reverse[0], length-low_bits-size)

    @cache
    def column(x, b, n):
        if not n:
            return start
        v = column(x//2, b//2, n-1)
        return apply(v, reverse[2*(x % 2)+b % 2])

    for x in range(limit, 1 << size):
        lower = x-upper_weight if upper_weight > 1 else max(limit, x-1)
        for b in range(lower, x+1):
            assert not column(x, b, size)
    if upper_weight == 1:
        empty = zeros(1, cols[0], low_bits)
        assert [(empty & column(x, x-1, size)).bit_count() % 2
                for x in (1, 3, 7, 15)] == [1, 0, 1, 0]


def translations(upper_weight, limit):
    """Sum the effects of the upper block on the lower subset tests."""
    pairs = {(upper_weight, 0)}
    for j in reversed(range(upper_weight.bit_length())):
        following = set()
        for x, b in pairs:
            for w in range((limit-x+1)//2):
                if w & ~(2*w+x):
                    continue
                new_x = x+2*w
                new_b = b+(w << (j+1))
                if new_b >= new_x:
                    break
                following.symmetric_difference_update(((new_x, new_b),))
        pairs = following
    return sorted(pairs)


def terminal(q, k, epsilon, origin, offset):
    """Apply the last two subset tests above the remaining high bits."""
    p = 2*q+k
    out = 0
    for d in range(-offset, 19):
        for s in range((40-origin-d)//14+1):
            if s & ~(q+2*s):
                continue
            for r in range((40-origin-d-14*s)//3+1):
                if r & ~(p+2*r+4*s):
                    continue
                if (origin+d+3*r+14*s, origin+d-p-epsilon+r+10*s) in ZERO:
                    out ^= 1 << (offset+d)
    return out


def expand(value):
    """Square a packed binary polynomial one byte at a time."""
    data = value.to_bytes((value.bit_length()+7)//8, "little")
    return int.from_bytes(b"".join(SQUARE_BYTES[b] for b in data), "little")


def add_layer(table, max_q, max_d, offset):
    """Prepend one high bit. Coefficient d is stored in bit d+offset."""
    mask = (1 << (offset+1+max_d))-1
    expanded = {key: expand(value) for key, value in table.items()}
    result = {}
    for q, k, epsilon in product(range(max_q+1), range(3), range(2)):
        p = 2*q+k
        bits = 0
        for digit, r, s in product(range(1+(p+epsilon)%2), range(1+p%2), range(1+q%2)):
            child = q//2+s, q%2+k//2+r, (p%2+epsilon+digit)//2
            bits ^= expanded[child] >> (offset+digit+3*r+14*s)
        result[q, k, epsilon] = bits & mask
    return result


def high_table(length, origin, offset, max_q, max_d):
    """Reduce the finite offset bounds, then skip only a verified two-step cycle."""
    levels = []
    while max_q > 2 or max_d > 18:
        levels.append((max_q, max_d))
        max_q = max_q//2+1
        max_d = (max_d+18)//2
    table = {key: terminal(*key, origin, offset) for key in product(range(3), range(3), range(2))}
    history = []
    remaining = length-len(levels)
    assert remaining >= 0
    for i in range(remaining):
        if i >= 2 and history[-2] == table:
            table = history[-2+(remaining-i)%2]
            print("Changing bounds, equal tables", len(levels), i-2, i)
            break
        assert i < 80
        history.append(table)
        table = add_layer(table, 2, 18, offset)
    for q, d in reversed(levels):
        table = add_layer(table, q, d, offset)
    return table

def raw_masks(heights, maximum):
    """Reverse all Laurent indices around the largest requested height."""
    delta_unit = sum(1 << (i*i-1) for i in range(1, maximum+25, 2)
                     if i*i <= maximum+25)
    result = {}
    for a, labels in heights.items():
        mask = 0
        for h in labels:
            for j in range(h, -25, -8):
                if power(delta_unit, j, h-j+1) >> (h-j) & 1:
                    mask ^= 1 << (maximum-j)
        result[a] = mask
    return result


def low_answers(heights, max_q):
    """Multiply reversed coefficient masks by the three inverse root powers."""
    maximum = max(max(group) for group in heights.values())
    size = maximum+25
    result = {}
    for a, mask in raw_masks(heights, maximum).items():
        (o1, first), (o2, second), (o3, third) = branches(a, 2, size)
        advance = power(third, -2, size)
        for k, epsilon in product(range(3), range(2)):
            value = multiply(mask, power(first, -epsilon, size), size)
            value = multiply(value, power(second, -k, size), size)
            for q in range(max_q+1):
                minimum = max(1, 15*q-15)
                top = maximum+epsilon*o1+k*o2+2*q*o3
                if top < minimum:
                    break
                assert top-minimum < size
                reversed_bits = int(format(value, f"0{size}b")[::-1], 2)
                shift = top+1-size
                data = reversed_bits << shift if shift >= 0 else reversed_bits >> -shift
                key = q, k, epsilon
                result[key] = result.get(key, 0) ^ data
                value = multiply(value, advance, size)
    return result


def verify_profiles(upper, width, translations_list, table, heights):
    max_q = 4*width+1
    max_d = 64*width+18
    expected = low_answers(heights, max_q)
    if upper == 9:
        assert expected[0, 0, 0] >> 4 & 1
    count = 0
    for q, k, epsilon in product(range(max_q+1), range(3), range(2)):
        minimum = max(1, 15*q-15)
        actual = 0
        for x, b in translations_list:
            shift = 4*upper-4*x+64*b
            actual ^= table[q+4*x, k, epsilon] >> shift
        difference = actual ^ expected.get((q, k, epsilon), 0)
        assert (difference % (1 << (max_d+1))) >> minimum == 0
        count += max_d+1-minimum
    print("Translations and profile coefficients checked", len(translations_list), count)


def certificates():
    assert (L+6) % 3 == 0
    exponent = (L+6)//3
    assert exponent % 2 and exponent >= 3
    assert (pow(2, 2*exponent, 9)-pow(2, exponent, 9)+1) % 9 == 3
    factors = {3: 3, 5: 5, 9: 2179, 11: 11, 13: 3, 15: 3}
    assert set(factors) | {1} == set(OFFSETS)
    for a, p in factors.items():
        check_zero(lambda mod: (a*a+a*pow(2, L+6, mod)) % mod, p)
    factors9 = ((421, 5), (3, 61), (3, 5), (17, 7),
                (11, 17), (11, 5), (13, 13), (3, 5))
    for a, pair in zip(range(1, 16, 2), factors9, strict=True):
        for c, p in zip((7, 9), pair, strict=True):
            check_zero(lambda mod: (a*a+a*c*pow(2, L+3, mod)) % mod, p)
    print("Seven and sixteen arithmetic certificates passed")


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert L == 166_096_401
    check_prefix(ZERO, 16)
    check_prefix(EXTENDED, 26)
    assert radix_rows(40)(18) >> 40 & 1
    machine = build(ZERO)
    check_heads(machine, 1, 1 << 11, 12, L, 30)
    check_heads(machine, 9, 40, 9, L-3, 160)
    shifts = translations(1, 30)
    assert shifts == [(i, i-1) for i in (1, 3, 7, 15)]
    verify_profiles(1, 32, shifts, high_table(L+1, 32, 4, 189, 3000),
                    {a: (4*a,) for a in OFFSETS})
    shifts = translations(9, 160)
    assert len(shifts) == 67
    verify_profiles(9, 160, shifts, high_table(L+4, 5, 36, 1277, 20500),
                    {a: (28*a, 36*a) for a in range(1, 16, 2)})
    certificates()
    print("CPU seconds", round(process_time()-start, 4))
