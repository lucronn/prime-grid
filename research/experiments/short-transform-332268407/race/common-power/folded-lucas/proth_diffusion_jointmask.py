"""Use verified fourth-branch labels above height 29 to compress the high costs."""

from functools import cache
from time import process_time

from flint import ctx

from proth_diffusion_bands import blocks, monomials, radix_rows
from proth_diffusion_boundary import transpose
from proth_diffusion_cartier import multiply
from proth_diffusion_compose import apply, digit, initial, minimize
from proth_diffusion_fourmask import open_or_known, representative
from proth_diffusion_highdigits import branches, stripped
from proth_diffusion_minproject import projection
from proth_diffusion_scalar import check_zero, power
from proth_diffusion_slope import direct
from proth_eta import EXPONENT
from proth_eta_paths import substitute


JOINT_SUPPORT = {
    11: (9,),
    12: (8,),
    13: (11,),
    14: (10, 11, 12, 14),
    15: (14,),
    16: (12, 14, 15),
    17: (12, 13, 17),
    18: (15,),
    19: (13, 14, 16, 17, 18),
    20: (15, 17, 18, 20),
    21: (16, 21),
    22: (16, 17, 18, 20),
    23: (17,),
    24: (18, 22),
    25: (19, 21, 22, 24, 25),
    26: (20, 22, 23),
    27: (23, 27),
    28: (22, 23, 26),
    29: (22, 23, 25, 26, 28, 29),
    30: (22, 23, 26, 27),
    31: (22, 23, 25, 27),
    32: (24, 25, 26, 27, 31),
    33: (24, 25, 27, 30, 31),
    34: (25, 26, 27, 29, 31, 33),
    35: (27, 28, 29, 30, 31, 32, 33, 34, 35),
}
JOINT = {(d, e) for d in JOINT_SUPPORT for e in JOINT_SUPPORT[d]}
JOINT_HEIGHTS = {
    1: (19, 25, 26, 29, 35),
    3: (2, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 20, 26),
    5: (1, 2, 7, 8, 9, 10, 12, 13, 15, 16, 17),
    7: (4, 6),
}


ZERO_SUPPORT = {
    14: (13, 14),
    15: (15,),
    16: (14, 15),
    17: (14, 16),
    18: (15, 17, 18),
    19: (16, 17, 18, 19),
    20: (15, 16, 19),
    21: (17, 19),
    22: (16, 19, 21, 22),
    23: (17, 18, 19, 23),
    24: (18, 19, 22, 23, 24),
    25: (22, 23, 25),
    26: (21, 22, 23, 26),
    27: (24,),
    28: (23, 24, 25, 26, 27),
    29: (25, 28),
    30: (24, 25, 27, 28, 30),
    31: (24, 26, 28, 29),
    32: (25, 27, 29, 31, 32),
    33: (28, 29, 30),
    34: (25, 26, 28, 30, 33, 34),
    35: (27, 28, 30, 32, 34, 35),
    36: (26, 29, 30, 31, 32, 33, 36),
    37: (27, 28, 29, 33, 35, 37),
    38: (28, 30, 32, 33, 34, 35, 36, 37, 38),
    39: (30, 31),
    40: (30, 31),
}
ZERO = {(d, e) for d in ZERO_SUPPORT for e in ZERO_SUPPORT[d]}
ZERO_HEIGHTS = {
    1: (3, 5, 8, 9, 11, 12, 14, 18, 20, 22, 23, 26, 27, 29, 31, 32, 34, 35, 36, 37, 38),
    3: (2, 4, 5, 6, 7, 9, 14, 15, 18, 19, 21, 24, 25, 30, 31),
    5: (1, 6, 7, 8, 9, 10, 11, 12, 15, 17, 20, 22),
    7: (1, 2, 6, 7),
}


EXTENDED_SUPPORT = {
    19: (19,),
    20: (19, 20),
    21: (19,),
    22: (22,),
    23: (21, 22),
    24: (22,),
    25: (21,),
    26: (21, 22, 23),
    27: (21, 23, 24, 27),
    28: (22, 24, 27),
    29: (22, 23, 24, 26, 27, 28),
    30: (24, 25, 27),
    31: (23, 24, 25, 26, 29, 30, 31),
    32: (23, 24, 25, 26, 28, 29, 31),
    33: (23, 27, 29, 30, 31),
    34: (26, 27),
    35: (25, 26, 27),
    36: (27, 29, 30, 32, 33, 34),
    37: (27, 30, 33, 34),
    38: (29, 30, 31, 32, 36, 38),
    39: (31, 32, 36),
    40: (33, 35, 36, 39),
    41: (32, 33, 34, 36, 38, 39),
    42: (32, 33, 37, 38, 39),
    43: (34, 35, 36),
    44: (38, 40, 41, 43),
    45: (36, 37, 39, 42, 44, 45),
    46: (38, 40, 42),
    47: (37, 41),
    48: (38, 39, 45, 46, 48),
    49: (39, 40, 41, 42, 46, 48),
    50: (40, 41, 43, 46, 47, 50),
    51: (44, 45, 46, 47, 50, 51),
    52: (44, 45, 47, 50, 51, 52),
    53: (43, 44, 46, 47, 48, 51, 53),
    54: (44, 45, 47, 48, 49, 50, 52, 54),
    55: (45, 47, 48, 50, 51),
    56: (46, 47, 51, 52, 54, 55, 56),
    57: (42, 43, 48, 49, 50, 52, 53, 55, 56, 57),
    58: (44, 45, 50, 53, 57, 58),
    59: (43, 44, 45, 46, 49, 51, 53, 55, 59),
    60: (43, 44, 45, 46, 48, 53, 54, 55, 57, 58, 59, 60),
    61: (43, 47, 51, 52, 55, 56, 58),
    62: (46, 47, 49, 50, 54, 56, 57, 58, 61),
    63: (45, 46, 47, 49, 54, 55, 58, 59, 60, 61),
    64: (47, 49, 54, 55, 57, 60, 64),
    65: (47, 52, 56, 57, 59, 60, 63, 64),
    66: (49, 50, 51, 53, 57, 58, 60, 63, 66),
    67: (57, 58, 59, 60, 62, 64, 67),
    68: (51, 52, 53, 54, 58, 60, 61, 62, 63, 64, 65),
    69: (51, 52, 54, 55, 57, 58, 65, 66, 67, 68),
    70: (52, 53, 54, 55, 64, 69),
    71: (56, 57, 59, 60, 63, 64, 69, 70, 71),
    72: (54, 58, 60, 61, 62, 64, 72),
    73: (55, 63, 64, 69, 71),
    74: (56, 57, 60, 62, 64, 68, 69, 70, 71, 74),
    75: (59, 60, 62, 64, 67, 71, 73),
    76: (59, 60, 61, 62, 63, 65, 66, 67, 70, 71, 72, 73, 75, 76),
    77: (59, 62, 63, 64, 67, 69, 73, 74, 76, 77),
    78: (61, 62, 63, 64, 69, 72, 74, 75, 77),
    79: (61, 62, 67, 71, 72, 73, 75, 76, 77, 79),
    80: (66, 67, 69, 73, 74, 77, 78, 80),
    81: (63, 64, 67, 68, 69, 70, 71, 72, 74, 76, 78, 79, 80),
    82: (64, 67, 73, 74, 75, 76, 77, 80, 81),
    83: (66, 67, 77, 79, 81, 82),
    84: (67, 68, 69, 70, 72, 76, 77, 78, 79, 80, 82, 83, 84),
    85: (69, 72, 73, 75, 80, 81, 85),
    86: (68, 69, 72, 73, 74, 75, 79, 81, 84, 85),
    87: (69, 72, 73, 75, 78, 79, 80, 81, 83, 85, 87),
    88: (72, 73, 75, 77, 81, 82, 83, 84, 85, 86, 87, 88),
    89: (71, 75, 76, 77, 80, 88),
    90: (72, 74, 77, 79, 80, 87, 88),
    91: (74, 76, 77, 78, 80, 86, 88),
    92: (75, 78, 79, 80, 85, 86, 87, 88),
    93: (77, 80, 84, 88, 92),
    94: (77, 79, 80, 83, 84, 87, 88, 91, 92),
    95: (77, 78, 80, 82, 84, 86, 88, 90, 92, 94),
    96: (78, 79, 80, 81, 82, 83, 84, 85, 86, 87, 88, 89, 90, 91, 92, 93, 94, 95, 96),
}
EXTENDED = {(d, e) for d in EXTENDED_SUPPORT for e in EXTENDED_SUPPORT[d]}
EXTENDED_HEIGHTS = {
    1: (16, 17, 19, 20, 23, 24, 28, 29, 31, 32, 34, 38, 40, 44, 46, 47, 48, 52, 54, 55, 58, 60, 63, 66, 69, 71, 72, 76, 77, 80, 84, 85, 87, 88, 96),
    3: (2, 4, 6, 7, 8, 9, 11, 12, 13, 14, 15, 16, 18, 20, 21, 24, 26, 27, 28, 31, 32, 33, 34, 35, 36, 37, 39, 45, 47, 48, 49, 52, 53, 56, 57, 58, 61, 63, 64, 67, 69, 71, 74, 77),
    5: (1, 2, 7, 9, 12, 14, 15, 17, 20, 24, 25, 27, 28, 29, 33, 35, 36, 38, 40, 41, 46, 47, 48),
    7: (2, 4, 6, 7, 9, 11, 13, 15),
}


def build(pairs=JOINT):
    """Use the actual largest d to truncate both high inputs of the two sums."""
    bound = max(d for d, e in pairs)//3
    machine = minimize(*initial(pairs, bound))
    for _ in range(2):
        machine, _ = digit(machine, bound)
        bound //= 4
    edges, finals = machine
    columns = tuple(zip(*edges))
    # The projected range has x,A < M. Wider masks also admit other terminal heads.
    goal = sum((v & 1) << i for i, v in enumerate(finals))
    return columns, tuple(map(transpose, columns)), goal


LABELS = ((JOINT, JOINT_HEIGHTS), (ZERO, ZERO_HEIGHTS), (EXTENDED, EXTENDED_HEIGHTS))
FACTORS = (
    3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 59, 61, 67, 71, 73,
    89, 97, 101, 103, 107, 239, 439, 499, 509, 631, 937, 1249, 1571, 2621,
    3187, 3823, 6691, 7213, 10427, 17443, 21617, 32713, 367849, 6246181,
    9717223, 31479619, 74140889, 221011717,
)


def auxiliaries():
    required = {(1, 1), (3, 1), (5, 1)}
    for _, heights in LABELS:
        required.update((a, h) for a, group in heights.items() for h in group)
    required.remove((1, 29))
    # J_3(9) has valuation three at three, precluding two-square representations.
    required.remove((3, 9))
    assert (9+9*pow(2, EXPONENT, 81)) % 81 in (27, 54)
    for a, h in sorted(required):
        p = next(p for p in FACTORS if not (a*a+h*pow(2, EXPONENT, p)) % p
                 and (a*a+h*pow(2, EXPONENT, p*p)) % (p*p))
        check_zero(lambda mod: (a*a+h*pow(2, EXPONENT, mod)) % mod, p)
    print("Distinct auxiliary zeroes", len(required)+1)


def formal(pairs, heights):
    """Expand both sides into the stripped first-digit profiles."""
    height = max(max(group) for group in heights.values())
    size = height+1
    roots = {a: list(branches(a, 1, size)) for a in heights}

    @cache
    def coefficient(a, ep, q):
        (v, w), (s, t) = roots[a]
        unit = multiply(power(w, -ep, size), power(t, -q, size), size)
        return v*ep+s*q, unit

    terms = set()
    for q in range(2*height+2):
        for d in range(max(1, 7*q//2), height+max(1, 3*q)+1):
            for ep in (0, 1):
                e = d-q-ep
                if not 1 <= e <= d <= 3*e:
                    continue
                total = 0
                for a, group in heights.items():
                    shift, unit = coefficient(a, ep, q)
                    assert shift <= d
                    values = substitute((unit << (d-shift)) % (1 << size), size)
                    total ^= sum(values >> h & 1 for h in group) % 2
                if total:
                    terms.add((d, ep, q))
    for d, e in pairs:
        for i, j, q in stripped(d, e):
            terms.symmetric_difference_update(((i, i-j-q, q),))
    open_terms = set()
    for p in terms:
        if open_or_known(*p) is None:
            open_terms.symmetric_difference_update((representative(*p),))
    assert not open_terms
    ones = sorted(p for p in terms if open_or_known(*p) == 1)
    print("Profiles in difference, known ones", len(terms), ones)
    return ones


def direct_check(m):
    """Direct counts of B and the raw two-square numbers, independent of the fold."""
    base = 1 << (m-4)
    cases = [(pairs, heights) for pairs, heights in LABELS
             if max(max(group) for group in heights.values())*2 < base]
    limit = max(d for pairs, _ in cases for d, e in pairs)*base//3
    row = radix_rows(limit)
    selected = set().union(*(pairs for pairs, _ in cases))
    odd = set()
    for x in range(1, limit+1):
        for a in monomials(row(x)):
            pair = blocks(x, a, base)
            if pair in selected:
                odd.symmetric_difference_update((pair,))
    row.cache_clear()

    @cache
    def raw(i, h):
        return len(direct(i*i+(h << m))) % 2

    for pairs, heights in cases:
        actual = sum(raw(a, h) for a, group in heights.items() for h in group) % 2
        extra = raw(5, 1) ^ (raw(1, 1) if pairs == EXTENDED else raw(3, 1))
        constant = int(pairs == JOINT or (m % 2 == 1) == (pairs == EXTENDED))
        assert actual == len(pairs & odd) % 2 ^ extra ^ constant
        print("Control exponent, bands, raw mask, odd band count", m, len(pairs),
              actual, len(pairs & odd))


def prefix_check(pairs, width):
    """Keep all possible cost prefixes for x < width*R/8 by reading the top digits."""
    _, reverse, goal = build(pairs)
    row = radix_rows((4**4-1)//3)
    heads = {p for u in range(width) for v in monomials(row(u))
             for p in range(2*v, 2*v+width-u)}
    survivors = []
    for p in range(256):
        z = goal
        for i in reversed(range(8)):
            z = apply(z, reverse[(p >> i) & 1])
        if z:
            survivors.append(p)
    assert heads.isdisjoint(survivors)
    print("Bands, width in eighths, permitted prefixes, surviving outside, dimension",
          len(pairs), width, len(heads), len(survivors), len(reverse[0]))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    auxiliaries()
    assert formal(JOINT, JOINT_HEIGHTS) == [(3, 0, 1), (4, 1, 1), (28, 0, 7)]
    assert formal(ZERO, ZERO_HEIGHTS) == [(3, 0, 1), (4, 1, 1), (29, 1, 8)]
    assert formal(EXTENDED, EXTENDED_HEIGHTS) == [
        (2, 1, 0), (3, 0, 1), (3, 1, 1), (4, 1, 1),
        (56, 0, 15), (57, 1, 16), (113, 1, 32),
    ]
    for m in (11, 12):
        direct_check(m)
    assert projection(build(), 5) == (8, 6, 28)
    prefix_check(ZERO, 8)
    prefix_check(EXTENDED, 13)
    print("CPU seconds", round(process_time()-start, 4))
