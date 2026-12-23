"""Verified four-branch masks after removing the high bits of the first digit."""

from collections import Counter
from functools import cache
from time import process_time

from flint import ctx

from proth_diffusion_bandinverse import MASKS
from proth_diffusion_cartier import monomials, multiply
from proth_diffusion_highdigits import branches, profiles
from proth_diffusion_prefix import classify
from proth_diffusion_scalar import check_zero, power
from proth_diffusion_slope import direct
from proth_eta import EXPONENT
from proth_eta_paths import substitute


HEIGHT = 29
SHIFTS = (1, 3, 5, 7)
TARGET = (1, 29)
EXTRA = {(3, 23), (7, 5)}
SINGLE = {
    1: (3, 5, 7, 9, 15, 25, 29),
    3: (9, 11, 15, 21, 25),
    5: (1, 5, 7, 9, 11, 13, 17),
    7: (3,),
}
TRIPLE = {
    1: (5, 9, 11, 13, 15, 17, 23, 25, 29),
    3: (5, 9, 13, 19, 21, 23, 25),
    5: (1, 5, 13, 15, 17, 19),
    7: (1, 5, 11),
}
FACTORS = {
    1: {1: 3, 3: 5, 5: 7, 7: 59, 9: 74140889, 11: 13, 13: 3, 15: 17,
        17: 19, 21: 2067061, 23: 5, 25: 11},
    3: {1: 19, 5: 11, 11: 6246181, 13: 43, 15: 3, 17: 5, 19: 37, 21: 3, 25: 1249},
    5: {1: 3, 5: 5, 7: 3, 9: 11, 11: 103, 13: 7, 15: 5, 17: 31, 19: 3},
    7: {1: 97, 3: 38377, 11: 31},
}


def masks():
    previous = {(1 if h > 0 else 3, abs(h)) for h in MASKS[49]}
    single = {(a, h) for a, heights in SINGLE.items() for h in heights}
    triple = {(a, h) for a, heights in TRIPLE.items() for h in heights}
    return previous, single, triple


def verify_auxiliaries():
    required = set().union(*masks(), {(1, 1), (3, 1), (5, 1)})
    done = {TARGET, (3, 9), *EXTRA}
    for a, certificates in FACTORS.items():
        for h, p in certificates.items():
            check_zero(lambda l: (a*a+h*pow(2, EXPONENT, l)) % l, p)
            done.add((a, h))
    assert required == done
    # 9+9*2^m has exactly three factors of three.
    assert (9+9*pow(2, EXPONENT, 81)) % 81 in (27, 54)
    print("Auxiliary zeroes including boundary controls", len(required)-3)


@cache
def coefficient(a, epsilon, q):
    size = HEIGHT+1
    (p, w), (s, t) = branches(a, 1, size)
    unit = multiply(power(w, -epsilon, size), power(t, -q, size), size)
    return p*epsilon+s*q, unit


def column(a, d, epsilon, q):
    shift, unit = coefficient(a, epsilon, q)
    assert d >= shift
    return substitute((unit << (d-shift)) % (1 << (HEIGHT+1)), HEIGHT+1)


def open_or_known(d, epsilon, q):
    """None leaves the profile open. Values zero and one certify its parity."""
    e = d-q-epsilon
    if d < 7*q//2 or classify(d, e) == 0:
        return 0
    if q < 2:
        if (d, epsilon, q) in ((2, 1, 0), (3, 1, 1), (3, 0, 1), (4, 1, 1)):
            return 1
    elif not q & (q-1):
        if d <= 7*q//2:
            return 0
        if d == 7*q//2+1 and epsilon:
            return 1
    elif not q & (q+1):
        cap = 7*(q+1)//2
        if d <= cap:
            return int(d == cap and not epsilon)
    else:
        gap = (1 << q.bit_length())-q
        u = 1 << (gap-1).bit_length()
        if d < 7*q//2+4*u:
            return 0
    return None


def representative(d, epsilon, q):
    if q == 7 and d < 40:
        return d-14, epsilon, 3
    return d, epsilon, q


def expand():
    selectors = masks()
    selected = [set() for _ in selectors]
    for q in range(2*HEIGHT+2):
        largest_loss = max(1, 3*q)
        for d in range(max(1, 7*q//2), HEIGHT+largest_loss+1):
            for epsilon in (0, 1):
                e = d-q-epsilon
                if not 1 <= e <= d <= 3*e:
                    continue
                bits = {a: column(a, d, epsilon, q) for a in SHIFTS}
                for kept, mask in zip(selected, selectors):
                    if sum(bits[a] >> h & 1 for a, h in mask) % 2:
                        kept.add((d, epsilon, q))
    return selected


def reduce_mask(selected):
    classes = Counter(open_or_known(*p) for p in selected)
    kept = set()
    for p in selected:
        if open_or_known(*p) is None:
            kept.symmetric_difference_update((representative(*p),))
    print("Before reductions, classes, final size", len(selected), classes, len(kept))
    print("Remaining profiles", sorted(kept))
    return kept, classes[1] % 2


def terminal_check():
    for base in (128, 256):
        for c in (4, 8, 16, 32):
            passed = []
            for r in range(1, 16):
                x = c*base//2-r
                sigma = x & -x
                if not sigma.bit_length() % 2:
                    continue
                for s in range(4):
                    if s & ~(2*x+1) or (x-s) % 2:
                        continue
                    y = (x-s)//2
                    digit = 2*y-c*base//4+1
                    if digit & ~(2*y+1) or (y-digit) % 2:
                        continue
                    z = (y-digit)//2
                    if z & ~(2*z+1):
                        continue
                    left = 16-r-4*s-sigma
                    right = left-2*r
                    if left >= 0 and not left & right:
                        passed.append((r, s, z, left, right))
            assert passed == [(3, 3, 1, 0, -6)]


def q8_check():
    # These formal changes leave every other raw bit through height 29 fixed.
    witness = ((29, 0), (30, 0), (30, 1), (31, 0), (33, 0), (37, 0),
               (45, 0), (47, 0), (47, 1), (48, 1), (49, 0), (50, 1))
    seen = set()
    for a in SHIFTS:
        result = 0
        for d, epsilon in witness:
            assert open_or_known(d, epsilon, 8) is None
            result ^= column(a, d, epsilon, 8)
        seen.update((a, h) for h in monomials(result))
    assert seen == {TARGET, (7, 5)}
    print("Raw support of q=8 witness", sorted(seen))


def controls(base, selected, reduced):
    grouped, _ = profiles(base, HEIGHT, 1)
    raw = {(a, h): len(direct(a*a+16*base*h)) % 2
           for a in SHIFTS for h in range(1, HEIGHT+1)}
    # All masks have odd heights. Only the first square series can enter.
    empty = {1, 9, 25} if base.bit_length() % 2 else set()
    dependent = {(2, 1, 0): 1 ^ raw[1, 1] ^ raw[3, 1],
                 (4, 1, 1): 1 ^ raw[5, 1] ^ raw[3, 1]}
    checked = 0
    for mask, entries, (kept, _) in zip(masks(), selected, reduced):
        expected = sum(raw[key] for key in mask) % 2
        actual = sum(h in empty for _, h in mask) + sum(grouped[p] for p in kept)
        for p in entries:
            known = dependent.get(p, open_or_known(*p))
            if known is not None:
                assert known == grouped[p] % 2
                actual += known
            else:
                assert grouped[p] == grouped[representative(*p)]
            checked += 1
        assert expected == actual % 2
    print("M, selected profile checks", base, checked)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    verify_auxiliaries()
    terminal_check()
    q8_check()
    selected = expand()
    reduced = [reduce_mask(entries) for entries in selected]
    assert [(len(k), v) for k, v in reduced] == [(55, 1), (33, 1), (22, 1)]
    for base in (128, 256):
        controls(base, selected, reduced)
    print("CPU seconds", round(process_time()-start, 4))
