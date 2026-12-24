"""Check terminal scaling and price the five-field exit against the binary step."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import prod
from random import Random

from flint import arb, ctx

from gfn_discovery_trit_coset import EXTRA, FIXED, N, R, RIGHT, SMALL, T, VARIABLE
from gfn_discovery_trit_narrow_price import binary, corrections, group, trit_carry, wing
from gfn_discovery_trits import BLOCK, first, second
from gfn_discovery_trits_check import apply_h, multiply
from gfn_discovery_trits_price import ordered_cube, root_of_order, split_cube


WIDTHS = ((2, 4, 1), (4, 14, 2), (8, 52, 6))
LOG = F("1.58496250072115618")


def terminal(x, q, beta, base, s, previous):
    """Return a twisted cube before the final inverse scalars, and those scalars times m."""
    size = len(x)
    index = range(size)
    if q in RIGHT:
        part = T // q
        data = [v * pow(previous * part, -1, q) % q for v in x]
        twist = beta
        scale = [R**3 * (previous * part)**3 * pow(s * part, -1, q) % q] * size
    elif q in EXTRA:
        data = [v * pow(base, i, q) % q for i, v in enumerate(x)]
        twist = beta * pow(base, -size, q) % q
        scale = [R**2 * pow((s // q) * base**(i + 1), -1, q) % q for i in index]
    else:
        assert base % q == 0
        data, twist = x, beta
        scale = [R**2 * pow(s // q, -1, q) % q] * size
    cube, counts = split_cube(data, twist, q)
    assert (size, *counts) in WIDTHS
    assert cube == ordered_cube(data, twist, q)
    assert split_cube(data, -twist, q)[0] != cube
    result = [v * pow(R, -2, q) % q for v in cube]
    if q in EXTRA:
        total = sum(result)
        correction = beta * total * pow(base**size - beta, -1, q) % q
        partial = 0
        for i in index:
            partial += result[i]
            result[i] = (partial + correction) % q
    elif q not in RIGHT:
        result = [-v % q for v in result[1:]] + [-result[0] * pow(beta, -1, q) % q]
    return result, scale


def transforms(plans):
    rng = Random(20261223212)
    physical = short = tested = 0
    for plan in plans:
        base = plan.radix
        rotations = tuple(q for q in VARIABLE if base % q == 0)
        s = prod(rotations + EXTRA)
        for q in rotations + EXTRA + RIGHT:
            for size, _, _ in WIDTHS:
                if (q - 1) % (2 * N // size):
                    continue
                root = root_of_order(q, 2 * N // size)
                for previous in ((1, 3, 9) if q in RIGHT else (1,)):
                    for beta in (root, -root):
                        data = [rng.randrange(q) for _ in range(size)]
                        response, scales = terminal(data, q, beta, base, s, previous)
                        actual = [v * k % q for v, k in zip(response, scales, strict=True)]
                        reference = ordered_cube(data, beta, q)
                        if q in RIGHT:
                            assert all((x * s * (T // q) - R * c) % q == 0
                                       for x, c in zip(actual, reference, strict=True))
                            if previous != 1:
                                assert any(x * (previous**3 - 1) % q for x in actual)
                        else:
                            actual_h = apply_h(actual, base)
                            actual_h[0] = base * actual[0] - beta * actual[-1]
                            assert all((x * (s // q) - c) % q == 0
                                       for x, c in zip(actual_h, reference, strict=True))
                        physical += 1

                    # Independent interpolation at all four roots of Y^4+1.
                    m = 4
                    omega = root_of_order(q, 2 * m)
                    x = [rng.randrange(q) for _ in range(m * size)]
                    cube = multiply(multiply(x, x), x)
                    decoded = [0] * len(x)
                    for j in range(m):
                        beta = pow(omega, 2 * j + 1, q)
                        data = [sum(x[i + k * size] * beta**k for k in range(m)) % q
                                for i in range(size)]
                        response, scales = terminal(data, q, beta, base, s, previous)
                        for i in range(len(x)):
                            k, slot = divmod(i, size)
                            decoded[i] += response[slot] * scales[slot] * pow(beta, -k, q)
                    decoded = [v * pow(m, -1, q) % q for v in decoded]
                    if q in RIGHT:
                        assert all((v * s * (T // q) - R * c) % q == 0
                                   for v, c in zip(decoded, cube, strict=True))
                    else:
                        assert all((v * (s // q) - c) % q == 0
                                   for v, c in zip(apply_h(decoded, base), cube, strict=True))
                    short += 1
                    tested += len(decoded)
    print("Physical terminals, interpolations, outputs", physical, short, tested)


@cache
def options(q):
    lines = []
    for size, raw, weights in WIDTHS:
        if (q - 1) % (2 * N // size):
            continue
        levels = 21 - (size.bit_length() - 1)
        folds = corrections(q, size) if q in SMALL else levels + 1
        fixed = 4 * levels + F(folds, 2) + 4 + F(3 * weights, size)
        fixed += F(3, 2) if q in FIXED else F(3, 4)
        if q in VARIABLE:
            fixed += F(3, size)
        else:
            fixed += 1
            if q in EXTRA:
                fixed += F(3, size) + F(2 * size - 1, 2 * size) + 1
        lines.append((fixed, F(raw, size)))
    return lines


def switches():
    # Include all crossings, even those above the cheapest terminal.
    points = {F(1), F(12, 11), F(6, 5), F(5, 4), F(2)}
    for q in FIXED + SMALL + VARIABLE:
        for (v, slope), (u, other) in combinations(options(q), 2):
            crossing = (v - u) / (other - slope)
            if 1 < crossing < 2:
                points.add(crossing)
    return sorted(points)


def price(q, w):
    return min(fixed + w * slope for fixed, slope in options(q))


def chain(plan):
    extra = {484: 11**11, 538: 269**5}[plan.d]
    log = N * arb(plan.radix).log() - arb(2 * plan.s**2 * extra).log()
    bits = int((log / arb(2).log()).floor().unique_fmpz())
    trits = int((log / arb(3).log()).floor().unique_fmpz())
    blocks, remainder = divmod(trits, BLOCK)
    prefix = (3**(remainder + 1) - 1).bit_length() - 1
    prep = (3**BLOCK - 1) // 2
    return bits, blocks, prefix + prep.bit_length() - 1, blocks + prep.bit_count() - 1


def prices(plans):
    assert arb(LOG.numerator) / LOG.denominator < arb(3).log() / arb(2).log()
    cases = {plan.d: tuple(q for q in VARIABLE if plan.radix % q == 0) for plan in plans}
    lengths = {plan.d: chain(plan) for plan in plans}
    print("Bits, blocks, other squares, other products", lengths)
    assert all(len(qs) == 5 for qs in cases.values())
    gaps, high_gaps, all_gaps, hybrid = [], [], [], []
    for w in switches():
        step = binary(w)[1]
        budget = LOG * step
        # Original pricing grants a free output scale on rotations.
        old = sum(wing(q, w, False)[0] for q in FIXED + SMALL)
        old += sum(wing(q, w, True)[0] for q in cases[484])
        old += trit_carry(w) + F(3 * (17 + len(FIXED)), 4) + 6
        fixed = sum(price(q, w) for q in FIXED + SMALL)
        trial = {d: fixed + sum(price(q, w) for q in fields) for d, fields in cases.items()}
        assert trial[484] == trial[538]
        # 22 reductions, 4 low multiply-adds, 12 scalar adds, 11 wide products.
        carry = 44 + 4 + 6 + 11 * w + group(6, 12, w) + group(12, 6, w)
        total = trial[484] + carry
        # Eight half-price shifts and five more second roots.
        charged = total + 9
        worst = fixed + sum(sorted((price(q, w) for q in VARIABLE), reverse=True)[:5])
        gaps.append((budget - total, w))
        high_gaps.append((budget - charged, w))
        all_gaps.append((budget - worst - carry - 9, w))
        print("Price", str(w), *(round(float(x), 6) for x in
              (budget, old, trial[484], carry, total, charged, 100 * (1 - total / budget))))
        if w == 1:
            assert old == F(7357, 4) and trial[484] == F(25817, 16)
        if w == 2:
            assert old == F(8139, 4) and trial[484] == F(27143, 16)
        for d, (bits, blocks, squares, products) in lengths.items():
            room = bits - squares - 2 * products - blocks * BLOCK * charged / step
            hybrid.append((room / bits, w, d))
            if w in (1, 2):
                print("Hybrid", d, w, "saving %, block slack in binary steps",
                      float(100 * room / bits), float(room / blocks))
    for label, values in (("matched", gaps), ("charged", high_gaps), ("all widths", all_gaps)):
        gap, w = min(values)
        print("Smallest margin", label, float(gap), w)
    saving, w, d = min(hybrid)
    print("Smallest hybrid saving %", float(100 * saving), w, d)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    ctx.prec = 256
    plans = (first(), second())
    transforms(plans)
    prices(plans)
