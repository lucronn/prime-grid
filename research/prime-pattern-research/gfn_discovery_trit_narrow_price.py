"""Replay the cubic bound with a generating function, then price the narrow fields."""

from fractions import Fraction as F
from functools import cache
from math import factorial, prod
from random import Random

from flint import arb, arb_series, ctx

from gfn_discovery_trit_narrow import EXTRA, FIXED, LIMIT, N, R, RIGHT, SMALL
from gfn_discovery_parity_grid import VARIABLE
from gfn_discovery_trits import first, second
from gfn_discovery_trits_price import divide, ordered_cube, root_of_order, split_cube


def independent_risk(n, m, cap, square, repeat):
    # Unordered sets of components. Mark half the number of vertices.
    triples = (n-1)*(n-2)//6
    v = arb(8)/27
    free = n*v+3*m
    terms = [0, (v**3+arb(9*m)/(n-2))/2]
    for r in range(2, m+1):
        matchings = factorial(6*r)//(2**(3*r)*factorial(3*r))
        terms.append(matchings*free**(r+1)/(factorial(2*r)*(36*triples)**r))
    coeff = arb_series(terms, prec=m+1).exp()[m]*factorial(2*m)
    states = N + 683
    distinct = states*n*coeff*(arb(36*triples)/(arb("4.3")*n)**2)**m
    mu = arb(n)/8192
    bins = states*(cap-mu).exp()*(mu/cap)**cap
    assert (repeat-1)**2 >= 18*56*n
    assert (square-2)**2 >= 56*(F(n, 4)+F(4*(square-2), 3))
    risk = bins+distinct+4*states*n*arb(-56).exp()
    h = 1+(mu+cap)/2
    ratio = arb("4.3")+(repeat+3*h*square+4*h*h)/n
    assert risk < arb("2e-11") and ratio < arb("7.5")
    print("EGF upper moment, ratio, risk", coeff.str(11), ratio.str(11), risk.str(11))


def fold(q, magnitude, unit):
    """Exact maximum on the closed symmetric interval. Include negative ties."""
    half = unit//2
    j = (magnitude+half)//unit
    if not j:
        return magnitude
    return max(half, half+(j-1)*(unit-q), half+j*(q-unit), magnitude-j*q)


def clipped(q, magnitude, unit):
    """Independent enumeration of both endpoints of every nonempty bin."""
    peak = 0
    for j in range(-LIMIT//unit, LIMIT//unit+1):
        low = max(-magnitude, j*unit-unit//2)
        high = min(magnitude, j*unit+unit//2-1)
        if low <= high:
            for x in (low, high):
                assert (x+unit//2)//unit == j
                peak = max(peak, abs(x-j*q))
    return peak


def weighted(q, magnitude):
    return (q*LIMIT+magnitude*(q//2))//R


def schedule(q, unit, levels, inverse):
    # Grant centered terminal returns and the opposite-type inverse joins.
    # The first inverse join combines outputs of the same type.
    start = q
    if inverse:
        assert 2*max(weighted(q, q), fold(q, q, unit)) <= (3*q+1)//2
        start = (3*q+1)//2
    states = {0: (start, "C" if inverse else "")}
    for _ in range(levels-2 if inverse else levels):
        following = {}
        for cost, (m, path) in states.items():
            plain = fold(q, m, unit)
            assert plain == clipped(q, m, unit)
            for price, arm, tag in ((0, m, "s"), (1, plain, "C")):
                y = arm+weighted(q, m)
                if y < LIMIT:
                    key = cost+price
                    following[key] = min(following.get(key, (LIMIT, "")), (y, path+tag))
        states = following
    for cost, (peak, path) in sorted(states.items()):
        if not inverse:
            return cost, path
        if clipped(q, peak, unit) <= q:
            return cost+2, path+"C"
    raise ArithmeticError((q, unit, levels))


@cache
def corrections(q, size):
    levels = 21-(size.bit_length()-1)
    unit = R//(16 if q in SMALL[:2] else 8)
    forward, first_path = schedule(q, unit, levels, False)
    inverse, second_path = schedule(q, unit, levels, True)
    assert len(first_path) == len(second_path) == levels
    print("q, terminal, folds, forward/inverse", q, size, forward+inverse, first_path, second_path)
    return forward+inverse


def terminal_checks(plans):
    rng = Random(20261223152)
    tested = 0
    for q in SMALL + FIXED + tuple(q for q in VARIABLE if any(p.radix % q == 0 for p in plans)):
        for size in (2, 4, 8):
            order = 2*N//size
            if (q-1) % order:
                continue
            beta = root_of_order(q, order)
            for root in (beta, -beta):
                for plan in plans:
                    base = plan.radix
                    x = [rng.randrange(q) for _ in range(size)]
                    expected = ordered_cube(x, root, q)
                    # Preweighting by B^i is needed on nonrotation S rows only.
                    if q in EXTRA:
                        z = [y*pow(base, i, q) % q for i, y in enumerate(x)]
                        twist = root*pow(base, -size, q) % q
                        raw, _ = split_cube(z, twist, q)
                        assert raw == [y*pow(base, i, q) % q for i, y in enumerate(expected)]
                        assert split_cube(z, root, q)[0] != raw
                    actual, _ = split_cube(x, root, q)
                    assert actual == expected and split_cube(x, -root, q)[0] != expected
                    if q in EXTRA or base % q == 0:
                        divide(actual, base, root, q)
                    tested += 1
    print("Terminal checks", tested)


def group(rows, length, w):
    # Two direct columns versus a shared product and two operand adds per row.
    pair = min(2*rows*w, (rows+1)*w+rows)
    return (length//2)*pair+(length%2)*rows*w


def binary(w):
    transform = 11*(1099+72*w)/16+198
    legacy = 47+min(108*w, 71*w+44)
    # Six rows share the v pairs between one residual dot and five outputs.
    short = 53+19*w+group(6, 12, w)+group(5, 2, w)
    return transform+legacy, transform+short


def trit_carry(w):
    outside = 58+2+10*F(1, 2)+7*w
    return outside + group(6, 11, w)+6*w+group(11, 6, w)+group(6, 3, w)


def wing(q, w, rotation, relaxed=False):
    options = []
    for size, raw, weights in ((2, 4, 1), (4, 14, 2), (8, 52, 6)):
        if not relaxed and (q-1) % (2*N//size):
            continue
        levels = 21-(size.bit_length()-1)
        count = corrections(q, size) if q in SMALL else levels+1
        cost = 4*levels+F(count, 2)+4+(w*raw+3*weights)/size
        if rotation:
            cost += F(3, size)
        else:
            cost += 1  # second final root replaces one plain fold on half the words
            if q in EXTRA:
                cost += F(3, size)+F(2*size-1, 2*size)
            else:
                assert q in RIGHT
        options.append((cost, size))
    return min(options)


def prices(plans):
    log = arb(3).log()/arb(2).log()
    cases = [tuple(q for q in VARIABLE if plan.radix % q == 0) for plan in plans]
    assert all(len(case) == 5 for case in cases)
    # The binary short control is affine between the 6- and 5-row switches.
    for w in (F(1), F(44, 37), F(6, 5), F(5, 4), F(2)):
        old, short = binary(w)
        budget = log*short.numerator/short.denominator
        legacy = log*old.numerator/old.denominator
        carry = trit_carry(w)
        common = sum(wing(q, w, False)[0] for q in FIXED+SMALL)
        for case, label in zip(cases, ("484", "538"), strict=True):
            wings = common + sum(wing(q, w, True)[0] for q in case)
            assert sum(1 for q in case if (q-1) % (N//2) == 0) == 3
            narrow = wings+carry+F(3*17, 4)
            mixed = narrow+F(3*len(FIXED), 4)+len(EXTRA)
            wide = narrow+F(3*17, 4)
            if label == "484":
                print("w, binary legacy/short, carry, wings, three/wide/mixed",
                      str(w), *(round(float(x), 6) for x in
                                (legacy, budget, carry, wings, narrow, wide, mixed)))
            assert mixed.numerator > budget*mixed.denominator
            with_folds = narrow+len(EXTRA)
            assert with_folds.numerator > budget*with_folds.denominator
        # Optimistically grant all five rotations every terminal width.
        cheapest = common+5*wing(0, w, True, relaxed=True)[0]+carry
        floor = cheapest+F(3*(17+len(FIXED)), 4)+len(EXTRA)
        gap = arb(floor.numerator)/floor.denominator-budget
        assert gap > 0
        print("  Free rotation widths, mixed deficit", gap.str(10))
    # Sanity check on partner arithmetic. Both controls have the same prices.
    assert trit_carry(F(1)) == 228 and trit_carry(F(2)) == 340


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    ctx.prec = 224
    ctx.cap = 60
    independent_risk(N, 53, 440, 5496, 45979)
    independent_risk(N//2, 50, 278, 3909, 32512)
    plans = (first(), second())
    terminal_checks(plans)
    prices(plans)
