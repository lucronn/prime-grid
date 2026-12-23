"""Reprice the thirteen-field mixed-radix proposal under explicit cost assumptions."""

from math import ceil, prod

from gfn_discovery_odd_189_cost import EARLY_YEARS, WINDOW_YEARS, YEAR, grid, optimum, reference
from gfn_discovery_smooth_hermite import group_cost
from gfn_discovery_smooth_quadratic_cost import (
    BASE, CONTROL, GROUP, H, OLD, R, SCALE, WORK, Count,
)
from gfn_discovery_smooth_twist import HALF, HEIGHT, K, PRIMARY, RATES, late_bill


FIRST, SECOND = 7, 6
F = FIRST+SECOND
PAIR = FIRST*H*((R-1)//2)
DIVISION = Count(FIRST*H+3*PAIR, 3*PAIR)
SETUP = .349272920/(64*YEAR*WINDOW_YEARS)
KEYS = 6907/5350


def price(wide, fee, folded=True, weights=1, restore=False):
    """Count complete squares, separating outer links, signed maps and carry."""
    pairs = sum(R-R//q for q in GROUP)
    signs = pairs-R+1
    common = 2*(pairs+signs)+(1 << len(GROUP))+5*((R-1)//2)
    dc = 2*sum(R//q for q in GROUP) if folded else pairs
    maps = group_cost(GROUP, ("fifth",), True, fee)+Count(95 if restore else 0, dc)
    odd = (2*maps.cost(fee)+fee*common)*F*H
    # Pair products, reciprocal dots, rectangles, two projections, six
    # radix products, six direct outputs and a common correction pair.
    carry = wide*(6+7+6*4+7*4+2+12+14)+50+fee*(12+6*6+7*6+13*2)
    field = (7*2+1)/2+2+wide+3*weights+fee*4
    return odd+R*H*(carry+F*field)+DIVISION.cost(fee)


def witness_price():
    powers = []
    for p in (3, 5, 7):
        n = p
        while n < 1 << 42:
            n *= p
        powers.append(n)
    w = prod(powers)
    u = w//105
    assert w.bit_length() < 1 << K and u.bit_length()*2 < 1 << K
    lengths = [a.bit_length()+a.bit_count()-2 for a in (w, *(w//r for r in powers))]
    mixed, plain = map(float, RATES)
    tail = (1 << K)-1
    primary = HEIGHT-w.bit_length()
    increment = (primary-tail-330_727_760+3*sum(lengths))*mixed+(tail-2_097_151)*plain
    print("Proof powers, W and U bits, terminals, primary bound", powers, w.bit_length(),
          u.bit_length(), lengths, primary)
    return PRIMARY*increment/(1000*YEAR)


def comparison(wide, fee, amount, extra=0, early=1, late=1, unfused=False):
    control = reference(wide)-11*CONTROL+fee*CONTROL*(88+36*11)
    if unfused:
        control += 3.5*fee*11*CONTROL
    delta = (WORK+extra)*amount/control-WORK
    work = (BASE+delta)*SCALE
    total, bits = optimum(work, late, K)
    fixed = delta+late*float(late_bill(4*HALF))-float(late_bill(HALF))
    shift = (early-1)*EARLY_YEARS
    return fixed+shift, total+shift-OLD, bits, work


def crossing(amount, extra, early):
    lo, hi = .25, 8.
    for _ in range(46):
        mid = (lo+hi)/2
        if comparison(2, .5, amount, extra, early, mid)[1] < 0:
            lo = mid
        else:
            hi = mid
    assert abs(comparison(2, .5, amount, extra, early, hi)[1]) < 1e-6
    return hi


def show(name, result):
    fixed, best, bits, _ = result
    print(name, "fixed, optimized, depth", round(fixed, 3), round(best, 3), round(bits, 6))


def weighted_comparison(cost):
    words = R*H*F
    for fee in (.5, .25):
        for wide in (2, 1):
            # The original shifted binary stages plus separate weight cost 42
            # per quartet. The nine constants now cover all the output weights.
            previous = price(wide, fee, restore=True)
            for folds in (7, 3):
                amount = previous-words*(42-9*3-folds)/4
                row = comparison(wide, fee, amount, cost, KEYS, KEYS+SETUP)
                show(("Folds, wide, sum, price", folds, wide, fee, amount), row)
                if folds != 3 or (wide, fee) != (2, .5):
                    continue
                _, gap, bits, work = row
                assert amount == 2_536_858_534
                assert abs(grid(work, KEYS+SETUP, K)+(KEYS-1)*EARLY_YEARS-OLD-gap) < .001
                print("Optimized total, savings %, speedup, late crossover", OLD+gap,
                      -100*gap/OLD, OLD/(OLD+gap), crossing(amount, cost, KEYS))
                print("Primaries and projected supplies at optimized depth", ceil(PRIMARY*80.773/bits),
                      4_634_394*28.8/bits, 5_006_526*28.8/bits)
                for extra in (1, 3, 6, 7):
                    show(("Extra sums/word", extra),
                         comparison(wide, fee, amount+words*extra*fee, cost, KEYS, KEYS+SETUP))


def report():
    cost = witness_price()
    print("Extra at old rates, early, setup multiple, old optimized", cost, EARLY_YEARS, SETUP, OLD)
    assert price(2, .5, False) == 2_691_037_546
    assert price(2, .5) == 2_609_441_434
    for fee in (.5, .25):
        for wide in (2, 1):
            print("Wide, sum price", wide, fee)
            show("Old outer DC", comparison(wide, fee, price(wide, fee, False)))
            amount = price(wide, fee)
            show("Folded DC", comparison(wide, fee, amount))
            strict = price(wide, fee, restore=True)
            print("Folded, restored prices", amount, strict)
            show("Longer primary and key ratio", comparison(wide, fee, strict, cost, KEYS, KEYS))
            show("Also setup", comparison(wide, fee, strict, cost, KEYS, KEYS+SETUP))
            show("Also second weight", comparison(wide, fee, price(wide, fee, weights=2, restore=True),
                                                   cost, KEYS, KEYS+SETUP))
            show("Unfused control", comparison(wide, fee, strict, cost, KEYS, KEYS+SETUP, True))

    amount = price(2, .5)
    strict = price(2, .5, restore=True)
    print("Late break-even, restored, longer, longer and early", crossing(amount, 0, 1),
          crossing(strict, 0, 1), crossing(strict, cost, 1), crossing(strict, cost, KEYS))
    for multiplier in (1, KEYS, 7502/5350, 14898/12157):
        show(("Late only", multiplier), comparison(2, .5, amount, late=multiplier))
        show(("Longer and restored", multiplier), comparison(2, .5, strict, cost, multiplier, multiplier))
    scenario = comparison(2, .5, strict, cost, KEYS, KEYS+SETUP)
    best, bits, work = scenario[1:]
    check = grid(work, KEYS+SETUP, K)+(KEYS-1)*EARLY_YEARS-OLD
    assert abs(check-best) < .001
    print("Independent depth scan, estimated primaries, 31 and all supply", check,
          ceil(PRIMARY*80.773/bits), 4_634_394*28.8/bits, 5_006_526*28.8/bits)
    weighted_comparison(cost)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable price checks")
    report()
