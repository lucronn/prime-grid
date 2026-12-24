"""Exact depth-mixture bounds and adaptive finite counterexamples."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import product


FEES = (0, 3, 5, 7, 8)
PRICES = (1, 1, 100, 100)


def optimum(shallow, prices, budget, *, mixed):
    deep = 1-(1-shallow)**2
    pass_rate = shallow/deep

    @lru_cache(None)
    def value(rows, screened, money, locked):
        best = F(0)
        for i, (cost, level) in enumerate(rows):
            if i and rows[i-1] == (cost, level):
                continue
            rest = rows[:i]+rows[i+1:]
            if cost <= money and (locked is None or locked == level):
                next_lock = None if mixed else level
                future = value(rest, screened, money-cost, next_lock)
                chance = deep if level else shallow
                best = max(best, chance+(1-chance)*future)
            if level:
                continue
            remaining = money-(FEES[screened+1]-FEES[screened])
            if remaining >= 0:
                live = tuple(sorted(rest+((cost, 1),)))
                passed = value(live, screened+1, remaining, locked)
                failed = value(rest, screened+1, remaining, locked)
                best = max(best, pass_rate*passed+(1-pass_rate)*failed)
        return best

    return value(tuple((p, 0) for p in prices), 0, budget, None)


def band_fee(rows):
    """Concave variable charge and a two-unit activation fee."""
    return 2+rows-rows**2/32 if rows else 0


def check_bound():
    tests = 0
    for shallow in range(17):
        for deep in range(17-shallow):
            hazard = shallow+2*deep
            if not hazard:
                continue
            for primary in (F(1, 5), F(1), F(10)):
                cost = primary*(shallow+deep)+band_fee(F(deep))
                alternatives = [primary*hazard,
                                primary*hazard/2+band_fee(min(F(16), F(hazard, 2)))]
                weighted = (shallow*alternatives[0]+2*deep*alternatives[1])/hazard
                assert cost >= weighted >= min(alternatives)
                tests += 1
    # Enter another independent row only if the first one failed.
    # The second draw is always available. The charge is for the total count.
    pass_rate = F(1, 2)
    expected_count = 2-pass_rate
    actual = pass_rate*band_fee(F(1))+(1-pass_rate)*band_fee(F(2))
    assert actual < band_fee(expected_count)
    print("Count checks, adaptive charge, fee at mean",
          tests, actual, band_fee(expected_count))


def arithmetic(spans, length, twos):
    fast = F("5.386190571241010")*F(11_894_915_517, 12_102_613_775)
    fast *= F(5_902_312_256, 5_929_925_049)
    mixed = (spans-2*twos)*1_047_024
    plain = (twos << 21)-1
    covered = (2*twos-1)*1_048_234
    cost = mixed*fast+(length-plain-mixed)*F("5.451383687508")
    cost += covered*F("5.350468649519841")+(plain-covered)*F("5.423939039535")
    return cost*F(492_295_285_250, 489_359_784_594)


def boundaries(spans, twos):
    mixed = spans+1-2*twos
    checks = mixed*57_710_212_359+(316-mixed)*51_766_796_169
    checks += 58_055_970_836 if spans == 316 else 103_611_866_721
    plain = 683*(317-mixed)+516*(spans-316)
    draws = 662*mixed+plain
    exits = mixed-1+663+plain
    return (draws*F("34.324597")+(draws+spans+1)*F("12.853344")
            +(spans+1)*F("160.2131")+2*exits+F(checks, 10**6))


def windows(tick):
    lo, hi = 0, 1 << 39
    target = 1 << (tick-736)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**16 >= target:
            hi = mid
        else:
            lo = mid
    assert (hi-1)**16 < target <= hi**16
    return hi


def price_spread():
    spans = (316, 317)
    heights = (332_192_594, 333_190_935)
    twos = range(2, 27, 4)
    rates = [arithmetic(*args) for args in product(spans, heights, twos)]
    checkpoints = [boundaries(*args) for args in product(spans, twos)]
    spread = max(rates)-min(rates)+max(checkpoints)-min(checkpoints)
    print("Arithmetic, checkpoint and total spread in ms",
          float(max(rates)-min(rates)), float(max(checkpoints)-min(checkpoints)), float(spread))
    start = 82*16
    rows = 2_000_000
    print("Fluid 82-bit stock", float(F(4_093_353*40, 82)))
    thresholds = []
    for tick in range(start+1, 85*16+1):
        complete = (windows(tick)-windows(tick-1))//64
        fixed = complete*F("353.919623")
        change = F(start, tick-1)-F(start, tick)
        thresholds.append(fixed/(rows*change))
        assert fixed > rows*change*spread
        if tick == start+1:
            print("First step batches, fixed fee ms, dispersion cost ms",
                  complete, float(fixed), float(rows*change*spread))
    assert min(thresholds) == thresholds[0]
    print("Bands, minimum allowed spread ms, first excluded cohort",
          len(thresholds), float(min(thresholds)), 1+int(rows*min(thresholds)/spread))
    print("Setup-free spread ceiling at 2M, T4-years",
          float(rows*spread*F(3, 85)/4/31_557_600_000))
    # The first two terms of 2 atanh(1/3) certify log(2) > .69.
    assert F(2, 3)+F(2, 81) > F(".69")
    per_group = rows*spread*64/(82*F(".69")*2**36)
    assert per_group < F("353.919623")
    print("Any window, one group, residual ms", float(per_group), float(per_group/4))


def check_fluid():
    # Four units of initial mass, r = 1, 2/3 or 1/2. At each depth
    # a unit at price c contributes r*c to the primary bill.
    retention = (F(1), F(2, 3), F(1, 2))
    cases = 0
    for prices in ((1, 1, 1, 1), (1, 1, 100, 100)):
        n = len(prices)
        dispersion = max(prices)-min(prices)
        for fee in (F(0), F(1), F(150)):
            def charge(q):
                return fee+5*q if q else 0

            uniform = [sum(prices)*r+j*charge(F(1)) for j, r in enumerate(retention)]
            for depths in product(range(3), repeat=n):
                fractions = [F(sum(j >= level for j in depths), n) for level in (1, 2)]
                primary = sum(p*retention[j] for p, j in zip(prices, depths))
                total = primary+sum(charge(q) for q in fractions)
                mix = sum(uniform[j] for j in depths)/n
                difference = sum((retention[j]-retention[j+1])*q*(1-q)
                                 for j, q in enumerate(fractions))
                surplus = sum(charge(q)-q*charge(F(1)) for q in fractions)
                assert mix-total <= n*dispersion*difference-surplus
                if fee >= n*dispersion*max(a-b for a, b in zip(retention, retention[1:])):
                    assert total >= min(uniform)
                cases += 1
    print("Fluid checks", cases)


def main():
    check_bound()
    gains = 0
    for shallow in (F(1, 4), F(3, 16), F(1, 2**22)):
        deep = 1-(1-shallow)**2
        pass_rate = shallow/deep
        expensive = deep*(1-(1-pass_rate)**2)
        policy = 1-(1-expensive)*(1-shallow)**2
        uniform = optimum(shallow, PRICES, 107, mixed=False)
        best = optimum(shallow, PRICES, 107, mixed=True)
        assert best >= max(uniform, policy)
        gains += policy > uniform
        print("Shallow, uniform, proposed, unrestricted", shallow, uniform, policy, best)
    assert gains > 0
    for budget in range(103, 111):
        values = [optimum(F(3, 16), PRICES, budget, mixed=m) for m in (False, True)]
        print("Budget, uniform, unrestricted", budget, *values)
    flat = [optimum(F(3, 16), (1,)*4, 4, mixed=m) for m in (False, True)]
    assert flat[0] == flat[1] == 1-F(13, 16)**4
    print("Flat prices", *flat)
    for budget in (14, 15, 16):
        uniform, mixed = [optimum(F(3, 16), (4,)*4, budget, mixed=m) for m in (False, True)]
        print("Flat price four, budget, uniform, unrestricted", budget, uniform, mixed)
        assert (uniform >= F(1, 2)) == (budget >= 16)
        assert (mixed >= F(1, 2)) == (budget >= 15)
    price_spread()
    check_fluid()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
