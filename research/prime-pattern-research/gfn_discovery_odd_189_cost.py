"""Price the odd 189-term square against the parity schedule at matched depths."""

from math import ceil, exp2, log, log2

from gfn_discovery_odd_189 import R, S
from gfn_discovery_odd_price import cost, REFERENCE, carry
from gfn_aligned_octet_frontier import FEE
from gfn_progression_price import EARLY


B = 81.773
YEAR = 31_557_600
FEE_SCALE = 1.25*5350/5300
EARLY_YEARS = float(EARLY)*FEE_SCALE
WINDOW_YEARS = float(FEE)*FEE_SCALE/YEAR
# Budget, arithmetic, primaries from the matched S comparison.
PANEL = ((99_215.691838, 92_593.060448, 1_600_004),
         (100_183.012247, 93_528.464946, 1_616_168))
GATE = 304/567
WORDS = 15*R*(1 << S)
RADIX = 42*7+7*27
RELAXED = 34*7+6*27
MAPS = (("radix", RADIX), ("relaxed", RELAXED), ("tensor", 403), ("ideal-tensor", 355))


def reference(wide):
    old = REFERENCE[wide]
    assert carry(11, wide) == 113*wide+45
    price = old + (2-42*wide)*(1 << 21)
    assert price == (11*(504+528+83+72*wide)+16*(71*wide+47))*(1 << 17)
    return price


def windows(k, bits):
    return ceil(exp2(bits-k-23))


def late(k, bits):
    return (windows(k, bits) - (1 << 26))*WINDOW_YEARS


def optimum(work, fee, k):
    """Minimize the continuous relaxation, then charge complete screening windows."""
    left, right = 70., B
    for _ in range(55):
        bits = (left+right)/2
        if log(2)*fee*WINDOW_YEARS*exp2(bits-k-23) < work*B/bits**2:
            left = bits
        else:
            right = bits
    # Check both neighboring window ends and the two endpoints.
    n = windows(k, right)
    candidates = [(b, windows(k, b)) for b in (70., B)]
    candidates.extend((log2(j)+k+23, j) for j in (n-1, n))
    return min((EARLY_YEARS+work*B/b+fee*WINDOW_YEARS*(j-2**26), b)
               for b, j in candidates if 70 <= b <= B)


def grid(work, fee, k):
    """Independent price using raw positions in steps of .001 bit."""
    def price(i):
        b = i/1000
        raw = 2**(b-1-k)
        late_years = max(0, ceil(raw/(1 << 22))-2**26)*.278581776*1.25**2*5350/(5300*YEAR)
        return work*B/b + EARLY_YEARS + fee*late_years
    return min(map(price, range(70_000, 81_774)))


def threshold(budget, other, changing, fee, k):
    lo, hi = .5, 1.5
    for _ in range(48):
        ratio = (lo+hi)/2
        if optimum(other+changing*ratio, fee, k)[0] < budget:
            lo = ratio
        else:
            hi = ratio
    total, bits = optimum(other+changing*hi, fee, k)
    assert abs(total-budget) < .000002
    return hi, bits


def panel(k, fees, twist):
    assert windows(21, B) == 234_858_361_249
    print("k, early, original late, new full/ideal late", k, EARLY_YEARS, late(21, B),
          late(k, B), GATE*late(k, B))
    for wide in (1, 2):
        base = reference(wide)
        lower = cost(R, S, 15, wide, "split")
        print("Wide, control, lower 15/16", wide, base, lower, cost(R, S, 16, wide, "split"))
        for name, terms in MAPS:
            price = lower + 6*terms*15*(1 << S) + twist*wide*WORDS
            print("Map, total, extra per word, arithmetic saving %", name, price,
                  round((price-lower)/WORDS, 6), round(100*(1-price/base), 6))
    for budget, arithmetic, jobs in PANEL:
        bill = budget-EARLY_YEARS-late(21, B)
        print("Original budget, jobs, fixed nonscreen, minimum 32-bit count",
              budget, jobs, bill-arithmetic, ceil(jobs*B/(.90*32)))
        for fee in fees:
            for changing in (bill, arithmetic):
                other = bill-changing
                ratio, bits = threshold(budget, other, changing, fee, k)
                count = ceil(jobs*B/bits)
                print("Fee, all scale, tie ratio/bits/jobs", fee, other == 0,
                      round(ratio, 8), round(bits, 6), count)
                for wide in (1, 2):
                    base = reference(wide)
                    lower = cost(R, S, 15, wide, "split")
                    extra = (base*ratio-lower)/WORDS
                    cutoff = (extra-twist*wide)*R/6
                    print("Wide, allowed extra per word, constants per direction", wide,
                          round(extra, 6), round(cutoff, 6))
                    amounts = {"free15": lower, "free16": cost(R, S, 16, wide, "split")}
                    for name, terms in MAPS:
                        amounts[name] = lower+6*terms*15*(1 << S)+twist*wide*WORDS
                    for name, amount in amounts.items():
                        work = other+changing*amount/base
                        fixed = EARLY_YEARS+work+fee*late(k, B)
                        best, depth = optimum(work, fee, k)
                        check = grid(work, fee, k)
                        assert -.000002 < check-best < .001
                        print(name, "fixed gap, optimized gap, bits, saving %", round(fixed-budget, 3),
                              round(best-budget, 3), round(depth, 6), round(100*(1-best/budget), 5))


def assembly_limit(k):
    """Give the 355-constant estimate a free twist. Find the break-even join count."""
    wide = 2
    amount = cost(R, S, 15, wide, "split")+6*355*15*(1 << S)
    ratio = amount/reference(wide)
    seed_work = 101*22+16+97*25
    floor = seed_work+5350
    for budget, arithmetic, jobs in PANEL:
        bill = budget-EARLY_YEARS-late(21, B)
        for changing in (bill, arithmetic):
            work = bill-changing*(1-ratio)

            def scenario(products):
                return optimum(work, GATE*products/15364, k)

            left, right = 1, 17705
            while left+1 < right:
                mid = (left+right)//2
                if scenario(mid)[0] < budget:
                    left = mid
                else:
                    right = mid
            assert scenario(left)[0] < budget <= scenario(right)[0]
            print("k, quota, all scale, max cheaper join", k, jobs, changing == bill, left)
            if k == 16:
                total, depth = scenario(15364)
                print("Unit compatible fee, gap and depth", round(total-budget, 6), round(depth, 6))
                continue
            for products in (floor, 15968, 17705):
                total, bits = scenario(products)
                quota = ceil(jobs*B/bits)
                proof_charge = quota*49608*.011020750/YEAR
                print("Products, gap, depth, quota, supplementary terminal years", products,
                      round(total-budget, 6), round(bits, 6), quota, round(proof_charge, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable price checks")
    panel(16, (1., GATE), twist=1)
    panel(15, (1., GATE, GATE*17705/15364), twist=0)
    assembly_limit(15)
    assembly_limit(16)
