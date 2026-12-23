"""Check accumulator feasibility, available bases and matched cost sensitivities."""

from functools import cache
from math import gcd, isqrt, log, log2, prod

from flint import arb, ctx

from gfn_discovery_odd_price import CAPS, REFERENCE, cost, minimum_fields, stock


TARGETS = ((1_562_267, 112_524.691365), (1_578_064, 113_642.000729))
VARIABLE = 1858.074102
DEPTH = 80+log2(13)


def terminal_cap(r, signed):
    """Largest odd p passing the centered z^0 row range test."""
    if signed:
        return 2*isqrt((2**63-1)//(2*r-1))+1
    return 2*isqrt((2**64-1)//(4*r-3))+1


def corner_checks():
    for r in range(3, 191, 2):
        for signed in (False, True):
            p = terminal_cap(r, signed)
            for size in (p//2, p//2+1):
                pos = [size]*r
                neg = [0]+[size]*(r//2)+[-size]*(r//2)
                hi = pos[0]**2+2*sum(pos[j]*pos[-j] for j in range(1, r))
                lo = neg[0]**2+2*sum(neg[j]*neg[-j] for j in range(1, r))
                assert (hi, lo) == ((2*r-1)*size**2, -(2*r-2)*size**2)
                ok = hi < 2**63 if signed else hi-lo < 2**64
                assert ok == (size == p//2)


@cache
def strip(r, k):
    """Unrestricted odd power root v. Retain even v and multiples of three."""
    with ctx.workprec(max(192, 128+(333_192_839 >> k)//r)):
        lower = 99_999_999*arb(10).log()/arb(2).log()
        bounds = (lower, arb(333_192_839))
        out = []
        for u in range(1, r):
            if gcd(u, r) > 1:
                continue
            ends = []
            for height in bounds:
                x = ((height/(1 << k)-u)*arb(2).log()/r).exp()
                end = x.ceil().unique_fmpz()
                assert end is not None
                ends.append(int(end))
            if ends[0] < ends[1]:
                out.append((u, *ends))
        return out


def capacity(r, s, k, q):
    """Require 2^s (r+t-1) 2^(floor(2b/r)-1) v^(2^(k-s+1)) < Q."""
    total = 0
    for u, first, stop in strip(r, k):
        power, t = divmod(u << (k-s+1), r)
        threshold = (q-1)//((r+t-1) << (s+power-1))
        root = threshold
        for _ in range(k-s+1):
            root = isqrt(root)
        if k-s <= 10:
            exponent = 2 << (k-s)
            assert root**exponent <= threshold < (root+1)**exponent
        total += max(0, min(stop, root+1)-first)
    return total


def supply(r, s, f, cap, jobs):
    fields = stock(s, cap)[:f]
    if len(fields) < f:
        return None
    q = prod(fields)
    for k in range(28, s-1, -1):
        count = capacity(r, s, k, q)
        if count >= jobs:
            return k, count
    return None


def sensitivity(ratio, k, budget, fee):
    work = (budget-VARIABLE)*ratio
    late = VARIABLE*fee*2**(23-k)

    def total(bits):
        return work*DEPTH/bits + late*2**(bits-DEPTH)

    lo, hi = 70., DEPTH
    for _ in range(56):
        mid = (lo+hi)/2
        if log(2)*late*2**(mid-DEPTH) < work*DEPTH/mid**2:
            lo = mid
        else:
            hi = mid
    depth = (lo+hi)/2
    assert total(depth) <= min(total(DEPTH), total(70))+1e-6
    return total(DEPTH), total(depth), depth


def contenders():
    for i, cap in enumerate(CAPS):
        for r in range(3, 191, 2):
            for s in range(15, 29):
                f = minimum_fields(r, s, cap, False)
                if not f:
                    continue
                while f <= len(stock(s, cap)):
                    ratios = tuple(cost(r, s, f, wide, "school")/base for wide, base in REFERENCE.items())
                    if min(ratios) >= 1:
                        break
                    yield i, r, s, f, ratios
                    f += 1


def layouts():
    for i, r, s, f, ratios in contenders():
        cap = CAPS[i]
        caps = [cap, min(cap, terminal_cap(r, False)), min(cap, terminal_cap(r, True))]
        affordable = [supply(r, s, f, limit, TARGETS[0][0]) for limit in caps]
        print("Cap row r s f, gains, highest k unrestricted/offset/signed", i, r, s, f,
              [round(100*(1-x), 5) for x in ratios], [pair and pair[0] for pair in affordable])
        if affordable[1]:
            for jobs, budget in TARGETS:
                qty = supply(r, s, f, caps[1], jobs)
                if qty:
                    yield i, r, s, f, *qty, budget, ratios


def main():
    corner_checks()
    eligible = list(layouts())
    for i in range(len(CAPS)):
        for jobs, budget in TARGETS:
            subset = [row for row in eligible if row[0] == i and row[-2] == budget]
            dual = [row for row in subset if max(row[-1]) < 1]
            if not subset:
                continue
            print("Cap row, jobs, any/both gains at offset cap", i, jobs, len(subset), len(dual))
            for _, r, s, f, k, count, _, ratios in dual:
                print("Both r s f k, raw supply, change at fee 1, .5, .25", r, s, f, k, count,
                      [[round(sensitivity(ratio, k, budget, fee)[0]-budget, 3)
                        for fee in (1, .5, .25)] for ratio in ratios])
            for wide in (1, 2):
                panel = [row for row in subset if row[-1][wide-1] < 1]
                for factor in (1., .5, .25):
                    if not panel:
                        continue
                    best = []
                    for _, r, s, f, k, count, _, ratios in panel:
                        price, optimum, bits = sensitivity(ratios[wide-1], k, budget, factor)
                        best.append((optimum, price, bits, r, s, f, k))
                    optimum, _, bits, r, s, f, k = min(best)
                    print("Wide, fee, best fixed gap, best variable gap, bits, r,s,f,k", wide, factor,
                          round(min(row[1] for row in best)-budget, 4), round(optimum-budget, 4),
                          round(bits, 6), r, s, f, k)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    main()
