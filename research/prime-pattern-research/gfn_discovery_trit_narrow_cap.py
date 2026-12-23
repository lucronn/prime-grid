"""Upper bounds on arithmetic savings from changing the twelve nonrotation primes."""

from fractions import Fraction as F
from functools import cache
from math import isqrt, prod

from flint import arb, ctx, fmpz

from gfn_discovery_trit_narrow import FIXED, LIMIT, LOW, N, RATIO, VARIABLE
from gfn_discovery_trit_narrow_price import binary, fold, trit_carry, weighted, wing
from gfn_discovery_trits_check import height_limit
from structure import progression_primes


def minimum_folds(q, depth, inverse):
    # Relax every corrected plain arm to its best centered power-of-two fold.
    # Also allow an ordinary alternating schedule within its original bank.
    entry = (3*q+1)//2 if inverse else q
    states = {0: entry}
    for _ in range(depth-2 if inverse else depth):
        after = {}
        for count, m in states.items():
            weight = weighted(q, m)
            for cost, value in ((count, m), (count+1, best_fold(q, m))):
                y = weight+value
                if y < LIMIT:
                    after[cost] = min(after.get(cost, LIMIT), y)
        states = after
    return min(states, default=100)+2*int(inverse)


@cache
def best_fold(q, m):
    return min(fold(q, m, 1 << b) for b in range(1, 32))


@cache
def offers(q):
    result = []
    for size, raw, weights in ((2, 4, 1), (4, 14, 2), (8, 52, 6)):
        if (q-1) % (2*N//size):
            continue
        depth = 21-(size.bit_length()-1)
        count = sum(minimum_folds(q, depth, inv) for inv in (False, True))
        if q >= min(VARIABLE):
            count = min(count, depth+1)
        # Fee .5, three-sum mix, second final root. Prefixes are separate.
        ordinary = 4*depth+F(count, 2)+4+F(3*weights, size)+F(3, 4)+1
        result.append((ordinary, F(raw, size)))
    return result


def frontier(prices):
    # With k distinct fields and cost at most c, keep only a volume record.
    best = [{0: 1}]+[{} for _ in range(12)]
    for q, cost in prices:
        for k in range(12, 0, -1):
            target = best[k]
            for prior, volume in best[k-1].items():
                new = prior+cost
                target[new] = max(target.get(new, 0), volume*q)
            high = 0
            for key in sorted(target):
                if target[key] <= high:
                    del target[key]
                else:
                    high = target[key]
    return best[12]


def dual(prices, threshold, scale):
    # Independent relaxation. For lambda>0, the 12 smallest adjusted prices
    # lower-bound every admissible selection even without tracking its cost.
    candidates = []
    logs = {q: arb(q).log()/arb(2).log() for q, _ in prices}
    target = arb(threshold).log()/arb(2).log()
    for j in range(1, 65):
        slope = arb(j)/4
        costs = sorted(arb(c)/scale-slope*logs[q] for q, c in prices)
        assert all(x <= y for x, y in zip(costs, costs[1:]))
        candidates.append(sum(costs[:12])+slope*target)
    return max(candidates)


def main():
    ctx.prec = 192
    fields = progression_primes(N//4, max(FIXED))
    assert fields == [q for q in range(1+N//4, max(FIXED)+1, N//4) if fmpz(q).is_prime()]
    minimum = (LOW+prod(VARIABLE[:5])-1)//prod(VARIABLE[:5])
    assert minimum == 344
    upper = isqrt(height_limit()-1)+1
    limits = (15*N*minimum*LOW**2, (15*N*upper*prod(FIXED))//RATIO)
    print("Fields, minimum multiplier, log2 cutoffs", len(fields), minimum,
          *(float(arb(t).log()/arb(2).log()) for t in limits))
    for w in (F(1), F(6, 5), F(5, 4), F(2)):
        scale = 8*w.denominator
        prices = []
        for q in fields:
            cost = scale*min(fixed+w*wide for fixed, wide in offers(q))
            assert cost.denominator == 1
            prices.append((q, int(cost)))
        curve = frontier(prices)
        fixed = trit_carry(w)+5*wing(0, w, True, relaxed=True)[0]+6*F(37, 16)
        short = binary(w)[1]
        budget = arb(3).log()/arb(2).log()*short.numerator/short.denominator
        for threshold in limits:
            cost = min(k for k, value in curve.items() if value > threshold)
            check = dual(prices, threshold, scale)
            assert check*scale <= cost
            floor = fixed+F(cost, scale)
            percent = 100*(1-arb(floor.numerator)/floor.denominator/budget)
            print("w, number of prices, field cost, dual floor, total floor, saving % <=",
                  w, len(curve), cost/scale, check.str(9), float(floor), percent.str(9))
    print("Fold cache", best_fold.cache_info())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
