"""Exposure of a local grid ranking to keys sharing both chosen pivots."""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from math import comb, gcd

from flint import arb, ctx
import numpy as np

from gfn_discovery_channels import K, POOL, factor
from gfn_shift_four import ENDS, SIZE, axis, census, grid


CAP = 16_384
NO_PAIR = 3_600_001
CLIQUES = 388_743
OUTLIERS, EXPOSURE = 14_007, 1_113_901_827
UNSPLIT, ALL_EXPOSURE = 1_652, 1_654_031_343
ORDER = 17


def degree_table(left, right, live):
    """Count every 40-bit survivor occurrence, including duplicate representations."""
    degree = np.zeros((2, SIZE), dtype=np.int64)
    valid = np.zeros((SIZE, SIZE), dtype=bool)
    right = np.array(right, dtype='<u8')
    for index, x in enumerate(left):
        values = x*right
        indices = np.minimum(live.searchsorted(values), len(live)-1)
        valid[index] = live[indices] == values
    degree[0] = valid.sum(axis=1)
    degree[1] = valid.sum(axis=0)
    assert degree[0].sum() == degree[1].sum() >= len(live)
    print("Live representations, largest row and column", degree[0].sum(), *degree.max(axis=1))
    return valid, degree.ravel().tolist()


def inventory():
    left, left_parts = axis(237377, 247389)
    right, right_parts = axis(219468, 228725)
    live = census(left, right)[:3_600_000]
    assert live[-1] == ENDS[-1]
    valid, degrees = degree_table(left, right, live)
    supports = [frozenset(row)-{2} for row in left_parts+right_parts]
    frequency = Counter(p for support in supports for p in support)
    assert len(frequency) == 304 and frequency.most_common(2) == [(5, 1258), (7, 954)]
    assert max(map(len, supports)) == 5
    cost = {p: {} for p in frequency}
    for support, degree in zip(supports, degrees, strict=True):
        for p, q in combinations(support, 2):
            cost[p][q] = cost[q][p] = cost[p].get(q, 0)+degree
    # Each bit denotes an odd prime. Only products that form cliques need a price.
    bits = {p: 1 << i for i, p in enumerate(sorted(frequency))}
    neighbors = {p: bits[p]+sum(bits[q] for q in cost[p]) for p in frequency}
    masks = [sum(bits[p] for p in row) for row in supports]
    covered = set()
    for mask in masks:
        part = mask
        while part:
            covered.add(part)
            part = (part-1) & mask
    eligible_cols = {}
    for p, mask in neighbors.items():
        eligible_cols[p] = sum(1 << j for j, m in enumerate(masks[SIZE:]) if m & ~mask == 0)
    raw, single, prices = set(), set(), {}
    for i, x in enumerate(left):
        a = supports[i]
        choices = (1 << SIZE)-1
        for p in a:
            choices &= eligible_cols[p]
        while choices:
            bit = choices & -choices
            choices -= bit
            j = bit.bit_length()-1
            product = x*right[j]
            if product > ENDS[-1]:
                continue
            if product not in raw:
                powers = Counter(left_parts[i]+right_parts[j])
                powers.pop(2, None)
                if gcd(*powers.values()) != 1:
                    assert not valid[i, j]
                    continue
                raw.add(product)
                if (masks[i] | masks[SIZE+j]) in covered:
                    single.add(product)
            if valid[i, j]:
                b = supports[SIZE+j]
                cheapest = min((cost[p][q] for p in a-b for q in b-a), default=NO_PAIR)
                prices[product] = max(prices.get(product, 0), cheapest)
    for group, expected in (
        (raw, "c5cd61811dc4f3047e3d04300fa7b5bebf44b6f387f3d175a789fc39b0d04988"),
        (single, "1aa2db8b6b6fbfe50c14acf620ebc1cd7aea975e4c8be77fc88ec1f7e7fa6e46"),
    ):
        assert grid.digest(sorted(group)) == expected
    print("Primitive cliques and single-key supports", len(raw), len(single))
    print("40-bit cliques and single-key supports", len(prices), len(single.intersection(prices)))
    assert len(prices) == CLIQUES and len(single.intersection(prices)) == 2106
    assert grid.digest(sorted(prices)) == "cc34bf4a4959262669928c055fba7b46596fa5831a54d5dd58972dfe96c191d9"
    charges = [prices[product] for product in sorted(prices)]
    assert grid.digest(charges) == "0599d0dc94fc628ff3180776c395e1d37b0244e5b0be2393cafa0f49781ae830"
    costs = Counter(prices.values())
    for limit in (4096, 8192, 12_288, CAP, 24_576, 32_768, NO_PAIR-1):
        exceptional = sum(count for d, count in costs.items() if d > limit)
        total = sum(d*count for d, count in costs.items() if d <= limit)
        print("Exposure cap, outliers, total", limit, exceptional, total)
        if limit == CAP:
            assert (exceptional, total) == (OUTLIERS, EXPOSURE)
        if limit == NO_PAIR-1:
            assert (exceptional, total) == (UNSPLIT, ALL_EXPOSURE)


def message_distance(r, bits, granted):
    """Unscaled Hellinger distance, paying one full bit per granted label."""
    entropy = 954*bits + granted
    cost = 5*entropy*arb(2).log()/(K-10*r) + arb(75)/(4*(K-10*r-1))
    return r*cost.sqrt()


def local_error(upper, jobs, bits, *, ranked):
    """Charge unseparated cells, intersecting sets, rank changes and clean messages."""
    outliers, exposure = (OUTLIERS, EXPOSURE) if ranked else (UNSPLIT, ALL_EXPOSURE)
    dirty, shell, clean = arb(0), arb(0), arb(0)
    for r in range(1, ORDER+1):
        mass = upper**r*factor(r)
        if r >= 2:
            dirty += mass*exposure*comb(POOL-2, r-2)
        if ranked:
            # One latest member i, with a possible rank shift of CAP plus the
            # sum of the actual exposures of the other r-1 members.
            prefix = min(POOL, jobs+r*CAP) if r % 2 else jobs
            count = CAP*comb(prefix, r-1)
            if r >= 2:
                count += exposure*comb(prefix-1, r-2)
            shell += mass*count
        clean += mass*comb(POOL, r)*message_distance(r, bits, 0)
    limit = jobs if ranked else POOL
    remainder = comb(limit, ORDER)*upper**ORDER*factor(ORDER)
    return outliers*upper, dirty, shell, clean, remainder


def global_error(upper, jobs, bits):
    cost = sum(comb(POOL, r)*upper**r*factor(r)*message_distance(r, bits, CLIQUES)
               for r in range(1, ORDER+1))
    return cost + comb(jobs, ORDER)*upper**ORDER*factor(ORDER)


def small_rank(upper, jobs, bits):
    # At most twenty internal seed pairs in the two keys of the first member.
    capacity = 21*jobs
    h = message_distance(1, bits, 0)
    return upper*(UNSPLIT + (arb(capacity).sqrt()+h*arb(POOL).sqrt())**2)


def crossing(upper, bits, rule, quota):
    eps = arb(256)/(K-1)

    def chance(t):
        if rule == "global":
            return 1-(1-upper)**(t+CLIQUES)+2*eps+global_error(upper, t, bits)
        error = sum(local_error(upper, t, bits, ranked=rule == "top"))
        return 1-(1-upper)**t+eps+error

    low, high = ORDER, quota
    while high-low > 1:
        mid = (low+high)//2
        if chance(mid) < arb(".5"):
            low = mid
        else:
            high = mid
    assert chance(low) < arb(".5") < chance(high)
    years = (high+1)*332_192_433*arb(".00648008869930816857")/31_557_600
    print(rule, bits, "first allowed, years, adjacent ceilings", high, years.str(12),
          chance(low).str(13), chance(high).str(13))
    if rule == "global":
        assert high > 1_000_000
    else:
        errors = local_error(upper, quota, bits, ranked=rule == "top")
        print("Outliers, conflicts, ranking, messages, tail, total",
              *(v.str(9) for v in (*errors, sum(errors))))
        if rule == "top":
            assert high > 1_300_000
        elif bits == 64:
            assert sum(errors) < arb(".005")


def price(density, quota):
    numerator = arb("1.781072417990198")*79*arb(density)
    exposure = arb(".11846039550956")+arb(1)/(2*(2**55-1))
    upper = numerator*exposure.exp()/332_192_807
    print("Density, marginal cap", density, upper.str(14))
    for bits in (64, 2**20):
        for rule in ("global", "top", "threshold"):
            crossing(upper, bits, rule, quota)
        print("Local top 14 or 13", *(small_rank(upper, t, bits).str(12) for t in (14, 13)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable inventory checks")
    parser = ArgumentParser()
    parser.add_argument("--census", action="store_true", help="regenerate the 40-bit inventory")
    if parser.parse_args().census:
        inventory()
    ctx.prec = 224
    price("1", 1_562_424)
    price(".99", 1_578_221)
