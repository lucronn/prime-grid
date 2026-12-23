"""Count all live rectangle presentations and bound a deeper adaptive screen."""

from argparse import ArgumentParser
from collections import Counter
from itertools import product
from math import lcm

import numpy as np
from flint import arb, ctx

from gfn_discovery_star import CAMPAIGNS, POOL, best_gain
from gfn_shift_four import ENDS, SIZE, axis, census


# Rebuild these integral statistics with --matrix.
STATS = (3_875_219, 1741, 6_284_265_433, 6_284_398_573, 937_710)


def matrix(left, right, live):
    """Keep multiplicities on presentations, rather than choosing one representative."""
    right = np.asarray(right, dtype=np.uint64)
    index = np.full((len(left), len(right)), len(live), dtype=np.int32)
    for i, x in enumerate(left):
        values = x*right
        pos = np.minimum(live.searchsorted(values), len(live)-1)
        used = live[pos] == values
        index[i, used] = pos[used]
    count = np.bincount(index.ravel())
    assert count[:-1].min() > 0 and (count[:-1] == 1).sum() == 3_343_618
    assert count[:-1].sum() == 3_875_219
    count[-1] = 0
    assert count.max() <= 255
    return count.astype(np.uint8)[index]


def verify_stars(present, left, right):
    """Remove the hub primes from each key and join equal or empty residual supports."""
    order = Counter(p for row in left+right for p in set(row) if p != 2)
    hubs = sorted(order, key=lambda p: (-order[p], p))
    assert hubs[:8] == [5, 7, 11, 13, 17, 19, 23, 29]
    single = present == 1
    unit = lcm(*range(1, int(present.max())+1))
    weights = np.array([0]+[unit//v for v in range(1, int(present.max())+1)])[present]
    assert sum(map(int, weights.sum(axis=0))) == POOL*unit
    # Two views agree on each product. Weight each presentation by 1/multiplicity.
    for width in (1, 2, 3, 4, 5, 6, 7, 8, 9, 16, 32, 46, 47, 48, 52, 53, 64, 93, 94, 128, 253, 254):
        removed = {2, *hubs[:width]}

        def residual(row):
            other = set(row)-removed
            return -1 if len(other) > 1 else sum(other)

        a = np.array([residual(row) for row in left], dtype=np.int32)[:, None]
        b = np.array([residual(row) for row in right], dtype=np.int32)
        core = (a == 0) & (b == 0)
        valid = (a >= 0) & (b >= 0) & ((a == b) | (a == 0) | (b == 0))
        forced = valid & single
        size, whole = int(weights[valid].sum()), int(weights[core].sum())
        assert size % unit == whole % unit == 0
        print("Stars", width, size//unit, whole//unit,
              forced.any(axis=1).sum(), forced.any(axis=0).sum())


def gram(mask):
    """Exact absolute Gram row sums of three times the mask minus two."""
    rows, cols = mask.shape
    vectors = [int.from_bytes(bits, "little") for bits in np.packbits(mask, axis=1)]
    degrees = [row.bit_count() for row in vectors]
    assert degrees == mask.sum(axis=1).tolist()
    sums = [4*cols-3*degree for degree in degrees]
    for i, row in enumerate(vectors):
        constant = 4*cols-6*degrees[i]
        for j in range(i):
            value = abs(9*(row & vectors[j]).bit_count()+constant-6*degrees[j])
            sums[i] += value
            sums[j] += value
    assert len(sums) == rows
    return sums


def statistics(mask):
    n = len(mask)
    assert mask.shape == (n, n)
    total = int(mask.sum())
    square = []
    for j in range(2):
        degrees = mask.sum(axis=j).tolist()
        square.append(sum(d*d for d in degrees))
    maximum = max(int(mask.sum(axis=j).max()) for j in range(2))
    return total, maximum, *square, max(gram(mask))


def collect():
    x, left = axis(237377, 247389)
    y, right = axis(219468, 228725)
    live = census(x, y)[:POOL]
    assert live[-1] == ENDS[-1]
    present = matrix(x, y, live)
    del live
    mask = present > 0
    stats = statistics(mask)
    print("Rectangle statistics", stats)
    verify_stars(present, left, right)
    print("Exact sample rectangles")
    for k in (600, 1200, 1800, 2100):
        order = mask.sum(axis=1).argsort()[-k:]
        best = np.sort(mask[order].sum(axis=0))[-k:]
        actual = int(best.sum())
        assert k*k*stats[0] < actual*SIZE**2
        assert actual <= rectangle_bound(stats, k)
        print(k, actual, k*k*stats[0]/SIZE**2)
    return stats


def geometric(stats, sharp):
    total, _, columns, rows, gram_max = stats
    density = arb(total)/SIZE**2
    spread = (arb(max(rows, columns))/SIZE-(arb(total)/SIZE)**2).sqrt()
    norm = arb(gram_max).sqrt()/3
    if sharp:
        root = arb(3).sqrt()
        return density-norm/SIZE-2*spread/(SIZE*root), norm+spread*root
    return density-norm/SIZE, norm+spread


def rectangle_bound(stats, z):
    a, b = geometric(stats, True)
    return a*z*z+b*z


def supply():
    """Affine simultaneous upper limit for every rectangle of s distinct 46-bit rows."""
    risk = (4800*arb(2).log()-3350).exp()
    assert 0 < risk < arb("1.142e-10")
    late = sum(map(arb, (".09674630136322", ".00760143881745", ".00878699945115")))
    survive = (-late/2).exp()
    early = arb(".412062186205")
    deficit = arb(".015386471596")
    assert early < 1-(-arb("1.062268191059")/2).exp()
    assert 1-early*(1-2*deficit) < arb(".60061819")
    mean_slope = arb(".60061819")*survive
    offset = 2*early*deficit*430000*survive+24045*(1-survive)
    assert (1+arb(34912)/(2**22-1))/2 < arb(".505")
    tangent = (2*arb(".505")*3350*2500000).sqrt()/2
    slope = mean_slope+arb(2*3350)/(3*2**22)+tangent/2500000
    print("Risk, slope, constant", risk.str(14), slope.str(14), (offset+tangent).str(14))
    return risk, slope, offset+tangent


def effective_width(quota, slope, offset, method):
    """Price every layer by a lower bound on half the number of keys per Q rows."""
    if method == "degree":
        linear = slope*STATS[1]
        crossing = (linear+(linear**2+4*offset).sqrt())/2
        assert crossing**2 < quota
        return quota/crossing
    a, b = geometric(STATS, method == "tangent")
    a *= slope
    b *= slope
    assert 0 < offset < a*quota
    z = ((b*b+4*a*(quota-offset)).sqrt()-b)/(2*a)
    assert arb(quota).sqrt() < z < SIZE
    assert a*quota/z+b+offset*z/quota < quota/z
    return z


def price_thresholds(q, budget, credit, octave, width, risk):
    """Only the marginal price of subsequent layers changes in this sensitivity."""
    def limit(fraction):
        cost = octave*fraction/SIZE
        depth, regular = best_gain(credit, cost*width)
        rare_depth, rare = best_gain(credit, cost*arb(q).sqrt())
        assert 0 < depth < rare_depth < 18
        return regular+risk*(rare-regular)

    proxy = limit(arb(418)/506)
    assert budget/1000 < proxy < budget/100
    print("Issue proxy, extra savings ceiling", q, proxy.str(14), (100*proxy/budget).str(12))
    for per_mille in (1, 10, 100):
        target = budget*per_mille/1000
        lo, hi = arb(1)/4096, arb(1)
        assert limit(lo) > target > limit(hi)
        for _ in range(58):
            mid = (lo+hi)/2
            if limit(mid) > target:
                lo = mid
            else:
                assert limit(mid) < target
                hi = mid
        assert limit(lo) > target > limit(hi)
        print("Required per-key speedup", q, per_mille, (1/hi).str(15), (1/lo).str(15))


def prices():
    risk, slope, offset = supply()
    octave = (arb("428.915212")+arb("8.912963"))*13/3
    b = 83+(arb(13)/8).log()/arb(2).log()
    for q, years in CAMPAIGNS:
        budget = arb(years)
        credit = budget/(b-arb(".000102"))
        _, crude = best_gain(credit, octave*arb(q).sqrt()/SIZE)
        previous = crude
        for method in ("degree", "rms", "tangent"):
            width = effective_width(q, slope, offset, method)
            depth, upper = best_gain(credit, octave*width/SIZE)
            total = upper+risk*(crude-upper)
            assert 0 < total < previous and 0 < depth < 1
            if method != "degree":
                assert 2*total < crude and 1000*total < budget
            print(q, method, "width, depth, maximum years, %, speedup",
                  *(x.str(15) for x in (width, depth, total, 100*total/budget, budget/(budget-total))))
            previous = total
        price_thresholds(q, budget, credit, octave, width, risk)


def checks():
    """Verify exact Gram arithmetic and every rectangle of a small asymmetric mask."""
    mask = np.array([[1, 1, 1, 1, 0], [1, 0, 0, 0, 1], [1, 0, 1, 0, 0],
                     [0, 1, 1, 1, 0], [1, 0, 1, 1, 1]], dtype=bool)
    centered = 3*mask.astype(np.int64)-2
    assert gram(mask) == abs(centered @ centered.T).sum(axis=1).tolist()
    n = len(mask)
    total, _, cols, rows, top = statistics(mask)
    rms = (arb(max(cols, rows))/n-(arb(total)/n)**2).sqrt()
    norm = arb(top).sqrt()/3
    selections = list(product((0, 1), repeat=n))
    violations = 0
    for x, y in product(selections, repeat=2):
        count = int(np.array(x) @ mask @ np.array(y))
        a, b = sum(x), sum(y)
        z = arb(a+b)/2
        naive = arb(total)*a*b/n**2
        violations += int(count*n**2 > total*a*b)
        tangent = arb(3).sqrt()-2*z/(n*arb(3).sqrt())
        assert count <= naive+z*(rms*tangent+norm*(1-z/n))+arb("1e-25")
    assert violations > 0
    print("Small rectangles, above mean density", len(selections)**2, violations)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable interval checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", action="store_true", help="recompute the 40-bit presentation matrix")
    ctx.prec = 192
    if parser.parse_args().matrix:
        assert collect() == STATS
    checks()
    prices()
