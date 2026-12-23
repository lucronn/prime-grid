"""Exact interpolation checks for aligned variable-plane sharing."""

from contextlib import redirect_stdout
from fractions import Fraction
from itertools import combinations
from math import comb, prod

import numpy as np
from flint import ctx

from gfn_discovery_parity_grid import LOW, HIGH, N, RATIO, T
from gfn_discovery_fingerprint_optimum import OLD
from gfn_family_inventory import by_product, inventory, marked, needed
from gfn_family_power import CORE, LINE
from gfn_family_triples import sparse, square


def weights(nodes):
    return tuple(Fraction(1,prod(x-y for y in nodes if x != y)) for x in nodes)


def leading(nodes, values):
    return sum(w*v for w,v in zip(weights(nodes),values,strict=True))


def interpolate():
    sites = tuple(range(-6,7))
    eighth = (-6,-5,-4,-2,0,2,4,5,6)
    fourth = (-6,-4,0,4,6)
    for degree, chosen, expected in ((4, fourth, Fraction(1,160)),
                                     (8, eighth, Fraction(191,1900800))):
        prices = {nodes:sum(map(abs,weights(nodes))) for nodes in combinations(sites,degree+1)}
        assert min(prices.values()) == prices[chosen] == expected
        for k in range(degree+1):
            assert leading(chosen, [x**k for x in chosen]) == int(k==degree)
        print("Degree, subsets, minimum weight",degree,len(prices),expected)
    shorter = (-5,-4,-3,-2,0,2,3,4,5)
    assert sum(map(abs,weights(shorter))) == Fraction(17,30240)
    assert 638*sum(map(abs,weights(shorter))) < 1
    lines = []
    for h in range(1,16):
        for middle in range(458+6*h,639-6*h):
            ds = [middle+n*h for n in sites]
            if any(d%2 or d%3==0 for d in ds):
                continue
            assert h%6 == 0 and middle<=602
            def cap(nodes):
                return sum(abs(w)*(middle+h*n) for w,n in zip(weights(nodes),nodes,strict=True))
            lines.append((cap(eighth),cap(fourth)))
    assert len(lines) == 50
    assert max(lines) == (Fraction(57491,950400), Fraction(301,80))
    assert max(lines)[0] < Fraction(1,16) and max(lines)[1] < 9
    print("All eligible arithmetic progressions in d range, largest caps",len(lines),*max(lines))


def minor_checks():
    # Signed minors annihilate powers through k even on irregular sites.
    # Include a nonzero control at degree k+1.
    assert 6*90**10*2**33 < 2**149
    for k in (1, 2, 4):
        nodes = (0, 2, 11, 19, 47)[:k+1] + (90,)
        minors = []
        for i in range(len(nodes)):
            rest = nodes[:i] + nodes[i+1:]
            det = prod(y-x for x,y in combinations(rest, 2))
            assert 0 < det <= 90**(k*(k+1)//2)
            minors.append((-1)**i * det)
        for degree in range(k+2):
            value = sum(m*x**degree for m,x in zip(minors, nodes, strict=True))
            assert (value == 0) == (degree <= k)


def ten_sites():
    # Shrink every gap to 1 except for one gap of 2. Restoring any
    # distances can only lower the absolute interpolation weights.
    irregular = []
    for gap in range(9):
        sites = tuple(x + (x > gap) for x in range(10))
        best = min(sum(map(abs, weights(nodes))) for nodes in combinations(sites, 9))
        irregular.append(best)
    assert max(irregular) == Fraction(1, 756)
    assert 638*max(irregular) < 1

    # On ten equally spaced sites the digit envelope matters. The two
    # constraints are LOW <= d_min*S and RATIO*d_max**2*S <= T.
    chosen = tuple(x for x in range(10) if x != 5)
    absolute = tuple(map(abs, weights(chosen)))
    assert sum(absolute) == Fraction(1, 576)
    assert sum(w*x for w,x in zip(absolute, chosen, strict=True)) == Fraction(4, 576)
    assert T < 664*RATIO*LOW and 606**2 > 664*(606-54)
    caps = []
    for step in range(2, 21, 2):
        for start in range(458, 639-9*step, 2):
            end = start + 9*step
            if any((start+x*step)%3 == 0 for x in range(10)):
                continue
            if RATIO*end**2*LOW > T*start:
                continue
            assert step % 6 == 0 and end < 606
            cap = sum(w*(start+x*step) for w,x in zip(absolute, chosen, strict=True))
            assert cap == Fraction(start+4*step, 576)
            caps.append(cap)
    assert len(caps) == 32 and max(caps) == Fraction(287, 288)
    print("Ten sites, irregular and progression caps, progression count",
          638*max(irregular), max(caps), len(caps))


def census():
    # exact_work in gfn_discovery_fingerprint_price keeps the previously
    # sampled final rank for the resized nominal quota.
    jobs = 1_582_313
    rank = OLD[1]
    assert rank == 3_418_894
    with redirect_stdout(None), ctx.workprec(224):
        columns, rows, cells, prices = inventory()
    del prices
    counts, bits, ds, active = marked(columns, rows, cells, rank)
    del cells
    hist = {k:int(n) for k,n in enumerate(counts) if k and n}
    assert sum(hist.values()) == 812_599 and max(hist) == 21
    assert hist == by_product(columns, rows, active)
    print("Eligible families by capacity", hist)
    groups = sum(n for k,n in hist.items() if k >= 10)
    capacity = sum(k*n for k,n in hist.items() if k >= 10)
    tens = sum(comb(k,10)*n for k,n in hist.items() if k >= 10)
    capped = [sum(min(k,limit)*n for k,n in hist.items()) for limit in (2,3,9)]
    assert capped[-1] >= jobs
    print("Capacities at two, three, nine jobs per product", *capped)
    print("Families of size >=10, capacity, ten-subsets", groups, capacity, tens)

    masks, multiplicities = np.unique(bits[np.bitwise_count(bits) >= 10], return_counts=True)
    assert int(multiplicities.sum()) == groups
    starts = masks.copy()
    # A step of at least twelve gives b >= 566 and b**2 < 664*(b-108),
    # impossible. A step of six advances two positions in the sorted list.
    assert 566**2 > 664*458
    assert all(x+6 == y for x,y in zip(ds,ds[2:]))
    for i in range(1,10):
        starts &= masks >> (2*i)
    runs = int(np.dot(np.bitwise_count(starts), multiplicities))
    # Directly test containment of each of the admissible progressions.
    direct = 0
    for d in ds:
        if RATIO*(d+54)**2*LOW <= T*d:
            subset = sum(1 << ds.index(d+6*i) for i in range(10))
            direct += int(multiplicities[(masks & subset) == subset].sum())
    assert runs == direct
    print("Different masks with >=10, ten-site progressions, products with a run",
          len(masks), runs, int(multiplicities[starts != 0].sum()))
    assert (groups, capacity, tens) == (51_166, 607_110, 79_988_344)
    assert (len(masks), runs, int(multiplicities[starts != 0].sum())) == (47_046, 475, 347)

    # Each family can use one slot before a second job creates a group.
    extra = jobs - sum(hist.values())
    mixed = extra + needed(counts, extra, 1)
    pairs = (extra+1)//2
    triples = (jobs-capped[0]+2)//3
    assert capped[0] < jobs <= capped[1]
    assert sum(n for k,n in hist.items() if k >= 5) >= triples
    assert (mixed, pairs, triples) == (848_117, 384_857, 33_728)
    print("Jobs in pairs or triples, disjoint pairs alone, disjoint triples alone",
          mixed, pairs, triples)
    for participants in (2*pairs, 3*triples, mixed):
        # Same width-five worst-case private allowance as gfn_family_power.
        years_per_step = participants * 5.386190571241010 / 31_557_600_000
        common = years_per_step * 312_013_152
        private = years_per_step * 3_488_576
        threshold = (0.01 * 95_411.991247 + 2 * private) / common
        print("Jobs, common and private T4-years, discount for 1% at r=2",
              participants, round(common, 6), round(private, 6), round(100*threshold, 6))


def differences(values):
    return [b-a for a,b in zip(values,values[1:])]


def physical():
    # Exact polynomial in J. Signed inverse powers encode the last digit.
    assert LINE == tuple(502+6*n for n in range(-6,7))
    assert all(LOW < d*CORE < HIGH for d in LINE)
    assert 2**5*2**32 < 2**149 < CORE
    assert 2**11*HIGH < 2**170
    assert 3*N*2**340+180*(HIGH//458)*2**170 < (LOW-1)**3
    curve = []
    for n,d in zip(range(-6,7),LINE,strict=True):
        x = sparse([(0,-1),(-1,3*CORE*n)])
        z = sparse([(0,502),(-1,9*CORE*n*n)])
        assert max(map(abs,x.values())) <= d*CORE and max(map(abs,z.values())) <= d*CORE
        residual = sparse([(k,CORE*v) for k,v in z.items()]+[(k,-v) for k,v in square(x,1).items()])
        assert residual == {0:d*CORE,1:-1}
        curve.append(9*n*n)
    # The legal redraw could move each digit only by a common affine
    # difference. Grant every scalar carry in [-2,2] independently.
    for shift in range(-2,3):
        adjusted = [value-(d-502)*shift for d,value in zip(LINE,curve,strict=True)]
        assert differences(differences(adjusted)) == [18]*11
    assert 9**2 > Fraction(301,80)
    print("Physical quadratic split checked on", len(LINE), "lanes. Required quartic coefficient",9**2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable interpolation checks")
    interpolate()
    minor_checks()
    ten_sites()
    physical()
    census()
