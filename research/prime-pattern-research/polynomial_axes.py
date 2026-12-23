"""Exact coverage, spacing and finite-field tests for bivariate grid maps."""

from bisect import bisect_right
from fractions import Fraction
from itertools import accumulate, product
from math import isqrt

from gfn_aligned_octet_axes import fixed_grid
from gfn_aligned_octet_quota import LIVE, population
from polynomial_panel import BOUND, HIGH, LOW, N, PANEL, QUOTA


def span(axis, gaps):
    return min(b-a for a, b in zip(axis, axis[gaps:]))


def sparse_cap(row_sizes, d):
    # Give the d heaviest rows all their positions. All others get at most d.
    return sum(row_sizes[:d])+sum(min(d, n) for n in row_sizes[d:])


def degree_limit(label, rows, required):
    sizes = sorted(rows, reverse=True)
    assert sparse_cap(sizes, 256) < required <= sum(sizes)
    lo, hi = 256, len(sizes)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if sparse_cap(sizes, mid) < required:
            lo = mid
        else:
            hi = mid
    below, above = sparse_cap(sizes, lo), sparse_cap(sizes, hi)
    assert below < required <= above
    print(label, "required, degree, possible with too few large rows, next", required, lo, below, above)
    return lo


def total_limit(label, rows, required, slope_cap, quadratic_cap=32):
    sizes = sorted(rows)
    sums = list(accumulate(sizes, initial=0))

    def allowance(free, cap):
        # The largest 'free' rows have no size restriction.
        end = len(rows)-free
        cut = bisect_right(sizes, cap, hi=end)
        return sums[-1]-sums[end]+sums[cut]+(end-cut)*cap

    def ceiling(d):
        best = allowance(d-1, slope_cap), 1
        for k in range(2, d+1):
            upper = allowance(d-k, quadratic_cap if k == 2 else k)
            best = max(best, (upper, k))
        return best

    lo, hi = 256, len(rows)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if ceiling(mid)[0] < required:
            lo = mid
        else:
            hi = mid
    below, above = ceiling(lo), ceiling(hi)
    assert lo >= 256 and below[0] < required <= above[0]
    print(label, "total degree, caps, two limits (count, X degree)",
          lo, (slope_cap, quadratic_cap), below, above)


def spacing():
    first, second, canonical = fixed_grid()
    xs, ys = [x for x, _ in first], sorted(y for y, *_ in second)
    assert len(set(xs)) == 3350 and len(set(ys)) == 1950
    assert sorted(xs) == xs
    _, _, screened, _, _ = population()
    assert sum(x.bit_count() for x in canonical) == PANEL
    assert sum(x.bit_count() for x in screened) == LIVE
    assert all((a & b) == b for a, b in zip(canonical, screened, strict=True))
    for name, axis, gaps, bits in (("X", xs, 1, 51), ("X", xs, 4, 70),
                                   ("X", xs, 16, 75), ("X", xs, 256, 80),
                                   ("Y", ys, 1, 23), ("Y", ys, 2, 41), ("Y", ys, 32, 50)):
        actual = span(axis, gaps)
        assert actual >= 1 << bits
        print(name, gaps, actual)
    width = HIGH-LOW
    assert 2*width < (1 << 75)**2 and 4*width < (1 << 51)**3
    assert width < (1 << 80)*(1 << 68) and (1 << 68) < BOUND
    assert width < (1 << 70)*(1 << 78) and (1 << 78) < BOUND
    for slope_width in (1 << 69, 1 << 79):
        for d, bits in ((2, 41), (3, 41), (4, 23)):
            assert slope_width*2**(d-1) < (1 << bits)**d
    assert 2*width < (1 << 51)*(1 << 98) and 4*width < (1 << 102)*(1 << 48)
    for d in range(2, 6):
        bits = 50 if d < 5 else 23
        assert (1 << 98)*2**(d-1) < (1 << bits)**d
    assert max(4*1950, 3350+1949*32) < QUOTA
    for required in (QUOTA, 1_616_166):
        for label, rows in (("all", [len(xs)]*len(ys)),
                            ("canonical", [m.bit_count() for m in canonical]),
                            ("screened", [m.bit_count() for m in screened])):
            limit = degree_limit(label, rows, required)
            assert limit < 512
            if label == "all":
                assert limit*(5300-limit) < required <= (limit+1)*(5299-limit)
            for cap in (256, 4):
                total_limit(label, rows, required, cap)
            total_limit(label, rows, required, 1, 2)
    first = BOUND//(2*N)
    assert 2*N*first == BOUND and first > 1
    for degree in (512, 1 << 80):
        cap = Fraction(degree-1, 4*N*(first-1))
        print("log ratio upper bound, slope degree", degree, cap, float(cap))


def local():
    """Enumerate a small substituted family, including vanished slopes."""
    counts = strict = 0
    witness = None
    for q in range(3, 44, 2):
        if any(q % j == 0 for j in range(3, isqrt(q)+1, 2)):
            continue
        for n in (2, 4, 8):
            roots = {x for x in range(q) if (pow(2*x, n, q)+1) % q == 0}
            grid = list(product(range(q), repeat=2))
            native = sum(x*y % q in roots for x, y in grid)
            assert native == (q-1)*len(roots)
            for a, b in ((1, 0), (-1, 2), (0, 1), (2, -2)):
                for c in (0, 1, -1, 2):
                    offsets = [c*y**3+c for y in range(q)]
                    actual = sum(((a*y+b)*x+offsets[y]) % q in roots for x, y in grid)
                    bad = [y for y in range(q) if (a*y+b) % q == 0]
                    expected = (q-len(bad))*len(roots)+q*sum(offsets[y] % q in roots for y in bad)
                    assert actual == expected >= native
                    counts += 1
                    strict += actual > native
            improved = sum(x*y*(y-1) % q in roots for x, y in grid)
            assert improved == (q-2)*len(roots)
            if roots and not witness:
                witness = q, n, native, improved
    assert witness and 0 < strict < counts
    print("Local comparisons, strict losses and quadratic-slope witness", counts, strict, witness)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable integer and root checks")
    spacing()
    local()
