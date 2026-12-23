"""Independent pricing and miniature all-strip replay of the centered block plan."""

from collections import Counter
from fractions import Fraction as F
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import multiplicities
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcreditmask import geometric
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregular import cumulative, rectangle, unrank
from structure import primes_through


def independent_area(a, b):
    # Count horizontal grid columns satisfying the two bounding inequalities.
    rows, cols = 1 << a, 1 << b
    total = 0
    for j in range(cols):
        lower = j*rows//cols
        upper_sq = rows*rows*(cols*cols+(j+1)**2)
        upper = isqrt((upper_sq-1)//(2*cols*cols))
        total += max(0, min(rows, upper+1)-lower)
    return F(2*total, rows*cols)


def prices():
    bits, n = 166490646, 180224
    wheel = [p for p in primes_through(65536) if p >= 5 and (p <= 1024 or p % 8 in (1, 7))]
    split = [p for p in wheel if p % 8 in (1, 7)]
    inert = [p for p in wheel if p % 8 not in (1, 7)]
    s = F(prod(p-1 for p in split), prod(split))**2
    density = s*F(prod(p*p-1 for p in inert), prod(inert)**2)
    scale = 10**30
    dlow, slow = F(int(density*scale), scale), F(int(s*scale), scale)
    dhi, shi = dlow+F(1, scale), slow+F(1, scale)
    area = independent_area(12, 16)
    assert area == F(20928507, 33554432)
    ratio = F(3*n*prod(wheel), 2**(47693+20))
    print("Scale, area, density", float(ratio), float(area), float(density))
    assert F(2, 5) < ratio < F(1, 2)
    first = 9*n*(1-F(1, 2**128))*(1-F(1, 2**256))/(4*dhi*area*(2*bits+1)*F(693147181, 10**9))
    bad = 9*n*F(3272, 1000)*F(354, 10**8)/(4*dlow*area*(2*bits-452)*F(693147180, 10**9))
    bad += F(1, 2**80)

    def pair(level, delta):
        return 2*(F(1197660572, 10**9)*F(65537, 65536)/(delta*F(6232*6931, 2*10**8)*(level-40)))**2

    for level, count in ((82820000, 90), (82800000, 91)):
        second = pair(level, slow)*n*(n-1)+F(1, 2**256)
        def floor(m):
            return 1-F(2, 1000)-(1-first+second)**m-m*bad
        assert floor(count-1) < F(1, 2) <= floor(count)
        print("Independent", level, count, float(floor(count-1)), float(floor(count)))
    tiny = F(1, 2**20)
    mu_factor = F(72323*3, 2*76736)*F(10**9, 1414213562)*(1+9*tiny/F(3, 5))
    assert mu_factor < 1
    print("Mean factor, 33-bit loss", float(mu_factor), float(F(90*n, 2**33-1)))
    # Relax the credited area and all loss terms except the registered .002.
    min_area = sum(F(1, (2*j+1)*2**(j+1)) for j in range(100))
    slope = 9/(4*dlow*min_area*(2*bits+1)*F(693147180, 10**9))
    cost = pair(82820000, shi)
    best = (slope+cost)/(2*cost)
    assert best > 131072
    for limit, draws in ((best, 89), (131072, 90), (65536, 107)):
        gain = ((slope+cost)-cost*limit)*limit
        possibility = 1-F(2, 1000)-(1-gain)**draws
        assert possibility < F(1, 2)
        print("Continuous", float(limit), draws, float(possibility))


def lifted(wheel, a, b, n):
    size = 3*n*wheel*(8 << b)
    heights = size >> a
    grid = size >> b
    table = cumulative(a, b)
    starts = Counter()
    for rank in range(table[-1]):
        i, part = unrank(table, rank)
        left, right = rectangle(i, a, b)
        stride = (right-left)*grid//n
        for y in range(i*heights, (i+1)*heights, 2):
            if y % 3 == 0:
                continue
            root = next(x for x in (1, 5) if (x*x-2*y*y+7) % 16 == 0)
            for xm in range(wheel):
                if gcd(2*y*y-xm*xm, wheel) != 1:
                    continue
                for phase in (1, 2):
                    offset = next(h for h in range(root, 24*wheel, 8)
                                  if h % wheel == xm and h % 3 == phase)
                    for edge in (left, -right):
                        start = edge*grid+offset+24*wheel*part
                        starts[y, start, stride] += 1
    return starts


def physical(wheel, a, b, n):
    size = 3*n*wheel*(8 << b)
    height = size >> a
    grid = size >> b
    primes = set(primes_through(size*size))
    expected = {p for p in primes if p % 16 == 7 and p % 3 == 1 and gcd(p, wheel) == 1}
    covers = Counter()
    starts = lifted(wheel, a, b, n)
    assert max(starts.values()) == 1
    stats = Counter()
    series = factor(size//2)
    per_slice = Counter()
    for y in range(2, size, 2):
        if y % 3 == 0:
            continue
        row = coefficients(series, y)[0]
        lo = isqrt(max(0, 2*(y//height*height)**2-size*size))//grid
        hi = ((y//height+1)*height-1)//grid+1
        stride = (hi-lo)*grid//n
        for edge in (lo, -hi):
            for start in range(edge*grid+1, edge*grid+stride, 4):
                if start % 3 == 0 or (2*y*y-start*start) % 16 != 7 or gcd(2*y*y-start*start, wheel) != 1:
                    continue
                assert starts.pop((y, start, stride)) == 1
                stats["starts"] += 1
                per_slice[y//height] += 1
                marks = []
                for j in range(n):
                    x = start+j*stride
                    value = 2*y*y-x*x
                    weight = row[(x-1)//4]
                    assert x % 4 == 1 and x % 3 and gcd(value, wheel) == 1
                    assert lo*grid <= abs(x) < hi*grid
                    bit = multiplicities(x, y, value)[0] if value > 0 else 0
                    assert weight % 2 == bit
                    if abs(x) < y and value in primes:
                        covers[value] += 1
                    stats["physical zeros"] += value <= 0
                    stats["spill"] += abs(x) >= y or value >= size*size
                    stats["common"] += gcd(x, y) > 1
                    marks.append(bit)
                full = sum(w for e, w in row.items() if (4*e+1-start) % stride == 0)
                stats["period aliases"] += full % 2 != sum(marks) % 2
                stats["lost sign"] += start < 0 and sum(marks) % 2
                wrong = sum(w for e, w in row.items() if -start-(n-1)*stride <= 4*e+1 <= -start
                            and (4*e+1+start) % stride == 0)
                assert wrong == 0
                stats["opposite orientation"] += (wrong+sum(marks)) % 2
                shift = (start-1)//4
                root = 7
                base = pow(root, stride//4, 65537)
                mask = pow(root, shift, 65537)*geometric(base, 0, n, 65537)
                assert mask % 65537 == sum(pow(root, (start+j*stride-1)//4, 65537)
                                           for j in range(n)) % 65537
                if sum(marks) % 2:
                    low, high = 0, n
                    while low+1 < high:
                        mid = (low+high)//2
                        read = sum(row[(start+i*stride-1)//4] for i in range(low, mid))
                        assert read % 2 == sum(marks[low:mid]) % 2
                        if read % 2:
                            high = mid
                        else:
                            low = mid
                        stats["child reads"] += 1
                    assert marks[low]
                    stats["decoded"] += 1
    assert not starts and set(covers) == expected and max(covers.values()) == 1
    widths = [rectangle(i, a, b)[1]-rectangle(i, a, b)[0] for i in range(1 << a)]
    assert len({F(per_slice[i], w) for i, w in enumerate(widths)}) == 1
    stats["nonuniform slices"] += len(set(per_slice.values())) > 1
    stats["centered primes per shape"] += len(covers)
    return stats


if __name__ == "__main__":
    prices()
    totals = Counter()
    for shape in ((1, 2, 2, 2), (1, 2, 2, 3), (1, 2, 2, 5), (5, 1, 1, 2), (7, 1, 1, 2)):
        totals.update(physical(*shape))
    print("Toy", dict(totals))
