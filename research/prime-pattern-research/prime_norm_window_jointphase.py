"""Small signed-box and shared-character controls for a unit-height filter."""

from cmath import exp
from collections import Counter, defaultdict
from math import comb, gcd, log, pi


ORDER = 144


def coefficient(order, j):
    numerator = (-1)**(order-j)*comb(2*order-j-1, order-j)
    return numerator/(2j)**(2*order-j)


def log_series(roots, order):
    """Divide P'(-i+w) by P(-i+w) after normalizing the constant term."""
    poly = [1+0j]
    for root in roots:
        slope = 1/(-1j-root)
        poly.append(0j)
        for j in range(len(poly)-1, 0, -1):
            poly[j] += slope*poly[j-1]
    poly += [0j]*max(0, order+1-len(poly))
    series = []
    for j in range(order):
        adjust = sum(poly[k]*series[j-k] for k in range(1, min(j, len(roots))+1))
        series.append((j+1)*poly[j+1]-adjust)
    return series


def taylor_checks(stats):
    for order in (1, 2, 5, 12, ORDER):
        coefficients = [coefficient(order, j) for j in range(1, order+1)]
        assert abs(2*sum(map(abs, coefficients))-1) < 1e-13
        for roots in ((), (0,), (1,), (-1,), (0, 0), (-3, 0, 1), (-2, -2, 1, 7)):
            series = log_series(roots, order)
            terms = [c*t for c, t in zip(coefficients, series)]
            value = 2*sum((-1)**j*x for j, x in enumerate(terms)).real
            direct = sum(1/(1+x*x)**order for x in roots)
            assert abs(direct-value) < 1e-10
            stats["Taylor"] += 1
            stats["wrong sign"] += abs(2*sum(terms).real-direct) > 1e-6


def physical_price():
    r, a, extra, leading = 166_096_404, 110_730_963, 2_400_000, 1_500_000
    assert 1+(r+2)*log(2) < 2**27
    assert r+2 < 221_229_712
    assert 2+28+28 == 58
    assert 58+2+23-ORDER+2 == -59
    assert 1+2*(1+2*r*log(2)) < 2**30
    assert 58+30+23-175 == -64
    mu = .01756899585806903
    singleton = (1-1e-6)*mu-12.052*mu**2
    assert singleton-.002002-1e-10 > .01 > 2**-7
    wheel_bits = 49_116_055-2*(116_055-1)
    class_bits = 17+wheel_bits+a+extra+leading
    rank_bits = 221_229_712-28-7-class_bits
    assert rank_bits == 57_714_750
    print("singleton floor, rank bits, seconds per coefficient at 23 replies",
          singleton, rank_bits, 19_018_314.47/(23*ORDER))


def histogram(radius):
    levels = Counter()
    for x in range(-radius, radius):
        for v in range(-radius, radius):
            norm = 9*(4*x+1)**2+8*(9*v-1)**2
            level, rem = divmod(norm-17, 72)
            assert not rem
            levels[level] += 1
    return levels


def rounded_filter(offsets):
    """Dyadic lower enclosure with one lost ulp per ordinate."""
    unit = 1 << 192
    total = sum((weight*unit)//(1+u*u)**ORDER for u, weight in offsets)
    upper = total+len(offsets)
    assert (total+unit//2)//unit == (upper+unit//2)//unit
    return (total+unit//2)//unit


def quadrature(rows, delta, stats):
    """Build the identity on one actual class and check periodic aliasing."""
    points = sorted((level-min(rows))//delta for level in rows)
    length = points[-1]+1
    assert len(points) > 4
    for period in (4, length):
        roots = [exp(2j*pi*j/period) for j in range(period)]
        kernel = [sum(roots[j*d % period] for j in range(period))/period
                  for d in range(period)]
        for y in points:
            error = sum(abs(kernel[(x-y) % period]-(x == y)) for x in points)
            if period == length:
                assert error < 1e-10
            else:
                stats["aliased columns"] += error > .5
            stats["character columns"] += 1


def box_checks(stats):
    radius, low, s, n = 64, 4, 8, 4
    period, width = 32*s*s, 1 << 14
    truth = histogram(radius)
    for odd in (5, 25, 35):
        delta, stride = s*s*odd, low*odd
        rows = defaultdict(Counter)
        for x in range(-radius, radius):
            for v in range(-radius, radius):
                level = 2*x*x+x+9*v*v-2*v
                rows[level//width, level % delta][level] += 1

        def allowed(t):
            return t % low == 0 and all(gcd(72*(t+d*period)+17, odd) == 1
                                        for d in range(4))

        family = max((row for row in rows.values() if allowed(next(iter(row)))), key=len)
        quadrature(family, delta, stats)
        for offset in (0, width//2, width-1, 2*width-3):
            first = next(t for t in range(offset, offset+stride) if allowed(t))
            direct = [0]*5
            lifted = [0]*5
            universal = [0]*5
            for i in range(n):
                for d in range(4):
                    target = first+i*stride+d*period
                    row = rows[target//width, target % delta]
                    sites = [((x-target)//delta, w) for x, w in row.items()]
                    exact = truth[target]
                    assert all((x-target) % delta == 0 for x in row)
                    count = rounded_filter(sites)
                    # Terms |u|>=2 are each below 2^(-288), so their total
                    # is smaller than one ulp at the enclosure precision.
                    nearby = [(u, truth[target+u]) for u in (-1, 0, 1)]
                    full = rounded_filter(nearby)
                    assert full == count == exact
                    stats["wrong carry"] += sum(w for x, w in row.items()
                                                 if (x-first-i*stride)//delta == 0) != exact
                    stats["low order"] += sum(w/(1+u*u) for u, w in sites)-exact >= .5
                    stats["sites"] += sum(row.values())
                    stats["hits"] += exact
                    stats["slots"] += 1
                    mask = (1, i & 1, i >> 1, d & 1, d >> 1)
                    for j, active in enumerate(mask):
                        direct[j] ^= active & exact
                        lifted[j] ^= active & count
                        universal[j] ^= active & full
            assert direct == lifted == universal
            stats["low translate lost"] += direct[3]
            stats["high translate lost"] += direct[4]
            stats["weighted bits"] += len(direct)
        for edge in (width, 2*width):
            for t in (edge-1, edge):
                for u in (-1, 0, 1):
                    f = t+u*delta
                    assert (f//width == t//width) == (0 <= t % width+u*delta < width)
                    stats["ties"] += 1


if __name__ == "__main__":
    counts = Counter()
    taylor_checks(counts)
    box_checks(counts)
    print(dict(counts))
    assert all(counts[k] for k in ("wrong sign", "aliased columns", "wrong carry", "low order",
                                    "low translate lost", "high translate lost"))
    physical_price()
