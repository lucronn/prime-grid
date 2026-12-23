"""Locate near zeros of two dyadic cosine modes using thin lattice strips."""

from collections import Counter
from functools import cache
from math import ceil

from flint import arb, ctx


PHASE = 1 << 120
VALUE = 1 << 90
TOLERANCE = VALUE >> 80
SLOPE = 1 << 16
PHYSICAL = 1 << 23


def rounded(ball):
    """Return an integer with certified error below one, including half ties."""
    result = int((ball.mid()+arb(1)/2).mid().floor().unique_fmpz())
    if not abs(ball-result) < 1:
        raise ArithmeticError("insufficient interval precision")
    return result


def floor_sum(length, modulus, slope, intercept):
    """Sum floor((slope*i+intercept)/modulus) for 0 <= i < length."""
    total = 0
    while True:
        linear, slope = divmod(slope, modulus)
        constant, intercept = divmod(intercept, modulus)
        total += linear*length*(length-1)//2+constant*length
        length, intercept = divmod(slope*length+intercept, modulus)
        if length == 0:
            return total
        modulus, slope = slope, modulus


def first(lo, hi, test):
    """First true index on an increasing predicate in [lo,hi), or hi."""
    while lo < hi:
        mid = (lo+hi)//2
        if test(mid):
            hi = mid
        else:
            lo = mid+1
    return lo


def strip_size(n):
    """Largest dyadic length whose enclosing strip forces collinearity."""
    def bound(length):
        return ceil(1.25*length**2/(8*n)+length/(2*SLOPE)+2)

    length = 1
    while 2*bound(2*length)*length < n:
        length *= 2
    return length, bound(length)


def strip_points(n, inverse, start, length, radius, slope, intercept, audit):
    """Exact progression of lattice points in a rounded midpoint tangent strip."""
    modulus = 2*n*SLOPE
    limit = radius*SLOPE
    step = SLOPE*inverse-slope
    offset = SLOPE*(inverse*start-intercept)+slope*(length//2)

    def prefix(size):
        high = floor_sum(size, modulus, step, offset+limit)
        low = floor_sum(size, modulus, step, offset-limit-1)
        return high-low

    def lift(t):
        reference = inverse*(start+t)
        line = SLOPE*intercept+slope*(t-length//2)
        return reference-2*n*((SLOPE*reference-line+modulus//2)//modulus)

    count = prefix(length)
    if audit:
        raw = [(t, lift(t)) for t in range(length)
               if abs((offset+step*t+modulus//2) % modulus-modulus//2) <= limit]
        assert len(raw) == count
    if not count:
        return None
    lo = first(0, length, lambda t: prefix(t+1) > 0)
    hi = first(lo, length, lambda t: prefix(t+1) == count)
    base = lift(lo)
    dr = (hi-lo)//(count-1) if count > 1 else 0
    dj = (lift(hi)-base)//(count-1) if count > 1 else 0
    if audit:
        assert raw == [(lo+t*dr, base+t*dj) for t in range(count)]
    return start+lo, base, dr, dj, count


def progression_hits(points, n, v, evaluate, audit):
    """Invert the strictly convex or concave residual on each cosine arc."""
    start, base, dr, dj, count = points

    def arc(t):
        return (v+PHASE//2+(start+t*dr)*(PHASE//n))//PHASE

    @cache
    def residual(t):
        return evaluate(start+t*dr)-VALUE*(base+t*dj)

    lo = 0
    while lo < count:
        tag = arc(lo)
        end = first(lo, count, lambda t: arc(t) > tag)

        def convex(t):
            return residual(t) if tag % 2 else -residual(t)

        if audit:
            assert all(convex(t-1)+convex(t+1) > 2*convex(t) for t in range(lo+1, end-1))
        bottom = first(lo, end-1, lambda t: convex(t+1) >= convex(t))
        left = first(lo, bottom, lambda t: convex(t) <= TOLERANCE)
        right = first(lo, bottom, lambda t: convex(t) < -TOLERANCE)
        rising = first(bottom, end, lambda t: convex(t) >= -TOLERANCE)
        stop = first(bottom, end, lambda t: convex(t) > TOLERANCE)
        assert right-left+stop-rising <= 2
        for t in range(left, right):
            yield (base+t*dj) % n
        for t in range(rising, stop):
            yield (base+t*dj) % n
        lo = end


def locate(n, ell, u, v, b, *, stats=None, audit=False):
    """Return a superset of the possible small coordinates modulo n.

    The two angles are pi*(u/PHASE+i/n) and pi*(v/PHASE+ell*i/n).
    The second amplitude is b/PHASE. All three scaled inputs are integers.
    Allow one unit of input error in each, plus a normalized tail below 2^-120.
    """
    if not 32 <= n <= PHYSICAL or n & (n-1):
        raise ValueError("expected a dyadic length from 32 to 2^23")
    if not 0 < ell < n or not ell % 2 or not 0 <= 1000*b <= 368*PHASE:
        raise ValueError("invalid frequency or amplitude")
    if stats is None:
        stats = Counter()
    u %= 2*PHASE
    v %= 2*PHASE
    result = set()
    with ctx.workprec(196):
        pi = arb.pi()
        center = n*(arb(1)/2-arb(u)/PHASE)
        phase = arb(v)/PHASE
        amplitude = arb(b)/PHASE

        def evaluate(r):
            stats["residual evaluations"] += 1
            theta = pi*(phase+arb(r)/n)
            return rounded(VALUE*(center+n*(amplitude*theta.cos()).asin()/pi))

        if 4*n*b < PHASE:
            stats["single-position tests"] += 1
            j = rounded(center)
            if abs(evaluate(ell*j % (2*n))-j*VALUE) <= TOLERANCE:
                result.add(j % n)
            return result

        inverse = pow(ell, -1, 2*n)
        length, radius = strip_size(n)
        for start in range(0, 2*n, length):
            stats["blocks"] += 1
            mid = start+length//2
            theta = pi*(phase+arb(mid)/n)
            cos_term = amplitude*theta.cos()
            slope = rounded(-SLOPE*amplitude*theta.sin()/(1-cos_term**2).sqrt())
            intercept = rounded(center+n*cos_term.asin()/pi)
            points = strip_points(n, inverse, start, length, radius, slope, intercept, audit)
            if points is None:
                continue
            stats["nonempty"] += 1
            stats["largest progression"] = max(stats["largest progression"], points[-1])
            result.update(progression_hits(points, n, v, evaluate, audit))
    return result


def controls():
    """Cross-check with direct phases, including wrap, inflection and tangent cases."""
    stats = Counter()
    with ctx.workprec(196):
        pi = arb.pi()
        for n in (32, 64, 128, 256, 512, 1024, PHYSICAL):
            def check(name, ell, u, v, b, expected):
                small = n <= 1024
                found = locate(n, ell, u, v, b, stats=stats, audit=small)
                assert found == expected, (name, n, ell, expected, found)
                stats[name] += 1
                if small:
                    direct = set()
                    for i in range(n):
                        first_mode = (pi*(arb(u)/PHASE+arb(i)/n)).cos()
                        second = (pi*(arb(v)/PHASE+arb(ell*i)/n)).cos()
                        value = abs(first_mode+arb(b)*second/PHASE)
                        if value < arb(1)/(1 << 100):
                            direct.add(i)
                        else:
                            assert value > arb(1)/(1 << 76)
                    assert direct == found
                    stats["direct rows"] += n

            j = n//3
            for ell in (3, 5, n//2-1, n//2+1, n-5, n-3):
                b = rounded(PHASE*(pi/n).sin()/(pi*ell/n).sin())
                u = PHASE//2-j*(PHASE//n)
                v = -PHASE//2-ell*j*(PHASE//n)
                check("three nodes", ell, u, v, b, {j-1, j, j+1})
                b = PHASE//4
                v = PHASE//7
                angle = pi*(arb(v)/PHASE+arb(ell*j)/n)
                u = rounded(PHASE*(arb(1)/2-arb(j)/n+(angle.cos()/4).asin()/pi))
                check("one node", ell, u, v, b, {j})

            for ell, sign in ((3, -1), (n-3, 1)):
                j = pow(ell, -1, 2*n)*(n//2) % (2*n)
                u = PHASE//2-j*(PHASE//n)
                v = sign*PHASE//2-ell*j*(PHASE//n)
                check("tangent", ell, u, v, PHASE//3, {j % n})

            length, radius = strip_size(n)
            for sign in (-1, 1):
                points = strip_points(n, 1, 0, length, radius, 0, sign*radius, True)
                assert points[:2] == (0, 0)
                stats["exact strip edge"] += 1
            for r in (0, length-1):
                ell = n//2+1
                j = pow(ell, -1, 2*n)*r % (2*n)
                b = 368*PHASE//1000
                u = rounded(PHASE*(arb(1)/2-arb(j)/n+(arb(b)/PHASE).asin()/pi))
                v = -r*(PHASE//n)
                check("maximum curvature", ell, u, v, b, {j % n})
                if n == PHYSICAL:
                    theta = pi*(arb(v)/PHASE+arb(length)/(2*n))
                    cosine = arb(b)*theta.cos()/PHASE
                    slope = rounded(-SLOPE*arb(b)*theta.sin()/PHASE/(1-cosine**2).sqrt())
                    center = n*(arb(1)/2-arb(u)/PHASE)
                    intercept = rounded(center+n*cosine.asin()/pi)
                    gap = abs(SLOPE*(j-intercept)-slope*(r-length//2))
                    assert 78*SLOPE < gap <= radius*SLOPE
                    stats["narrow strip misses"] += 1

            for b in (0, 1, PHASE//(4*n)-1, PHASE//(4*n), PHASE//(4*n)+1, 368*PHASE//1000):
                for j in (0, 2*n-1):
                    u = PHASE//2-j*(PHASE//n)
                    v = PHASE//2-(n-1)*j*(PHASE//n)
                    check("edge", n-1, u, v, b, {j % n})
            check("empty", n-1, PHASE//2+PHASE//(2*n), 0, 0, set())
    print("Strip and phase controls", dict(stats))
    print("Physical length, radius, blocks", *strip_size(PHYSICAL), 2*PHYSICAL//strip_size(PHYSICAL)[0])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact control checks")
    controls()
