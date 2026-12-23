"""Affine pieces for the two matching coordinates of the whole-row input."""

from collections import Counter, defaultdict
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import multiplicities
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import up
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections import levels


def exponents(a, r):
    n = 4*a*a+2*a+r*r
    e = r*(r+4*a+1)//2-2*a*a-a
    return n, e


def rectangle(s, z, width):
    """Invert the low width+1 height bits and width address bits."""
    a, r = 0, s % 2
    for i in range(width):
        n, e = exponents(a, r)
        da = ((s-n) >> (i+1)) & 1
        dr = (((z-e) >> i) & 1) ^ da
        a += da << i
        r += dr << (i+1)
    return a, r


def solve(s, z, b, l, r):
    """For compatible r, recover a by its odd-derivative equation."""
    a = 0
    for i in range(max(b-1, l)):
        n, e = exponents(a, r)
        delta = (s-n)//2 if b > l else z-e
        a += ((delta >> i) & 1) << i
    return a


def pieces(s, z, b, l):
    if not (b or l):
        yield 0, 0, 1, 1, 0
        return
    fixed = min(b, l+1)
    start = rectangle(s, z, fixed-1)[1] if fixed else 0
    k = max(1, fixed, max(b, l)//2)
    h, period = 1 << k, 1 << max(b-1, l)
    for r in range(start, h, 1 << fixed):
        a = solve(s, z, b, l, r)
        if b > l:
            slope = -(r*h+h*h//2)*pow(4*a+1, -1, period) % period
        else:
            slope = (solve(s, z, b, l, r+h)-a) % period
        yield a, r, period, h, slope


def complete(b, l, stats):
    nr, ne = 1 << b, 1 << l
    na, nt = 1 << max(b-1, l), 1 << max(b-1, l+1)
    count = 0
    for s in range(nr):
        for z in range(ne):
            part = list(pieces(s, z, b, l))
            if b > l:
                power = max(0, b//2-l-1)
            elif l:
                power = max(1, l//2, b)-b
            else:
                power = 0
            assert len(part) == 1 << power
            if not l and b:
                assert len({row[-1] for row in part}) == 1 << max(0, b-2-b//2)
            stats["labels"] += 1
            stats["pieces"] += len(part)
            for a, r, period, h, slope in part:
                assert period == na and nt % h == 0
                for j in range(nt//h):
                    n, e = exponents((a+j*slope) % na, r+j*h)
                    assert (n % nr, e % ne) == (s, z)
                    count += 1
                if b > l and b % 2 and h*h < nr:
                    raw = -r*h*pow(4*a+1, -1, period)
                    assert exponents(a+raw, r+h)[0] % nr != s
                    stats["missing square"] += 1
                if power and h > 2:
                    step = h//2
                    diff = solve(s, z, b, l, r+step)-a
                    n, e = exponents(a+2*diff, r+h)
                    assert (n % nr, e % ne) != (s, z)
                    stats["short step"] += 1
    assert count == na*nt
    stats["box points"] += count


def expand(b, l, limit):
    """Generate terms directly from the lattice, including signed indices."""
    series = defaultdict(list)
    bound = isqrt(limit)
    for s in range(1 << b):
        for z in range(1 << l):
            for a, r, period, h, slope in pieces(s, z, b, l):
                for j in range(-((bound+r)//h), (bound-r)//h+1):
                    t = r+j*h
                    radius = isqrt(4*(limit-t*t)+1)
                    offset = 4*(a+j*slope)+1
                    first = -((radius+offset)//(4*period))
                    last = (radius-offset)//(4*period)
                    for i in range(first, last+1):
                        n, e = exponents(a+j*slope+i*period, t)
                        assert (n % (1 << b), e % (1 << l)) == (s, z)
                        assert 0 <= n <= limit
                        series[n].append(e)
    return series


def compare():
    reference = factor(1024)
    signed = {(n, e) for n, row in reference.items() for e, _ in row}
    for b, l in [(b, 0) for b in range(1, 11)]+[(l+1, l) for l in range(1, 7)]:
        series = expand(b, l, 1024)
        assert sum(map(len, series.values())) == len(signed)
        assert {(n, e) for n, row in series.items() for e in row} == signed
        for n, e in signed:
            h, x = 1024-3*n, 17+3*e
            s, z = h % (1 << b), x % (1 << l)
            assert (1024-s)*pow(3, -1, 1 << b) % (1 << b) == n % (1 << b)
            assert (z-17)*pow(3, -1, 1 << l) % (1 << l) == e % (1 << l)
            if b == l+1:
                a, r = rectangle(n, e, l)
                assert (n-exponents(a, r)[0]) % (1 << b) == 0
                assert (e-exponents(a, r)[1]) % (1 << l) == 0
    print("Physical terms per expansion, comparisons", len(signed), 16*len(signed))
    return signed


def projected(left, right, height, center, stride):
    """Join by low labels and signed high quotients with common shifts."""
    results, missing = Counter(), Counter()
    for m, values in right.items():
        if 3*m > height:
            continue
        u, s = divmod(height-3*m, 8)
        for f in values:
            v, z = divmod(center+3*f, 4)
            # Nonconstant synthetic monomial translations, common to both sides.
            dh, dx = 2*z-s, z-3*s
            for address in left.get((s, z, u-dh), ()):
                gap = address-(v-dx)
                if gap % (stride//4) == 0:
                    results[gap//(stride//4)] += 1
                wrong = address+dx-(center//4+3*(f//4))
                if wrong % (stride//4) == 0:
                    missing[wrong//(stride//4)] += 1
    return results, missing


def tree(wheel, k, d, s):
    size, q = wheel << k, 1 << s
    limit = size//2-1
    stride = size//q
    reference = factor(limit)
    first = expand(3, 2, limit)
    left = defaultdict(list)
    for n, terms in first.items():
        u, residue = divmod(n, 8)
        for e in terms:
            w, z = divmod(e, 4)
            left[residue, z, u-2*z+residue].append(w-z+3*residue)
    right = expand(4, 0, limit//3)
    stats = Counter()
    for y in range(2*up(175*size, 2048), size, 2):
        if not y % 3:
            continue
        raw = coefficients(reference, y)[0]
        for x0 in range(1, stride, 4):
            norm = 2*y*y-x0*x0
            if (norm+1) % (2 << d) != 1 << d or gcd(norm, wheel) > 1:
                continue
            center = (x0-1)//4
            period = stride//4
            actual, wrong = projected(left, right, y//2-1, center, period)
            expected = Counter({(e-center)//period: c for e, c in raw.items()
                                if (e-center) % period == 0})
            assert actual == expected
            indices = []
            for i in range(-2*q, 2*q):
                x = x0+i*stride
                n = 2*y*y-x*x
                if n > 0 and x % 3 and multiplicities(x, y, n)[0]:
                    indices.append(i)
            correct = levels(indices, 4*q)
            assert levels(list(actual.elements()), 4*q) == correct
            bad = levels(list(wrong.elements()), 4*q)
            stats["no carry"] += sum(a != b for a, b in zip(bad, correct, strict=True))
            stats["roots"] += 1
            stats["nodes"] += len(correct)
            stats["hits"] += sum(actual.values())
    return stats


def overlaps(signed):
    # Compare a direct exponent difference with the two coefficients of U^2.
    for period in (None, 128):
        slots = defaultdict(list)
        for n, e in signed:
            s, z = n % 8, e % 4
            h, address = n//8+s-2*z, e//4-z+3*s
            slots[h, address if not period else address % period].append((n, e))
        collisions = private = 0
        for group in slots.values():
            private += len(group) == 1
            for j, (n, e) in enumerate(group):
                for m, f in group[:j]:
                    dl, dw = 4*(n-m), 8*(e-f)
                    assert (2*dl+dw, dl+dw) != (0, 0)
                    assert (n//8-m//8) == (m % 8-n % 8)+2*(e % 4-f % 4)
                    delta = e//4-f//4-(e % 4-f % 4)+3*(n % 8-m % 8)
                    assert delta == 0 if not period else delta % period == 0
                    collisions += 1
        repeated = Counter({key: 2*len(group) for key, group in slots.items()})
        assert all(v % 2 == 0 for v in repeated.values())
        print("Address period, private terms, colliding pairs", period, private, collisions)


if __name__ == "__main__":
    for depths in ([(b, 0) for b in range(1, 11)],
                   [(b, l) for b in range(6) for l in range(6)]):
        counts = Counter()
        for b, l in depths:
            complete(b, l, counts)
        print("Complete", dict(counts))
    overlaps(compare())
    totals = Counter()
    for shape in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        totals.update(tree(*shape))
    assert totals["nodes"] == 118960 and totals["no carry"]
    print("Trees", dict(totals))
