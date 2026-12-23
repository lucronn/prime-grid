"""Joint finite Gaussian sections on a signed band via exact three-dimensional boxes."""

from collections import Counter
from math import gcd
from time import process_time
import sys

from flint import fmpz, fmpz_mat

from prime_norm_window_wheel_quarticgaussian import rows, value
from prime_norm_window_wheel_quarticthreeforms import LOW, HIGH
from quadratic_section import solve_h


def dot(x, y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]


def cross(x, y):
    return (x[1]*y[2]-x[2]*y[1], x[2]*y[0]-x[0]*y[2], x[0]*y[1]-x[1]*y[0])


def add(x, n, y):
    return x[0]+n*y[0], x[1]+n*y[1], x[2]+n*y[2]


def bounds(normal, basis, radius):
    step = dot(normal, basis)
    if step < 0:
        normal = tuple(-x for x in normal)
        step = -step
    assert step and dot(basis, basis)*dot(normal, normal) <= 4*step**2
    return normal, step, radius*sum(map(abs, normal))


def indices(base, rule):
    normal, step, span = rule
    offset = dot(normal, base)
    return range(-((span+offset)//step), (span-offset)//step+1)


def basis_rules(d, v, width, slope, shift):
    scale = 2*v
    matrix = fmpz_mat([[scale, scale*slope, 0], [0, scale*d, 0],
                       [0, scale*shift, width]])
    b1, b2, b3 = [tuple(map(int, b)) for b in matrix.lll().tolist()]
    for j, k, m in (b1, b2, b3):
        assert j % scale == k % scale == m % width == 0
        assert (k//scale-slope*(j//scale)-shift*(m//width)) % d == 0
    n3 = cross(b1, b2)
    assert abs(dot(n3, b3)) == scale**2*d*width
    n2 = cross(n3, b1)
    radius = width*v
    return [(vec, bounds(n, vec, radius)) for vec, n in ((b3, n3), (b2, n2), (b1, b1))]


def box(s, d, v, b, limits, stats):
    j0, j1, k0, k1, h0 = limits
    width = max(j1-j0, k1-k0)
    radius = v*width
    alpha = 1+8*h0
    inv = pow(alpha, -1, d)
    carry, rem = divmod(h0+4*h0*h0+s*s, d)
    assert not rem
    intercept = -carry*inv % d
    slope = -2*s*inv % d
    shift = b*inv % d
    base = (-v*(j0+j1), v*(2*intercept-k0-k1), 0)
    (b3, r3), (b2, r2), (b1, r1) = basis_rules(d, v, width, slope, shift)
    top = indices(base, r3)
    stats["level 3"] += len(top)
    for z3 in top:
        p3 = add(base, z3, b3)
        mid = indices(p3, r2)
        stats["level 2"] += len(mid)
        for z2 in mid:
            p2 = add(p3, z2, b2)
            bottom = indices(p2, r1)
            stats["leaves"] += len(bottom)
            for z1 in bottom:
                j, k, m = add(p2, z1, b1)
                if max(abs(j), abs(k), abs(m)) > radius:
                    continue
                j = (j//v+j0+j1)//2
                k = (k//v+k0+k1)//2
                if j0 <= j <= j1 and k0 <= k <= k1:
                    yield 1+8*(h0+d*k), 4*(s+d*j), m//width


def reference(s, d, v, length, radius, root):
    # Direct inversion of h+4h² over the smaller ring. No high lattice.
    step = 16*d*d//(16*length)
    for w in range(s or d, radius//4+1, d):
        first = 1+8*root[-w*w % length]
        x0 = -radius+(first+radius) % (8*length)
        y = 4*w
        for x in range(x0, radius+1, 8*length):
            high, rem = divmod(x*x+y*y-1, 16*length)
            assert not rem
            for m in range(-v+(high+v) % step, v+1, step):
                yield x, y, m


def aligned(a, panel, actual, stats):
    x = 1 << a
    cube = x**3
    for first, second, m in actual:
        assert first % 8 == 1 and second > 0 and second % 4 == 0
        q, rem = divmod(first*first+second*second-1-m*x*x, cube)
        if rem or q % 2 == 0:
            continue
        t = 1 if q % 4 == 1 else -1
        if (m, t) not in panel:
            continue
        stats["before cutoff"] += 1
        n = (q-t)//4
        if not 0 <= n <= x//4:
            continue
        yield m, t, n, first, second


def label(a, v, actual, stats):
    x = 1 << a
    panel = {(m, (-1)**a*s) for m, s in rows() if abs(m) <= v}
    positions = Counter()
    terminal = Counter()
    primitive = Counter()
    parity_rows = [set(), set()]
    for m, t, n, first, second in aligned(a, panel, actual, stats):
        assert first**2+second**2 == value(a, m, t)+(4*n-x)*x**3
        positions[m, t, n] += 1
        if n == x//4:
            terminal[m, t] += 1
            primitive[m, t] += gcd(first, second) == 1
            parity_rows[second//4 % 2].add((m, t))
            stats["negative terminal"] += first < 0
    for m, t in panel:
        prime = bool(fmpz(value(a, m, t)).is_prime())
        stats["prime"] += prime
        if prime:
            stats["prime even w"] += (m, t) in parity_rows[0]
            stats["prime odd w"] += (m, t) in parity_rows[1]
        stats["ordinary errors"] += terminal[m, t] % 2 != prime
        assert primitive[m, t] % 2 == prime
    stats.update({"rows": len(panel), "terms": sum(positions.values()), "positions": len(positions),
                  "odd": sum(c % 2 for c in positions.values()), "terminal": sum(terminal.values()),
                  "terminal positions": len(terminal), "terminal odd": sum(c % 2 for c in terminal.values()),
                  "even w rows": len(parity_rows[0]), "odd w rows": len(parity_rows[1])})
    assert stats["negative terminal"] and all(parity_rows)


def depth(a, v):
    # Balance the number of prefixes against the total difference bound.
    return min((3*a-4)//2, (4*a-4+(2*v).bit_length()+2)//3)


def sites(s, d, v, b, radius, stats):
    h0 = solve_h(s, 4, 0, d)
    alpha = 1+8*h0
    limits = (int(s == 0), (radius//4-s)//d, -((radius+alpha)//(8*d)),
              (radius-alpha)//(8*d), h0)
    return box(s, d, v, b, limits, stats)


def experiment(a, v):
    x = 1 << a
    d = 1 << depth(a, v)
    length = x*x//16
    b, rem = divmod(length, d)
    assert not rem and x <= d and x**3 % (16*d*d) == 0
    radius = x*x+x-1
    stats = Counter()
    start = process_time()
    root = [0]*length
    for h in range(length):
        root[(h+4*h*h) % length] = h
    reference_time = process_time()-start
    walk_time = 0
    peak = 0

    def matched():
        nonlocal reference_time, walk_time, peak
        for s in range(d):
            before = process_time()
            hits = list(sites(s, d, v, b, radius, stats))
            walk_time += process_time()-before
            before = process_time()
            check = list(reference(s, d, v, length, radius, root))
            reference_time += process_time()-before
            assert sorted(hits) == sorted(check)
            stats["empty"] += not hits
            stats["modular"] += len(hits)
            peak = max(peak, len(hits))
            yield from hits

    label(a, v, matched(), stats)
    assert peak > 1
    print("a,V,D,B,peak", a, v, d, b, peak, dict(stats))
    print("CPU walk, reference, complete", *(round(t, 6) for t in
          (walk_time, reference_time, process_time()-start)))


def scale():
    for a in (LOW, HIGH):
        # Round up the common and single-band balances to integer bit counts.
        power = depth(a, 239)
        separate = (4*a-4+2)//3
        assert power >= a and 2*power+4 <= 3*a
        print("Height, joint bits, separate bits, separate/joint prefix count",
              a, power, separate, 474/2**(power-separate))


if __name__ == "__main__":
    for pair in sys.argv[1:] or ["8,7", "8,239", "9,239", "10,7", "11,7"]:
        experiment(*map(int, pair.split(",")))
    scale()
