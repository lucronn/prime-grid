"""Exact partial-coordinate lookup. Full slot scans are miniature controls or fallback."""

from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt, prod
from random import Random

from quadratic_gram import det, reduce_rows
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle import addresses
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclerow import simple_roots
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridge import sums
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonpatch import odd_root


def centered(a, modulus):
    return (a+modulus//2) % modulus-modulus//2


def radius(vector, size):
    return sum(map(abs, vector))*size


def phase(vector, size, modulus, c, q, offsets):
    """Return the bin count, tick shift, constant and singleton tick residues."""
    unit = size**2//64
    ticks = modulus//unit
    height = radius(vector, size)
    assert height >= 1024*unit
    width = 1 << ((height+unit-1)//unit+25).bit_length()
    bins = ticks//width
    assert bins >= 4 and ticks == bins*width
    guard = sum(offsets).bit_length()
    quantum = max(1, unit >> guard)
    gain = (vector[0]*q % modulus)//quantum*quantum
    bias = (vector[0]*c % modulus)//unit
    weights = [(gain*d//unit) % ticks for d in offsets]
    return bins, width, bias, weights


def buckets(basis, size, modulus, c, q, offsets):
    """Three bins per axis, with both half masks kept even at repeated keys."""
    cut = len(offsets)//2
    axes = []
    for vector in basis:
        bins, width, bias, weights = phase(vector, size, modulus, c, q, offsets)
        left = [(-(bias+h)//width) % bins for h in sums(weights[:cut])]
        right = [(h//width) % bins for h in sums(weights[cut:])]
        axes.append((bins, left, right))
    (nx, left_x, right_x), (ny, left_y, right_y) = axes
    table = defaultdict(list)
    for high, key in enumerate(zip(right_x, right_y)):
        table[key].append(high << cut)
    for low, (x, y) in enumerate(zip(left_x, left_y)):
        for i, j in product((-1, 0, 1), repeat=2):
            key = (x+i) % nx, (y+j) % ny
            for high in table.get(key, ()):
                yield low+high


def lift(basis, modulus, shift):
    """Invert both centered determinants as an exact affine lattice point."""
    w, z = basis
    a = centered(w[0]*shift, modulus)
    b = centered(z[0]*shift, modulus)
    i, ir = divmod(a*z[0]-b*w[0], modulus)
    j, jr = divmod(a*z[1]-b*w[1], modulus)
    assert not ir and not jr
    return i, j


def line(basis, modulus, shift, size, x0, y0, stride, label):
    """When w is short, solve the physical quadratic on one line per offset."""
    w, z = basis
    value = w[0]*shift
    target = centered(value, modulus)
    if abs(target) > radius(w, size):
        return
    level = (target-value)//modulus
    i, j = level*z[0], shift+level*z[1]
    length = w[0]**2+w[1]**2
    step = (i*w[0]+j*w[1]+length//2)//length
    i, j = i-step*w[0], j-step*w[1]
    x, y = x0+stride*i, y0+4*stride*j
    dx, dy = stride*w[0], 4*stride*w[1]
    a = 4*dx*dx+3*dy*dy
    b = 4*x*dx+3*y*dy
    square = b*b-a*(4*x*x+3*y*y-label)
    if square < 0:
        return
    root = isqrt(square)
    if root*root != square:
        return
    for signed in {root, -root}:
        t, rem = divmod(signed-b, a)
        if not rem:
            yield i+w[0]*t, j+w[1]*t


def high_anchors(k, d, r, base, step, shifts, x0, candidate, stats):
    """Group all compatible miniature anchors by reducing each true norm once."""
    stride = 1 << r
    anchor_step = step << (2*r-d+1)
    first = (-base)//anchor_step+1
    last = ((1 << (2*k))-1-base-step*shifts[-1])//anchor_step
    assert first <= 0 <= last
    stats["compatible anchors"] += last-first+1
    slots = defaultdict(list)
    for mask, shift in enumerate(shifts):
        label = base+step*shift
        slots[label % anchor_step].append((mask, label))
    truth = []
    square = (base-4*x0*x0)*pow(3, -1, 8*stride) % (8*stride)
    classes = {v % (4*stride) for v in simple_roots(1, 0, -square, r+3)}
    assert len(classes) == 2
    for start in classes:
        for y in range(start, 1 << k, 4*stride):
            for x in range(x0, 1 << (k-1), stride):
                value = 4*x*x+3*y*y
                for mask, label in slots.get(value % anchor_step, ()):
                    high = (value-label)//anchor_step
                    if first <= high <= last:
                        truth.append((high, mask, x, y))
    stats["group records"] += len(truth)
    stats["ambiguous groups"] += len(truth) > 1
    if candidate is None:
        stats["uncapped groups"] += 1
    else:
        assert truth == [candidate]
        stats["singleton groups"] += 1
        stats["nonzero high predictions"] += candidate[0] != 0


def lookup(k, d, r, base, step, primes, lows, shifts, x0, stats, audit=False):
    p = prod(primes)
    stride = 1 << r
    shared = 1 << (d+1)
    size = 1 << (k-r-1)
    modulus = stride//2
    assert r <= d-2 and size >= 8 and modulus >= 4096*size**2
    square = (base-4*x0*x0)*pow(3, -1, 8*stride) % (8*stride)
    y0 = odd_root(square, 1, r+2)-(1 << k)
    value, rem = divmod(p*(4*x0*x0+3*y0*y0-base), 8*stride)
    assert not rem and y0 % 4 == 1
    inverse = pow(3*p*y0, -1, modulus)
    c = -inverse*value % modulus
    if audit:
        high_step = step << (2*r-d+1)
        low_base = base % high_step
        low_value = p*(4*x0*x0+3*y0*y0-low_base)//(8*stride)
        assert c == -inverse*low_value % modulus
    s = -inverse*p*x0 % modulus
    q = -inverse*(shared//(8*stride)) % modulus
    basis = reduce_rows(((1, s), (0, modulus)), stats)
    assert det(basis) == modulus
    offsets = [lows[1 << i]//shared for i in range(len(primes))]
    assert sums(offsets) == [u//shared for u in lows]
    w, z = basis
    short = w[0]**2+w[1]**2 < (16*size)**2
    if short:
        stats["short"] += 1
        masks = range(len(shifts))
    else:
        masks = list(buckets(basis, size, modulus, c, q, offsets))
        assert len(set(masks)) == len(masks)
        stats["bucket pairs"] += len(masks)
        stats["multiple"] += len(masks) > 1
        stats["empty"] += not masks
    found = []
    candidate = None
    for mask in masks:
        label = base+step*shifts[mask]
        shift = (c+q*(lows[mask]//shared)) % modulus
        if short:
            points = line(basis, modulus, shift, size, x0, y0, stride, label)
        else:
            i, j = lift(basis, modulus, shift)
            assert max(abs(i), abs(j)) < 14*size and (j-s*i-shift) % modulus == 0
            points = [(i, j)]
        for i, j in points:
            if not (0 <= i < size and 0 <= j < size):
                continue
            x, y = x0+stride*i, y0+4*stride*j
            if audit and not short and len(masks) == 1:
                high, rem = divmod(4*x*x+3*y*y-low_base-step*shifts[mask], high_step)
                assert not rem
                candidate = high, mask, x, abs(y)
            if 4*x*x+3*y*y == label:
                found.append((mask, x, abs(y), gcd(x, y) == 1))
                stats["fallback hits" if short else "fast hits"] += 1
                stats["lost without negative sign"] += y < 0
                if not short and mask:
                    zero = lift(basis, modulus, c)
                    stats["lost without offsets"] += zero != (i, j)
    stats["probes"] += 1
    if audit:
        high_anchors(k, d, r, low_base, step, shifts, x0, candidate, stats)
    return sorted(found)


def direct(k, r, base, step, shifts, x0):
    found = []
    for x in range(x0, 1 << (k-1), 1 << r):
        for mask, shift in enumerate(shifts):
            residual = base+step*shift-4*x*x
            if residual <= 0:
                continue
            y = isqrt(residual//3)
            if 3*y*y == residual:
                found.append((mask, x, y, gcd(x, y) == 1))
    return sorted(found)


def panels(k, d, r, wheel):
    rng = Random(1000*k+wheel)
    stats = Counter()
    primes = (257, 263, 269, 281, 293, 311)
    shared = 1 << (d+1)
    step = shared*wheel
    limit = 1 << (2*k)
    _, lows, shifts = addresses(step, 8*limit, 256, primes, [1]*len(primes))
    for mask in range(len(shifts)):
        x = rng.randrange(4 << (k-4), 6 << (k-4), 2)+1
        if x % 3 == 0:
            x += 2
        value = ((1 << d)-1-4*x*x)*pow(3, -1, shared) % shared
        roots = simple_roots(1, 0, -value, d+1)
        y = rng.choice(roots) % (1 << d)+(rng.randrange(1 << (k-d-2)) << d)
        base = 4*x*x+3*y*y-step*shifts[mask]
        assert 0 < base and base+step*shifts[-1] < limit and base % 24 == 7
        for trial in (x, x+2, rng.randrange(1, 1 << r, 2)):
            x0 = trial % (1 << r)
            actual = lookup(k, d, r, base, step, primes, lows, shifts, x0, stats,
                            audit=trial == x)
            truth = direct(k, r, base, step, shifts, x0)
            assert actual == truth
            if trial == x:
                assert (mask, x, y, gcd(x, y) == 1) in truth
            stats["gcd rejections"] += sum(not v[-1] for v in truth)
    print("k, d, r, wheel", k, d, r, wheel, dict(stats))
    return stats


def controls():
    rng = Random(19717)
    stats = Counter()
    for t in (6, 12, 21):
        size = 1 << t
        modulus = size*size << 14
        for trial in range(48):
            s = rng.randrange(1, modulus, 2)
            basis = reduce_rows(((1, s), (0, modulus)), stats)
            w, z = basis
            if w[0]**2+w[1]**2 < (16*size)**2:
                continue
            offsets = [rng.randrange(1, 5000) for _ in range(8)]
            if trial % 4 == 0:
                offsets[1] = offsets[0]
            q = rng.randrange(-modulus, modulus)
            shifts = sums(offsets)
            mask = rng.randrange(len(shifts))
            i, j = rng.choice((0, size-1)), rng.choice((0, size-1))
            c = j-s*i-q*shifts[mask]
            visited = list(buckets(basis, size, modulus, c, q, offsets))
            assert len(visited) == len(set(visited)) and mask in visited
            assert lift(basis, modulus, c+q*shifts[mask]) == (i, j)
            expected = set()
            for slot, offset in enumerate(shifts):
                shift = c+q*offset
                if all(abs(centered(v[0]*shift, modulus)) <= radius(v, size) for v in basis):
                    expected.add(slot)
            assert expected <= set(visited)
            for slot in visited:
                i, j = lift(basis, modulus, c+q*shifts[slot])
                assert max(abs(i), abs(j)) < 14*size
            stats["panels"] += 1
            stats["inspected"] += len(shifts)
            stats["exact projections"] += len(expected)
            stats["bucket pairs"] += len(visited)
            stats["repeated keys"] += len({shifts[v] for v in visited}) < len(visited)
    print("phase controls", dict(stats))
    assert stats["repeated keys"] and stats["bucket pairs"] > stats["exact projections"]


def wide():
    """Exercise the full phase width and mask count without a physical anchor."""
    rng = Random(731)
    t = 4200
    size = 1 << t
    modulus = size*size << 193
    h = 1 << (t+96)
    basis = ((h+1, 1), (-2, 2*(h-1)))
    assert det(basis) == modulus
    s = pow(h+1, -1, modulus)
    offsets = [rng.getrandbits(4063) for _ in range(24)]
    assert sum(offsets) < 1 << 4068
    q = (rng.getrandbits(2*t) | 1) << (t-2048)
    target = 0x96AC57
    delta = sum(d for j, d in enumerate(offsets) if target >> j & 1)
    c = size-1-q*delta-s*(size-1)
    visited = list(buckets(basis, size, modulus, c, q, offsets))
    assert target in visited and lift(basis, modulus, c+q*delta) == (size-1, size-1)
    print("wide synthetic", (modulus//(size**2//64)).bit_length()-1,
          "ticks bits", len(visited), "visits", target)


if __name__ == "__main__":
    controls()
    wide()
    total = Counter()
    for k, d, r in ((26, 23, 21), (34, 31, 27)):
        for wheel in (3, 105):
            total.update(panels(k, d, r, wheel))
    assert all(total[key] for key in ("fast hits", "fallback hits", "empty",
                                      "lost without negative sign", "lost without offsets",
                                      "singleton groups", "uncapped groups"))
    print("total", dict(total))
