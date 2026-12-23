"""Check tangent-bin fibers by lifting free coordinates and summing signed phases."""

from collections import Counter
from itertools import product

import numpy as np

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelblocks import direction_weight
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph import graph, phase
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelguard import selected


def forms(z):
    a, b, c, d = z
    return b*b+2*a*b-a*a-3*(d*d+2*c*d-c*c), a*a+b*b+3*(c*c+d*d)


def linear(z, step):
    u, v, c, w = z
    a, b, r, s = step
    return (v-u)*a+(u+v)*b+3*(c-w)*r-3*(c+w)*s, u*a+v*b+3*c*r+3*w*s


def center(chart, j, triple):
    a, b, c = triple
    s, _ = graph(a, b, c, chart, 1 << j)
    return 4*a+1, 4*b+2*chart[0], 4*c+1, 4*s+2*chart[1]


def lift(z, j, c, w, mode, ratio, gap=0):
    """Solve the height with a tangent condition or prescribed change in x."""
    a = b = 0
    for bit in range(j-2):
        dx, dy = linear(z, (a, b, c, w))
        qx, qy = forms((a, b, c, w))
        if mode == "forward":
            left, right = dx+ratio*qy, dy+2*qy
        elif mode == "reverse":
            left, right = dx-4*qx+ratio*qy, dy-2*qy
        else:
            left, right = dx+2*qx-gap, dy+2*qy
        a += right & (1 << bit)
        b += (left ^ right) & (1 << bit)
    return a, b, c, w


def prediction(x, v, j):
    if v % (1 << (j-4)) == 0:
        return 1
    if v % 4:
        return 0
    return 2*int((v//(v & -v))*x % 8 in (1, 3))


def bins(j, chart, triple, stats):
    q = 1 << (j-2)
    radius = 1 << (j//2-2)
    base = center(chart, j, triple)
    x, y = (v//2 for v in forms(base))
    ratio = 4*y*pow(x, -1, q) % q
    side = min(q, 256)
    c, w = np.indices((side, side), dtype=np.int64).reshape(2, -1)
    if side < q:
        c += side*((3*c+w+chart[0]) % (q//side))
        w += side*((5*c+7*w+chart[1]) % (q//side))
    step = lift(base, j, c, w, "forward", ratio)
    dx, dy = linear(base, step)
    qx, qy = forms(step)
    assert not np.any((dy+2*qy) % q)
    assert not np.any((x*dx-2*y*dy) % q)
    offsets = (dx+2*qx) % q
    central = np.all(np.array(step) % radius == 0, axis=0)
    assert np.array_equal(central, offsets == 0)
    counts = np.bincount(offsets, minlength=q)
    target = np.array([prediction(x, v, j) for v in range(q)])
    assert not np.any(counts[target == 0])
    if side == q:
        assert np.array_equal(counts, target*4*q)
        stats["forward fibers"] += q
    stats["displacements"] += side*side
    stats["noncentral even"] += int(counts[target == 2].sum())
    stats["bad terminal"] += int(counts[q//4::q//4].sum())
    if j <= 8:
        for v, expected in enumerate(target):
            delta = lift(base, j, 0, 0, "address", ratio, v)
            point = tuple(a+4*b for a, b in zip(base, delta, strict=True))
            xx, yy = forms(point)
            assert (xx//2-x-4*v) % (4*q) == (yy//2-y) % (4*q) == 0
            back = lift(point, j, c, w, "reverse", ratio)
            left, right = linear(point, back)
            ax, ay = forms(back)
            assert not np.any((right-2*ay) % q)
            assert not np.any((x*(left-4*ax)-2*y*(right-4*ay)) % q)
            assert np.count_nonzero((left-2*ax-v) % q == 0) == expected*4*q
            stats["reverse fibers"] += 1
    # Parameter residues at exactly the same outputs, without a bin restriction.
    actual = lift(base, j, c, w, "address", ratio)
    dx, dy = linear(base, actual)
    ax, ay = forms(actual)
    assert not np.any((dx+2*ax) % q) and not np.any((dy+2*ay) % q)
    value = (x*dx-2*y*dy) % q
    raw = np.all(np.array(actual) % radius == 0, axis=0)
    assert np.array_equal(raw, value == 0)
    assert np.array_equal(raw, np.all(np.array(actual[:3]) % radius == 0, axis=0))
    stats["coarser errors"] += int(np.count_nonzero(value == q//2))
    stats["height tests"] += raw.size
    stats["opposite orientation"] += int(np.count_nonzero((-base[0]+4*actual[0]) % 4 != 1))


def projected(j, chart, stats):
    period = 1 << j
    k = j//2+1
    point = (1, -2, 3)
    pivot, grad = graph(*point, chart, period)
    beta = tuple(z*pow(grad[3], -1, period) % period for z in grad[:3])
    axes = ((0, 1, 0), (0, 0, 1)), ((1, 0, 0), (1, 1, 2))
    masks = sorted(selected(j))
    allowed = set(masks)
    step = period//8
    hist = [Counter(), Counter()]
    for z in product(range(step), repeat=3):
        freq = tuple(a % 8+8*b for a, b in zip(beta, z, strict=True))
        value = phase((*freq, 1), chart, j)-pivot-sum(a*b for a, b in zip(freq, point, strict=True))
        for t in range(-value % step, period, step):
            weight = direction_weight(j, (value+t) % period)
            if weight:
                for h, (a, b) in zip(hist, axes, strict=True):
                    r = sum(i*l for i, l in zip(a, freq, strict=True)) % period
                    s = sum(i*l for i, l in zip(b, freq, strict=True)) % period
                    h[r, s, t] += weight
        stats["individual phases"] += 1
    for h, (a, b) in zip(hist, axes, strict=True):
        low = sum(i*l for i, l in zip(a, beta, strict=True))
        high = sum(i*l for i, l in zip(b, beta, strict=True))
        for r, s in product(range(low % 8, period, 8), range(high % 8, period, 8)):
            match = (r-low) % (1 << k) == (s-high) % (2 << k) == 0
            expected = int(match)*(1 << (j//2-1))
            assert h[r, s, 0] == expected
        assert all(t == 0 or t not in allowed or value == 0 for (_, _, t), value in h.items())
        stats["projected tests"] += step*step*len(masks)
        stats["wrong offsets"] += sum(t not in allowed and val != 0 for (_, _, t), val in h.items())
    changed = (*beta[:2], (beta[2]+(1 << k)) % period)
    offset = phase((*changed, 1), chart, j)-pivot-sum(a*b for a, b in zip(changed, point, strict=True))
    assert abs(direction_weight(j, offset % period)) == 1
    stats["third-axis counterexamples"] += 1


def guards():
    for j in (6, 8, 10, 12):
        period = 1 << j
        for x in (1, 5):
            odd = [v for v in range(period) if prediction(x, v, j) % 2]
            assert odd == list(range(0, period, period//16))
            for missing in odd[1:]:
                kept = [v for v in odd if v == 0 or v == missing]
                assert sum(prediction(x, v, j) for v in kept) % 2 == 0


if __name__ == "__main__":
    stats = Counter()
    for chart in product(range(2), repeat=2):
        for j in (6, 8, 10, 12):
            for triple in ((0, 0, 0), (3, -1, 2)):
                bins(j, chart, triple, stats)
            if j <= 8:
                projected(j, chart, stats)
    guards()
    print("Linear and projected controls", dict(stats))
