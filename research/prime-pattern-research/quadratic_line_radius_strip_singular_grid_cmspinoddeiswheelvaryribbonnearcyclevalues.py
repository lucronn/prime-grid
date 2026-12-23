"""Compare integer evaluations, formal mask jets and the index of the resulting kernel."""

from collections import Counter
from math import log2
from random import Random

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclecompact import unit_root
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclemoving import expansions, log_index


def direct_row(base, x, d, b, k, p, t, low, high):
    q = 4*b
    modulus = 1 << q
    label = base+((high << (2*k+3))-(low << (d+1)))*pow(p, -1, 2*modulus)
    end = x+(t << b)
    y = unit_root(label, x, q)
    z = unit_root(label, end, q)
    diff = (end-x, end*end-x*x, z-y, end*z-x*y)
    return [c*v % modulus for c in (1, low) for v in diff]


def panel(b, d, rng, stats):
    k, q, p = d+4, 4*b, 67*71
    base = (rng.randrange(1, 1 << (d+3), 2) << d)-1
    x = rng.randrange(1, 1 << b, 2)
    series = expansions(base, x, k, d, b, p, q)
    formal = 16*b-2*d-2
    rectangle = {(t, low): direct_row(base, x, d, b, k, p, t, low, 0)
                 for t in (1, 2, 3) for low in (0, 1, 2)}
    assert log_index(list(rectangle.values()), 8, q) == formal-6
    for limit_t, limit_d in ((2, 2), (3, 1)):
        weak = [row for (t, low), row in rectangle.items() if t <= limit_t and low <= limit_d]
        assert log_index(weak, 8, q) < formal-6
        stats["incomplete rectangles"] += 1
    for v in range(4):
        for u in range(v, 4):
            h = v+u+int(v == u)
            if 2*b-d-1 < h+2:
                continue
            shifts = [rng.randrange(1, 40, 2) << j for j in (v, u, u+1)]
            full, short = [], []
            for mask in range(8):
                low = sum(z for i, z in enumerate(shifts) if mask >> i & 1)
                high = 13*(mask & 1)+7*((mask >> 1) & 1)+19*(mask >> 2)
                for t in (-5, -1, 1, 2, 3, 12):
                    row = direct_row(base, x, d, b, k, p, t, low, high)
                    predicted = [sum(c*t**j*low**i*high**l for (j, i, l), c in col.items() if j)
                                 % (1 << q) for col in series]
                    assert row == predicted
                    assert row == direct_row(base, x, d, b, k, p, t, low, 0)
                    full.append(row)
                    if 1 <= t <= 3:
                        short.append(row)
            expected = formal-4-2*v-2*h
            assert log_index(full, 8, q) == expected
            assert log_index(short, 8, q) == expected
            assert log_index(full+list(rectangle.values()), 8, q) == formal-6
            stats["panels"] += 1
            stats["rows"] += len(full)
            stats["tied"] += v == u
            stats["wall"] += 2*b-d-1 == h+2
            stats["Taylor tie"] += 3*b == 2*d-1


def physical():
    k = 166096404
    d = k-2047
    for b in (103811525, 103811526, 103811527):
        assert 3*b <= 2*d-1 and 2*b-d-1 >= 3
        index = 16*b-2*d-2
        # Product of four relative real weights is 81/8192, used in both D blocks.
        log_scale = 12*k+4*4067+2*log2(81/8192)
        formal = 4*b-(index+log_scale)/8-3.25
        integer = formal+6/8
        # In the eighth power the LLL factor cancels the weight denominator (8192^2).
        power = 8*(4*b-1)-(index-6)-12*k-4*4067
        assert (81**2 < 1 << max(power, 0)) == (b >= 103811526)
        print("b, formal spare, integer spare", b, round(formal, 6), round(integer, 6))


if __name__ == "__main__":
    rng = Random(105004)
    stats = Counter()
    for b, d in ((19, 29), (19, 30), (26, 40), (34, 52)):
        panel(b, d, rng, stats)
    assert stats["wall"] and stats["Taylor tie"]
    print("integer mask controls", dict(stats))
    physical()

