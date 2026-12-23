"""Affine guesses for the low bits of one coordinate on the complete radius."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt

from flint import arb, ctx

from quadratic_line_cartier import ideal_points
from quadratic_line_proth_fold import K_BITS, X_BITS
from quadratic_line_radius import H
from quadratic_line_radius_occupancy import squarefree_part


@cache
def short_step(slope, h):
    cap = isqrt(h)
    choices = []
    for a in range(1, cap+1):
        b = (a*slope+h//2) % h-h//2
        choices.append((abs(b), a, b))
    _, a, b = min(choices)
    assert abs(b)*cap <= h
    return a, b


def points(width, lt):
    for u in range(1, isqrt(width-2)//lt+1, 2):
        label = (width-1)**2-width*(lt*u)**2
        for x, y in ideal_points(label):
            if y % 2:
                yield u, x if x % 4 == 1 else -x, y


def projections(data):
    yield (8, 1, 1), [(u, y, x) for u, x, y in data]
    for a, b in ((1, 0), (0, 1), (1, 1), (3, -1)):
        yield (1, 8, a*a+8*b*b), [(u, a*x+8*b*y, a*y-b*x) for u, x, y in data]


def ideal_index(d, *generators):
    """Gcd of two-row minors, allowing the half-integral basis."""
    columns = []
    for a, b in generators:
        if d % 4 == 3:
            x, y = a-b, 2*b
            columns.extend(((x, y), (-(d+1)//4*y, x+y)))
        else:
            columns.extend(((a, b), (-d*b, a)))
    return gcd(*(a*y-b*x for (a, b), (x, y) in combinations(columns, 2)))


def separation(q, weight, norm, row, stats):
    d, scale = squarefree_part(weight*q)
    modulus = ((q, 0), (0, scale))
    size = ideal_index(d, *modulus)
    assert size >= q
    for (a, v), (b, w) in combinations(row, 2):
        z1 = a, v*scale
        z2 = b, w*scale
        assert z1 != z2 and (a-b) % q == 0
        assert ideal_index(d, z1) == ideal_index(d, z2) == norm
        common = ideal_index(d, *modulus, z1)
        assert common == ideal_index(d, *modulus, z2)
        shared = ideal_index(d, z1, z2)
        assert shared % common == 0
        delta = (a-b)**2+weight*q*(v-w)**2
        assert delta <= 4*norm and delta % (size*(shared//common)) == 0
        stats["gcd checks"] += 1
        stats["half integral"] += d % 4 == 3
        stats["common factors"] += common > 1


def scan(width, h, lt, weights, data, stats):
    left, right, g = weights
    coeff = g*width*lt*lt
    for slope in range(h):
        a, b = short_step(slope, h)
        divisor = gcd(2*a, b)
        aa, bb = 2*a//divisor, b//divisor
        q = aa*aa*coeff+left*bb*bb
        lines = defaultdict(list)
        intercepts = defaultdict(set)
        scaled = defaultdict(set)
        for i, (u, z, v) in enumerate(data):
            index = (u-1)//2
            guess = (z-slope*index) % h
            raw = a*z-b*index
            assert (raw-a*guess) % h == 0
            r = aa*z-bb*u
            assert divisor*r == 2*raw-b
            dot = aa*coeff*u+left*bb*z
            norm = q*g*(width-1)**2-left*coeff*r*r
            assert dot*dot+right*q*v*v == norm
            assert q*u == aa*dot-left*bb*r and q*z == bb*dot+aa*coeff*r
            lines[r].append((dot, v))
            intercepts[guess].add(i)
            scaled[raw % h].add(i)
            stats["identities"] += 1
        for guess, exact in intercepts.items():
            possible = scaled[a*guess % h]
            recovered = {i for i in possible
                         if (data[i][1]-slope*((data[i][0]-1)//2)-guess) % h == 0}
            assert recovered == exact
            stats["occupied intercepts"] += 1
            stats["false converse"] += possible != exact
            stats["nonunit scalings"] += gcd(a, h) > 1
            stats["multiple lines"] += len({aa*data[i][1]-bb*data[i][0] for i in exact}) > 1
        for r, row in lines.items():
            if len(row) >= 2:
                norm = q*g*(width-1)**2-left*coeff*r*r
                separation(q, right, norm, row, stats)
                stats["colliding lines"] += 1
        stats["directions"] += 1


def controls():
    stats = Counter()
    for k, wheel, t in product((3, 6), (1, 7), (1, 3, 5, 7)):
        h = 2**(4*k//3)
        width = 2*4**k
        data = list(points(width, wheel*t))
        stats["points"] += len(data)
        for weights, rows in projections(data):
            scan(width, h, wheel*t, weights, rows, stats)
    assert all(stats[key] for key in ("gcd checks", "false converse", "common factors",
                                      "multiple lines", "nonunit scalings"))
    print("Affine coordinate controls", dict(stats))
    planted = Counter()
    separation(3, 1, 12, [(3, 1), (-3, 1)], planted)
    assert planted["half integral"] == 1
    print("Planted half-integral basis", dict(planted))


def price():
    hidden = K_BITS-H-36
    h_bits = 4*K_BITS//3
    for g_bits in (0, 200_000):
        cap = 13_463_625-g_bits//4
        term = cap+g_bits//2+X_BITS-h_bits
        assert term == hidden+1-cap
        line_bits = term+2
        # The prime power straddling the gcd threshold has fewer than 2^29 allocations.
        coeff = g_bits+X_BITS+2*H+28
        q_bits = 1+max(2*(cap+1)+coeff, 3+2*(h_bits-cap))
        assert q_bits+g_bits+2*X_BITS < 2**29-1
        gcd_bits = 2+g_bits+2*X_BITS
        cost = (gcd_bits+25)//26+356_000+29+3
        form_bits = g_bits+4 if g_bits else 0
        saving = hidden-line_bits-cost-form_bits-13-10
        assert saving == (73_223 if g_bits else 330_919)
        print("Norm bits, scaling exponent, wraps, q, ideal price, saving",
              g_bits, cap, line_bits, q_bits, cost, saving)
    # Reduced norm of the balanced determinant after common ideal removal.
    minimum = X_BITS-29
    crossing = 1+2*(h_bits+1)-minimum
    assert crossing == 55_365_503
    ln2 = arb(2).log()
    log_q = 25*ln2
    first = 2*ln2*(2**10/ln2**2+2**25/log_q**2*(1+2/log_q/(1-3/(10*ln2))))
    rest = ((arb(3)/2)**25+36*(arb(4)/3)**25)/log_q
    assert first < 190_000 and rest < 4_300
    assert (crossing+24)//25+194_300+29+29+3 < 2_410_000
    print("Shortened divisor contributions", first.str(12), rest.str(12))
    assert 2*(X_BITS+h_bits+4-h_bits-1) < 2**29
    debit = 26_927_249-10-36-2_410_000-13
    assert debit == 24_517_190
    gap = 26_927_249-24_510_000
    assert gap > 2301*1024
    level = 460
    loss = arb("9.636613")/(arb(".3115")*(level-20)*arb(2).log())
    endpoint = arb(2)**(10+36+2*level-1024)*(1+level*arb(2).log())**2
    assert loss+endpoint < arb(".102")
    print("Scattered seed-bit fallback", (loss+endpoint).str(12))


if __name__ == "__main__":
    ctx.threads = 1
    controls()
    with ctx.workprec(128):
        price()
