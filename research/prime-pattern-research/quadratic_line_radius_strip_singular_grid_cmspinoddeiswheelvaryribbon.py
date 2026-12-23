"""Gap factors, mixed costs, signed limbs, coefficient recurrence and decoding."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycoset import eta
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough import ordinary
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarythintest import BITS, LOG_LO, LOG_HI
from structure import primes_through
from theta_decode import Field, decode, moments


WIDTH = 1 << 27


def gap_control():
    # Local pair ratios for a fixed unit slope or a fresh unrestricted slope.
    fixed = (5, 7)
    primes = [p for p in primes_through(64) if p > 3]
    local = {}
    for p in primes:
        for hit in (False, True):
            slopes = (1,) if p in fixed else range(p)
            count = sum(1 for a in range(1, p) for w in slopes if (a-w*int(not hit)) % p)
            local[p, hit] = F(count*p, len(slopes)*(p-1)**2)
    base = prod(local[p, False] for p in primes)
    expansion = {1: base}
    for p in primes:
        increment = F(1, p-2 if p in fixed else p-1)
        expansion.update({d*p: v*increment for d, v in expansion.items() if d*p < 64})
    ratios = [prod(local[p, g % p == 0] for p in primes) for g in range(1, 64)]
    for n in range(2, 65):
        direct = sum((n-g)*ratios[g-1] for g in range(1, n))
        lifted = 0
        for d, value in expansion.items():
            hits = (n-1)//d
            count = hits*n-d*hits*(hits+1)//2
            assert d*count <= comb(n, 2)
            lifted += value*count
        assert lifted == direct
    print("Gap weights", len(ratios), "widths", 63, "C bits",
          prod(p for p in primes_through(97) if p > 3).bit_length())


def prices():
    # The 355/113 upper on pi gives a directed bound on the infinite tail.
    mean = WIDTH*(3/(BITS*LOG_HI)-F(1, 1 << 1000))
    rate = 3/((BITS-33)*LOG_LO)
    tail = F(355, 113)**2/9-1
    false = WIDTH*(3*tail/((BITS-33-256)*LOG_LO)+F(1, 1 << 126))
    for k in range(12):
        for f in range(12):
            success = F(k, k+f) if 1 <= k+f <= 4 else 0
            assert F(2*k-comb(k, 2)-2*f, 3) <= success
            assert F(9*k-5*comb(k, 2)-6*f, 13) <= success
    print("Rates", float(mean), float(false), "tail", float(tail))
    for multiplier in (F("1.011"), F("1.006")):
        pairs = comb(WIDTH, 2)*rate**2*multiplier
        loss = F(".002002")
        first = (2*mean-pairs-2*false)/3-loss
        second = (9*mean-5*pairs-6*false)/13-loss
        assert second >= first > F(1, 2)
        print("Pair multiplier", float(multiplier), "pairs", float(pairs),
              "floors", float(first), float(second))


def limb_check():
    stats = Counter()
    for p in (5, 11):
        q = p*p
        c = 5
        y = 1 << 16
        h0 = 16*y
        for a in (0, 1, q//2, q-1):
            t0, v = divmod(a*y, q)
            # The last value deliberately forces wrapping in the miniature.
            for u in (0, 1, 3, y-t0+1):
                wrap, t = divmod(t0+u, y)
                w = h0+c*(1+2*t)
                h = 16*q+2*c*(a-wrap*q)
                lo = c*(q*(1+2*u)-2*v)
                assert q*w == h*y+lo
                stats["wrap"] += wrap
                if wrap:
                    continue
                low = 1 << 13
                assert 7*abs(lo) < y
                # Recompute on a wider low base when the toy dither needs it.
                while 7*abs(lo) >= low:
                    low *= 2
                middle = y//low
                for cap in (0, 1, y-1, y//2):
                    top = 30000*y+cap
                    x, rest = divmod(top, y)
                    m, l = divmod(rest, low)
                    for i in range(8):
                        carry, last = divmod(l-i*lo, low)
                        borrow, mid = divmod(m+carry, middle)
                        actual = (x-i*h+borrow)*y+mid*low+last
                        assert actual == top-i*q*w
                        stats["digits"] += 1
                        stats["high carry"] += borrow > 0
                        stats["high borrow"] += borrow < 0
    assert all(stats[key] for key in ("wrap", "high carry", "high borrow"))
    print("Limbs", dict(stats))


def series(field, generator):
    stats = Counter()
    for w in (7, 9, 13, 21):
        for tail in (0, 1, w//2, w-1):
            top = 7*w+tail
            center = 96*top+79
            positions = [i for i in range(8) if ordinary(center-96*i*w)]
            answer = moments(field, generator, positions, 4)
            # Generate the numerator by Euler times Jacobi, with signed weights.
            tape = [eta(96*j+79)//4 % 2 for j in range(top+1)]
            for j, target in enumerate(answer):
                weight = field.power(generator, 2*j+1)
                series = tape.copy()
                for k in range(w, top+1):
                    series[k] ^= field.mul(weight, series[k-w])
                assert series[-1] == target
                stats["geometric sums"] += 1
            if len(positions) <= 4:
                assert decode(field, generator, answer) == tuple(positions)
                stats["decodable rows"] += 1
            stats["rows"] += 1
    # Actual scaled coefficients, with both sides of the stride adjustment.
    for a in (0, 1, 12, 24):
        for u in (0, 1):
            q, y, c = 25, 64, 5
            t, v = divmod(a*y, q)
            w = 16384+c*(1+2*(t+u))
            high = 256*q+2*c*a
            low = c*(q*(1+2*u)-2*v)
            center = 96*15*8192+79
            assert center//(96*w) == 7
            actual = [i for i in range(8) if ordinary(center-96*i*w)]
            scaled = [i for i in range(8) if ordinary(q*center-96*i*(high*y+low))]
            wrong = [i for i in range(8) if ordinary(q*center-96*i*high*y)]
            assert actual == scaled
            stats["scaled words"] += 1
            stats["omitted low limb"] += wrong != actual
    assert stats["omitted low limb"]
    print("Series", dict(stats))


def supports(field, generator):
    checked = bad = 0
    for size in range(5):
        for positions in combinations(range(6), size):
            word = moments(field, generator, positions, 4)
            assert decode(field, generator, word) == positions
            checked += 1
            if size == 4:
                bad += decode(field, generator, word[:3]) != positions
    assert bad == comb(6, 4)
    wide = Field(28)
    g = wide.generator()
    positions = (0, 1, WIDTH//2, WIDTH-1)
    assert decode(wide, g, moments(wide, g, positions, 4)) == positions
    assert wide.order >= WIDTH
    print("Small supports", checked, "missing moment", bad, "large generator", g,
          "endpoint support", positions)


if __name__ == "__main__":
    gap_control()
    prices()
    limb_check()
    small = Field(8)
    generator = small.generator()
    series(small, generator)
    supports(small, generator)
