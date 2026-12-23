"""Exact secant blocks, paired endpoint visits and short rounding words."""

from collections import Counter
from dataclasses import dataclass
from math import comb, isqrt
from random import Random

from pell import floor_sum
from prime_norm_window_floors import quadratic_clip, strip_line


@dataclass(frozen=True)
class Arc:
    scale: int
    target: int
    length: int = 512

    def ordinate(self, j):
        return self.scale // 128 + j * self.length

    def disc(self, j):
        v = self.ordinate(j)
        return 1 + 8 * (self.target - 9*v*v + 2*v)

    def root(self, j, multiplier=1):
        """Floor of multiplier times the positive real x root."""
        return (isqrt(self.disc(j) * multiplier**2) - multiplier) // 4

    def decrement_ge(self, j, num, den):
        """Compare y(j)-y(j+1) with a positive rational, checking both signs."""
        left, right = self.disc(j), self.disc(j+1)
        residual = (left - right)*den**2 - (4*num)**2
        return residual >= 0 and residual**2 >= 4*(4*num)**2 * den**2 * right

    @property
    def segments(self):
        return self.scale // (128*self.length)


def miniature(bits):
    scale = 1 << bits
    return Arc(scale, (scale**2 + 54)//72 + 17)


def secant(arc, start, h):
    """Return affine floor parameters, correction progression and envelope size."""
    assert 16 * h**3 * arc.length**2 <= arc.scale
    left = arc.root(start, h*h)
    right = arc.root(start+h, h*h)
    den, intercept, slope = 64*h**3, 64*h*left, 64*(right-left)
    width = 64*h + 37*h*h
    assert h*width < den

    # A candidate is the floor of the upper line when its residue is < width.
    count, i, residue, di, dr = strip_line(intercept+width, slope, den, h, width)
    if not count:
        return den, intercept, slope, range(0), 0
    k = (intercept+width+slope*i-residue) // den
    if count == 1:
        keep = (4*k+1)**2 <= arc.disc(start+i)
        return den, intercept, slope, range(i, i+int(keep)), count

    dk = (slope*di-dr) // den
    v, dv = arc.ordinate(start+i), arc.length*di
    # Clip (4(k+t*dk)+1)^2 <= disc(start+i+t*di) in one operation.
    keep = quadratic_clip(16*dk*dk + 72*dv*dv,
                          8*(4*k+1)*dk + (144*v-16)*dv,
                          (4*k+1)**2 - arc.disc(start+i), 0, count)
    return den, intercept, slope, range(i+di*keep.start, i+di*keep.stop, di), count


def secant_checks():
    arc = miniature(46)
    rng, stats, h = Random(269), Counter(), 256
    for _ in range(384):
        start = h * rng.randrange((arc.segments-h)//h)
        den, base, slope, correction, count = secant(arc, start, h)
        direct = [arc.root(start+i) for i in range(h)]
        raw = [(base+slope*i)//den for i in range(h)]
        assert [x + (i in correction) for i, x in enumerate(raw)] == direct
        assert floor_sum(h, den, slope, base) + len(correction) == sum(direct)
        stats["roots"] += h
        stats["nonempty"] += count > 0
        stats["multiple"] += count > 1
        stats["max envelope"] = max(stats["max envelope"], count)
        stats["missed without correction"] += len(correction)
        stats["false without clip"] += count - len(correction)
    assert stats["multiple"] and stats["missed without correction"] and stats["false without clip"]
    print("compressed blocks", dict(stats))


def first_crossing(arc, num, den):
    low, high = 0, arc.segments-1
    assert not arc.decrement_ge(low, num, den) and arc.decrement_ge(high, num, den)
    while low+1 < high:
        mid = (low+high)//2
        if arc.decrement_ge(mid, num, den):
            high = mid
        else:
            low = mid
    return high


def paired_visits():
    arc = miniature(54)
    stats = Counter()
    for grid in (4, 8, 16, 32):
        assert 65536 * grid**4 * arc.length**2 <= arc.scale
        den = 16 * grid**2
        for level in (221, 345, 469):
            pairs, slopes, wrong = set(), set(), set()
            for m in range(grid):
                num = den*level + 16*m*grid + 1
                start = first_crossing(arc, num, den)
                end = start + 32*grid*grid
                assert end < arc.segments and not arc.decrement_ge(end, num+1, den)
                for j in range(start, end+1, grid):
                    u, v = arc.root(j, grid) % grid, arc.root(j+1, grid) % grid
                    numer = grid * arc.length * (18*arc.ordinate(j)-2)
                    slope = isqrt(numer*numer // arc.disc(j)) % grid
                    assert slope == m
                    pairs.add((u, v))
                    slopes.add((u, slope))
                    if m == 0:
                        wrong.add((u, v))
                    stats["visits"] += 1
            assert len(pairs) == len(slopes) == grid*grid
            assert len(wrong) < len(pairs)
            stats["cells per experiment"] += len(pairs)
            stats["missed at m=0 alone"] += len(pairs) - len(wrong)
    print("paired cells", dict(stats))


def rounding_words():
    # Compatibility on all triples replaces a search through real error pairs.
    patterns = {(0, 0)}
    stats = Counter()
    for c in range(2, 19):
        extended = set()
        for word in patterns:
            lo, hi = -c, c-1
            for a in range(c):
                for b in range(a+1, c):
                    z = (c-a)*word[b] - (c-b)*word[a]
                    lo = max(lo, -((c-a-z)//(b-a)))
                    hi = min(hi, (z+c-a-1)//(b-a))
            extended.update(word + (k,) for k in range(lo, hi+1))
        patterns = extended
        assert len(patterns) == comb(c+2, 3)
        if c == 2:
            assert (0, 0, -2) in patterns
        stats["patterns"] += len(patterns)

    arc, rng = miniature(47), Random(269)
    for _ in range(512):
        j = rng.randrange(arc.segments-20)
        x, y = arc.root(j), arc.root(j+1)
        word = tuple(arc.root(j+i) - (1-i)*x - i*y for i in range(19))
        assert word in patterns
        stats["actual positions"] += len(word)
    print("rounding words", dict(stats))


def grid_signs():
    """Check the mixed-derivative corner rule on exact two-dimensional grids."""
    rng, stats = Random(269), Counter()
    for case in range(12):
        poly = {(a, b): rng.randrange(-8, 9) for a in range(4) for b in range(4-a)}
        if case == 0:
            poly = {(2, 0): 1, (0, 2): 1}
        square = Counter({(0, 0): -1})
        for (a, b), x in poly.items():
            for (c, d), y in poly.items():
                square[a+c, b+d] += x*y

        def signs(u, v):
            # Factorials are positive, so Taylor coefficients have the required signs.
            values = Counter()
            for (a, b), coeff in square.items():
                for i in range(a+1):
                    for j in range(b+1):
                        values[i, j] += coeff*comb(a, i)*comb(b, j)*u**(a-i)*v**(b-j)
            return tuple((x > 0) - (x < 0) for x in values.values())

        table = {(u, v): signs(u, v) for u in range(-9, 10) for v in range(-9, 10)}
        for u in range(-9, 9, 2):
            for v in range(-9, 9, 2):
                corners = [table[u+i, v+j] for i in (0, 2) for j in (0, 2)]
                center = table[u+1, v+1]
                if len(set(corners)) == 1:
                    assert corners[0] == center
                    stats["unmarked"] += 1
                if all(c[0] == corners[0][0] for c in corners) and center[0] != corners[0][0]:
                    stats["wrong without derivatives"] += 1
    assert stats["unmarked"] and stats["wrong without derivatives"]
    print("grid", dict(stats))


def physical():
    r, length, block = 166096404, 68392615, 9770390
    arc = r-7-length
    drift = r-2*length
    assert drift == 3*block+4 and arc-block == 87933392
    assert drift % 2 == 0 and arc-drift//2 == 83048195
    assert comb((1 << 23)+1, 3) < 1 << 67
    assert 37*(1 << 23)**3 < 1 << 80 and drift > 80
    print("arc, inverse drift, block, compressed piece exponents", arc, drift, block, arc-block)
    for f, degree, cap in ((0, 1 << 25, 97061931), (67, 1 << 18, 77996512)):
        formulas = 1 << f
        grid = 512*formulas*(degree+1)**3
        assert 65536*grid**4 < 1 << 600 and drift > 600
        assert 16*degree*(grid+1)*(2*degree+1)**2*formulas <= grid*grid//4
        nodes = (grid+1)**2
        tests = formulas*nodes*(2*degree+1)**2
        if f == 0:
            tests += 2*nodes**2
        cuts = tests * 16*((1 << 25)+degree+3)
        assert drift + (cuts+1).bit_length() + 3 < 29311580
        ratio = r-length-4  # ceil(log2(T/M))
        height = ratio+22 + (degree*(f+5) if f else 2*degree+2)
        assert 2*(9+ratio+f) + height-r <= 2*(cap-1)
        assert 4*(7+f) + 2*ratio+height <= 4*(cap-1)
        print("log2 formulas, grid bits, cuts bits, log2 runs above",
              f, grid.bit_length(), cuts.bit_length(), arc-1-cap)


if __name__ == "__main__":
    secant_checks()
    paired_visits()
    rounding_words()
    grid_signs()
    physical()
