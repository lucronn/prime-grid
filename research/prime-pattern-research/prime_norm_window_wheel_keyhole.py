"""Signed rank-erased energy lookups and a translated-key traffic bound."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from decimal import Decimal as D
from itertools import product
from math import isqrt
from random import Random
from time import process_time_ns

from prime_norm_half_rows import inverse_extrema
from prime_norm_window_guarded_rows import prime
from prime_norm_window_regular import first, rotate
import prime_norm_window_wheel_caps as caps


def value(poly, n):
    a, b, c = poly
    return (a*n+b)*n+c


def simple_root(poly, root, modulus):
    """Double the precision from a simple root modulo two."""
    a, b, _ = poly
    power = 2
    while power < modulus:
        power = min(power**2, modulus)
        root = (root-value(poly, root)*pow(2*a*root+b, -1, power)) % power
    return root


def square_starts(square, size):
    """Residues of roots mod size**2, projected mod size."""
    square %= size**2
    if not square:
        return {0}
    power = square & -square
    scale = isqrt(power)
    if scale**2 != power:
        return set()
    unit, modulus = square//power, size**2//power
    if unit % min(modulus, 8) != 1:
        return set()
    root, bit = 1, 8
    while bit < modulus:
        if (root**2-unit) & bit:
            root += bit//2
        bit *= 2
    return {sign*scale*root % size for sign in (-1, 1)}


def primitive_starts(poly, size):
    """Project a primitive quadratic's roots mod size**2 to the low digit."""
    a, b, c = poly
    assert (a | b | c) & 1
    if b & 1:
        return {simple_root(poly, j, size) for j in (0, 1)
                if value(poly, j) % 2 == 0}
    if not a & 1:
        return set()
    inv = pow(a, -1, size**2)
    shift = b//2*inv
    return {(root-shift) % size for root in square_starts(shift**2-c*inv, size)}


@dataclass(frozen=True)
class Grid:
    base: int
    size: int
    lifts: int
    slope: int
    period: int

    def __post_init__(self):
        assert all(n >= 2 and not n & (n-1) for n in
                   (self.base, self.size, self.lifts))
        assert self.size <= self.lifts and 4*self.size*self.lifts <= self.base
        assert self.slope & 1 and self.period % (4*self.base*self.size) == 0

    def key(self, energy):
        high, low = divmod(energy, self.base)
        digit = high*pow(self.slope, -1, self.size) % self.size
        word = (high-self.slope*digit)//self.size
        return (low, word % self.period), digit


def strip(start, step, size, lifts, stats, audit):
    """Find a line containing all the possible lifted coordinates."""
    scale = lifts//size
    c, rem_c = divmod(start, scale)
    d, rem_d = divmod(step, scale)
    modulus = 4*size**2
    ends = inverse_extrema(size, 1-size, size-1, c, d, modulus, stats)
    if audit:
        coarse = [(j, (c+d*j+size-1) % modulus+1-size) for j in range(size)]
        hits = [(j, w) for j, w in coarse if w < size]
        assert ends == sorted(set(hits[:1]+hits[-1:]))
        for j, w in coarse:
            u = (start+step*j) % (4*size*lifts)
            if u < lifts:
                assert w < size and u == w*scale+rem_c+rem_d*j
                stats["one sided losses"] += w < 0
                stats["remainder losses"] += w*scale != u
        assert len({(w-hits[0][1])*(hits[-1][0]-hits[0][0])
                    -(j-hits[0][0])*(hits[-1][1]-hits[0][1])
                    for j, w in hits} - {0}) == 0
        stats["strips audited"] += 1
    stats["ends", len(ends)] += 1
    lifted = [(j, scale*w+rem_c+rem_d*j) for j, w in ends]
    if audit and len(lifted) == 2:
        assert all((u-start-step*j) % (4*size*lifts) == 0 for j, u in lifted)
        stats["both outside"] += all(not 0 <= u < lifts for _, u in lifted)
    return lifted


def line_digits(ends, poly, size, slope, stats):
    (left, low), (right, high) = ends
    den, step = right-left, high-low
    common = den & -den
    assert step & -step == common
    den //= common
    step //= common
    origin = low*den-left*step
    a, b, c = poly
    coeffs = (a*step**2, 2*a*origin*step+b*step*den-slope*den**2,
              a*origin**2+b*origin*den+c*den**2)
    joined = coeffs[0] | coeffs[1] | coeffs[2]
    divisor = joined & -joined
    assert divisor <= (a & -a)
    digits = primitive_starts(tuple(x//divisor for x in coeffs), size)
    stats["short roots", len(digits)] += 1
    return digits


def lookup(grid, poly, key, stats, audit=False, sweep=False):
    """Invert a low class and sheared word without the intervening digit."""
    base, size, lifts = grid.base, grid.size, grid.lifts
    alpha, word = key
    a, b, c = poly
    assert a and a % 8 in (2, 4, 6) and b & 1
    residue = simple_root((a, b, c-alpha), (alpha-c) % 2, base)
    n0 = residue-base*(lifts//2)
    linear = 2*a*n0+b
    constant = (value(poly, n0)-alpha)//base-size*word
    modulus = 4*size*lifts
    inverse = pow(linear, -1, modulus)
    start, step = -constant*inverse % modulus, grid.slope*inverse % modulus
    if sweep:
        digits = range(size)
    else:
        ends = strip(start, step, size, lifts, stats, audit)
        digits = [j for j, _ in ends]
        if len(ends) == 2:
            digits = line_digits(ends, (a*base, linear, constant), size, grid.slope, stats)
    result = set()
    for digit in digits:
        u = (start+step*digit) % modulus
        if u < lifts:
            n = n0+base*u
            if grid.key(value(poly, n)) == (key, digit):
                result.add((n, digit))
    assert len(result) <= 2
    stats["digits"] += len(digits)
    stats["queries"] += 1
    return result


def roots_and_strips():
    stats = Counter()
    for size in (2, 4):
        for poly in product(range(size**2), repeat=3):
            if not any(a & 1 for a in poly):
                continue
            actual = {k % size for k in range(size**2) if value(poly, k) % size**2 == 0}
            assert primitive_starts(poly, size) == actual and len(actual) <= 2
            stats["primitive triples"] += 1
            stats["too short"] += any(value(poly, k) % size == 0 and k not in actual
                                       for k in range(size))
    for size in (2, 4, 8):
        lifts = 2*size
        modulus = 4*size*lifts
        for start in range(modulus):
            for step in range(1, modulus, 2 if size < 8 else 34):
                strip(start, step, size, lifts, stats, True)
    for name in ("too short", "one sided losses", "remainder losses"):
        assert stats[name]
    print("short controls", dict(stats))


def lists():
    stats = Counter()
    for size, lifts, slope in ((2, 4, 9), (4, 8, 53), (8, 8, 129)):
        base = 4*size*lifts
        grid = Grid(base, size, lifts, slope, 4*base*size)
        bound = base*lifts//2
        for poly in ((36, 21, -7281), (-2, -1, 0)):
            table = defaultdict(set)
            for n in range(-bound, bound):
                key, digit = grid.key(value(poly, n))
                table[key].add((n, digit))
            queries = set(table)
            queries.update((alpha, (word+1) % grid.period) for alpha, word in table)
            for key in sorted(queries):
                assert lookup(grid, poly, key, stats, True) == table.get(key, set())
            stats["entries"] += 2*bound
    # Force a repeated key by setting the slope to the divided energy gap.
    for a, b in ((36, 21), (2, 1)):
        base, size, lifts = 1024, 8, 16
        poly = a, b, 0
        grid = Grid(base, size, lifts, a*base+b, 4*base*size)
        assert lookup(grid, poly, (0, 0), stats, True) == {(0, 0), (base, 1)}
        stats["double keys"] += 1
    print("complete tables", dict(stats))


def planted():
    rng = Random(285)
    for size, count in ((256, 120), (2**12, 48), (2**19, 4)):
        base, lifts = 2**126, 2**71
        data = []
        for j in range(count):
            n = rng.randrange(-base*lifts//2, base*lifts//2)
            poly = (36, 21, -rng.getrandbits(392)) if j % 2 else (-2, -1, 0)
            grid = Grid(base, size, lifts, 27*(rng.getrandbits(241) | 1),
                        27*(1 << 232))
            key, digit = grid.key(value(poly, n))
            data.append((grid, poly, key, n, digit))
        results = []
        for sweep in (True, False):
            stats = Counter()
            begin = process_time_ns()
            out = [lookup(grid, poly, key, stats, sweep=sweep) for grid, poly, key, _, _ in data]
            elapsed = process_time_ns()-begin
            assert all((n, digit) in hits for hits, (*_, n, digit) in zip(out, data))
            results.append(out)
            print("digit run", size, count, sweep, stats["digits"], elapsed, "CPU ns")
        assert results[0] == results[1]


def direct(t):
    """Independent unrotated signed sites via 8*(t-g)+1=(4x+1)^2."""
    out = set()
    bound = isqrt(t//9)+2
    for v in range(-bound, bound+1):
        square = 8*(t-9*v*v+2*v)+1
        if square < 0:
            continue
        root = isqrt(square)
        if root**2 == square:
            x = ((root if root % 4 == 1 else -root)-1)//4
            out.add(rotate(x, v))
    return out


def panels():
    stats = Counter()
    for size, lifts, wheel, slope in ((2, 32, 1, 3), (4, 16, 1, 5), (8, 16, 5, 3)):
        base = 4*size*lifts
        grid = Grid(base, size, lifts, 27*wheel*slope, 27*wheel*4*base*size)
        jump = 2*base*wheel*4*base*size**2
        bound = base*lifts//2
        ypoly = -2, -1, 0
        origins = [2*base*(rep+1)+18+(jump if size == 2 else 0) for rep in range(4)]
        if size == 2:
            origins.extend([value((2, 1, 0), 1024)-jump, jump+10])
        else:
            origins.append(value((2, 1, 0), 512)-2*base*wheel*slope*(size-1))
        for origin in origins:
            clip = min(2*(bound-1)**2-(bound-1), 27*(origin+2*jump)//2)
            xpoly = 36, 21, -27*origin//2
            expected = set()
            for rank in range(size):
                t = origin+2*base*wheel*slope*rank
                for offset in range(-(t//jump), (2*clip//27-t)//jump+1):
                    for x, y in direct(t+offset*jump):
                        expected.add((rank, offset, x, y))
            actual = set()
            # Give the lookup every vertical key, explicitly charging the walk.
            keys = {grid.key(value(ypoly, y))[0] for y in range(-bound, bound)
                    if -value(ypoly, y) <= clip}
            stats["keys visited"] += len(keys)
            for alpha, word in keys:
                ys = lookup(grid, ypoly, (alpha, word), stats)
                for carry in (0, 1):
                    target = (alpha, (word+carry*grid.slope) % grid.period)
                    for x, j in lookup(grid, xpoly, target, stats):
                        for y, h in ys:
                            rank = j-h+carry*size
                            if 0 <= rank < size and first(x)-value(ypoly, y) <= clip:
                                t = origin+2*base*wheel*slope*rank
                                delta = first(x)-value(ypoly, y)-27*t//2
                                assert delta % (27*jump//2) == 0
                                actual.add((rank, delta//(27*jump//2), x, y))
                                stats["carry", carry] += 1
            assert actual == expected
            for rank, offset, x, y in actual:
                stats["sign", (offset > 0)-(offset < 0)] += 1
                stats["zero rank"] += not rank
                stats["last rank"] += rank == size-1
            stats["panels"] += 1
    assert all(stats["sign", i] for i in (-1, 0, 1))
    assert stats["zero rank"] and stats["last rank"]
    assert stats["carry", 0] and stats["carry", 1]
    print("signed panels", dict(stats))


def double_certificate():
    q, size = 2305843009213693967, 2**19
    assert 2**61 < q < 2**62 and prime(q)
    examples = [(5410498858, 277243040901785318547035715220945, 69921),
                (8729231962, 41055181398925903516303228594318723, 448433)]
    possible = []
    for h, divisor, digit in examples:
        assert 1 <= h <= (q-1)//2
        modulus = divisor*size
        remainder = h*pow(2, 166096532, q*modulus) % (q*modulus)
        slope_residue = (3+2*(remainder//q)) % modulus
        assert slope_residue % divisor == 0 and slope_residue % size == digit
        assert divisor*q > 173*h*2**129 and divisor < 2**116
        # If both choices wrap then one of these residues must equal 27*P.
        possible.append({c*pow(a*digit, -1, size) % size
                         for a in (3, 4, 5) for c in range(-1, 9) if c and a & 1})
    # Even a also occurs. Compare the cross-products without inverting a.
    w1, w2 = (x[2] for x in examples)
    combinations = 0
    for a, b in product((3, 4, 5), repeat=2):
        for c, d in product((-1, *range(1, 9)), repeat=2):
            assert (c*b*w2-d*a*w1) % size
            combinations += 1
    assert possible[0].isdisjoint(possible[1])
    identities = 0
    for base, delta, small in product((32, 128), (27, 135, 189), range(1, 64, 2)):
        energies = []
        for e in (1, 3):
            sign = 1 if e*small % 4 == 1 else -1
            z = [(sign*(e*small+side*2*base*delta)-1)//4 for side in (1, -1)]
            left, right = (-2*y*y-y for y in z)
            assert right-left == base*delta*small*e
            energies.append(left)
        assert energies[1]-9*energies[0] == -1+4*(base*delta)**2+3*base*delta*small
        identities += 1
    print("double certificate", combinations, identities)


def hidden_slices():
    # Toy fixed-class laws. For each partial observation, count *all* completions.
    stats = Counter()
    base, size, lifts = 128, 2, 16
    grid = Grid(base, size, lifts, 27*3, 1 << 24)
    for length in range(1, 6):
        for start in range(9-length):
            mask = ((1 << length)-1) << start
            rows = defaultdict(set)
            for v in range(256):
                for panel, offset in enumerate((1, 6)):
                    for rank in range(size):
                        level = 18+2*base*(v+offset+3*rank)
                        for x, y in direct(level):
                            key, _ = grid.key(-2*y*y-y)
                            rows[v & ~mask, key, panel, rank, y, x < 0].add(v)
            by_key = defaultdict(set)
            for (visible, key, panel, rank, y, sign), completions in rows.items():
                assert len(completions) == 1
                by_key[visible, key].update(completions)
            assert all(len(hits) <= 4*2*size for hits in by_key.values())
            # The first positive response occurs on the path of all misses.
            choices = defaultdict(list)
            for (visible, key), hits in sorted(by_key.items()):
                choices[visible].append(hits)
            for visible, probes in choices.items():
                path = probes[:2]
                eligible = [v for v in range(256) if v & ~mask == visible]
                first_hits = {v for v in eligible if any(v in probe for probe in path)}
                assert first_hits == set().union(*path)
                stats["visible advantage"] += len(set().union(*probes)) > len(first_hits)
            stats["signed classes"] += len(rows)
            stats["keys"] += len(by_key)
            stats["slices"] += 1
    assert stats["visible advantage"] > 0
    print("hidden controls", dict(stats))


def physical():
    r, b, s, p = 166096404, 110730962, 19, 48402918
    t = r-b+1
    assert t+s+2 <= b and t >= s
    assert b+(p+1)+r+240+11 < 2*r
    print("bits in lift, strip modulus, short modulus, primitive modulus", t, t+s+2, 2*s+2, 2*s)
    # At most 2**16 small primes, each exponent has fewer than 2**29 choices.
    divisor_bits = 29*2**16+(2*r+4+15)//16
    assert 2*r+4 < 2**29 and divisor_bits < 23000000
    assert divisor_bits+2*90+t+5-r-240 < -87000000
    assert 120*(2*caps.LENGTH-1)*D(2)**-60 < D("1.1e-10")
    annual = 8*320*10**9*int(caps.YEAR)
    remaining = 8*320*10**9*(caps.YEAR-caps.CHARGED)
    assert b-p > 100
    assert 72*4*100 > 57*128*3 and 72*100 < 57*128
    for hidden in (92, 93, 100):
        chance = D(annual)*4*caps.N/2**hidden
        print("hidden bits", hidden, "upper", float(chance))
        assert (chance < D(".5")) == (hidden >= 93)
    for panels in (1, 8):
        n = panels*caps.LENGTH
        within = n*(caps.LENGTH-1)
        cross = n*(n-caps.LENGTH)
        _, variance = caps.moments([caps.LENGTH]*panels)
        prime_var = (n*caps.PU+within*(caps.PRIME_PAIR-caps.PL**2)
                     +cross*(caps.PU**2+caps.PRIME_DEV**2-caps.PL**2))
        false = n*caps.P1/2**23
        mean = n*caps.OL
        double_mean = 2*mean-n*caps.PU-false
        double_sd = 2*variance.sqrt()+prime_var.sqrt()+(n*false).sqrt()
        print("panels", panels, "occupancy", float(mean), float(variance),
              "twice less odd", float(double_mean), float(double_sd))
        for e in (54, 55, 56, 57):
            h = 2*r-(b+1)-p-7-e
            assert h-s >= b+s+2 and h > r+240+2
            for copies, mu, sd in ((1, mean, variance.sqrt()), (2, double_mean, double_sd)):
                def floor(bits):
                    gap = mu-D(bits)/2**e
                    if gap <= 0:
                        return D(0)
                    return gap**2/(sd**2+gap**2)-D("1.11e-10")

                full, rest = floor(annual), floor(remaining)
                if panels == 8 and (e, copies) in ((56, 1), (55, 2)):
                    assert full > D(".99")
                if panels == 8 and (e, copies) in ((55, 1), (54, 2)):
                    assert full == 0
                print(e, h, copies, "traffic floors", float(full), float(rest))
    # Identical translated counts attain the worst possible covariance.
    for length in range(2, 9):
        sample = [j*j % 7 for j in range(length)]
        centered = [n*length-sum(sample) for n in sample]
        variance = sum(x*x for x in centered)
        for m in (2, 4, 8):
            assert sum((m*x)**2 for x in centered) == m*m*variance > m*variance


if __name__ == "__main__":
    physical()
    double_certificate()
    hidden_slices()
    roots_and_strips()
    lists()
    planted()
    panels()
