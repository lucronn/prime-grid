"""Shared signed Gaussian gap, modular line reporting and full-period addresses."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import ceil, gcd, isqrt
from random import Random

from flint import arb, ctx

from prime_norm_half_lottery_runs import det, gauss, inner
from prime_norm_prefix import H, LOSS
from prime_norm_window_blocks import mixed_basis, sphere
from prime_norm_window_chirp import witness
from prime_norm_window_ternary import square_root
from quadratic_line_radius_strip_singular_bridge import floor_sum
from quadratic_line_radius_strip_ternary_line import SQUARE, log_interval, positive, trial


D_EXP = 69_863_450
L_EXP = 69_863_310
G_EXP = 209_590_327
T_EXP = 2*L_EXP-D_EXP
J_EXP = G_EXP-2*L_EXP
SLOTS = 2**28
COARSE_EXP = 62_877_112


def signed_bounds(origin, step, bound):
    """Indices whose signed values lie in [-bound, bound]."""
    return range(-((bound+origin)//step), (bound-origin)//step+1)


def line_points(xs, ys, slope, intercept, modulus, stats):
    """Enumerate a modular affine graph on a rectangle, skipping empty intervals."""
    if not xs or not ys:
        return

    def prefix(end):
        n = end-xs.start
        initial = ys.start-1-slope*xs.start-intercept
        upper = floor_sum(n, modulus, -slope, initial+ys.stop-ys.start)
        lower = floor_sum(n, modulus, -slope, initial)
        stats["prefix counts"] += 1
        return upper-lower

    # Find the next occupied row by rank without storing the bisection path.
    total = prefix(xs.stop)
    seen = 0
    lo = xs.start
    while seen < total:
        hi = xs.stop
        while hi-lo > 1:
            mid = (lo+hi)//2
            if prefix(mid) == seen:
                lo = mid
                stats["empty intervals"] += 1
            else:
                hi = mid
        start = ys.start+(slope*lo+intercept-ys.start) % modulus
        assert start < ys.stop
        for y in range(start, ys.stop, modulus):
            yield lo, y
            seen += 1
        lo = hi
    assert seen == total


def chart(m0, depth, base):
    """One root and slope, with odd representatives for both coordinates."""
    length = 3**depth
    s0 = square_root(5*base-16*m0*m0, depth)
    if not s0 % 2:
        s0 += length
    inverse = pow(s0, -1, length)
    delta = 5*base-s0*s0-16*m0*m0
    assert delta % (4*length) == 0
    intercept = (delta//(4*length))*inverse % length
    slope = -16*m0*inverse % length
    return s0, slope, intercept, delta


def addresses(d, depth, size, residue, stats):
    """One pass over all lifted pairs. Emit the high word of each actual norm."""
    length = 3**depth
    period = length**2
    g = period*size
    base = 8*g+1+4*d+8*d*residue
    assert 8*g < base < 8*g+8*period and base % 3 == 1
    limit_m, limit_s = isqrt(5*g-1), isqrt(80*g-1)
    # Choose positive or negative representatives congruent to one modulo six.
    for m0 in range(1, 2*length, 6):
        s0, slope, intercept, delta = chart(m0, depth, base)
        stats["base lines"] += 1
        # Force m nonzero modulo five, with s congruent to either sign of 2m.
        for u0 in range(5):
            first_m = m0+2*length*u0
            if first_m % 5 == 0:
                continue
            xs = signed_bounds(first_m, 10*length, limit_m)
            for sign in (1, -1):
                v0 = (sign*2*first_m-s0)*pow(2*length, -1, 5) % 5
                first_s = s0+2*length*v0
                ys = signed_bounds(first_s, 10*length, limit_s)
                offset = (intercept+slope*u0-v0)*pow(5, -1, length) % length
                stats["rectangles"] += 1
                for x, y in line_points(xs, ys, slope, offset, length, stats):
                    u, v = u0+5*x, v0+5*y
                    carry, rem = divmod(s0*v+16*m0*u-delta//(4*length), length)
                    assert not rem
                    address, rem = divmod(carry+v*v+16*u*u, 10)
                    assert not rem
                    stats["reports"] += 1
                    if not 0 <= address < size:
                        stats["annulus rejects"] += 1
                        continue
                    stats["carry needed"] += address != (v*v+16*u*u)//10
                    stats["address reports"] += 1
                    yield address


def read_slots(stream, size, start, step, slots, stats):
    """Invert the linear address map, including repeated and nonunit steps."""
    common = gcd(step, size)
    reduced = size//common
    inverse = pow(step//common, -1, reduced)
    result = bytearray(slots)
    for address in stream:
        diff, rem = divmod(address-start, common)
        if rem:
            continue
        first = diff*inverse % reduced
        for slot in range(first, slots, reduced):
            result[slot] ^= 1
            stats["toggles"] += 1
    return result


def origin_and_widths(root, basis, q, g):
    left, right = basis
    area = det(left, right)
    assert abs(area) == q
    den = 2*q*area
    first_shift = (2*det(root, right)+den)//(2*den)
    second_shift = (2*det(left, root)+den)//(2*den)
    center = tuple(value-2*q*(first_shift*i+second_shift*j)
                   for value, i, j in zip(root, left, right))
    assert abs(det(center, right)) <= q*q and abs(det(left, center)) <= q*q
    widths = tuple((isqrt(80*g*inner(v, v)//q**4)+1)//2 for v in (right, left))
    return center, widths


def spatial_dot(left, right):
    return 16*left[0]*right[0]+left[1]*right[1]


def linearization(center, left, right, q, base, jump):
    constant, rem = divmod(spatial_dot(center, center)-5*base, 4*q*q)
    assert not rem
    assert spatial_dot(center, left) % q == spatial_dot(center, right) % q == 0
    coefficients = (spatial_dot(center, left)//q, spatial_dot(center, right)//q,
                    spatial_dot(left, left), 2*spatial_dot(left, right),
                    spatial_dot(right, right), -10*jump)
    return constant, coefficients


def coarse_reader(d, depth, size, residue, start, step, slots, coarse, stats):
    """Exact six-coordinate search over all slots with a common affine lattice."""
    period, q = 3**(2*depth), 3**coarse
    g = period*size
    assert q*q % d == 0 and period % (q*q) == 0
    ratio = period//(q*q)
    high, low = divmod(residue, q*q//d)
    base = 1+4*d+8*d*low
    offset = 10*(high+ratio*start)
    modulus = 10*ratio*size
    result = bytearray(slots)
    common = gcd(step, size)
    repeat = size//common
    inv_step = pow(step//common, -1, repeat)

    for m0 in range(1, 2*q, 6):
        s0, slope, intercept, _ = chart(m0, coarse, base)
        left, right = gauss((1, slope), (0, q))
        root = (m0, s0+2*q*intercept)
        center, (a, b) = origin_and_widths(root, (left, right), q, g)
        stats["charts"] += 1
        if not b:
            stats["thin"] += 1
            for i in range(-a, a+1):
                m, s = (x+2*q*i*y for x, y in zip(center, left))
                stats["thin sites"] += 1
                label, rem = divmod(s*s+16*m*m, 5)
                if rem or not m % 5:
                    continue
                index, rem = divmod(label-(8*g+1+4*d+8*d*residue), 8*period)
                if rem or not 0 <= index < size or (index-start) % common:
                    continue
                first = (index-start)//common*inv_step % repeat
                for slot in range(first, slots, repeat):
                    result[slot] ^= 1
                    stats["thin hits"] += 1
            continue

        constant, coefficients = linearization(center, left, right, q, base, ratio*step)
        widths = a, b, a*a, a*b, b*b, slots
        assert a*b*q**3 <= 93*g
        data = mixed_basis(coefficients, modulus, widths)
        for i, j, square_i, cross, square_j, slot in sphere(data, offset-constant, stats):
            stats["leaves"] += 1
            if (square_i, cross, square_j) != (i*i, i*j, j*j):
                stats["loose"] += 1
                continue
            if abs(i) > a or abs(j) > b or not 0 <= slot < slots:
                continue
            m, s = (c+2*q*(i*x+j*y) for c, x, y in zip(center, left, right))
            label = 8*g+1+4*d+8*d*residue+8*period*((start+step*slot) % size)
            if m % 5 and s*s+16*m*m == 5*label:
                result[slot] ^= 1
                stats["thick hits"] += 1
            else:
                stats["exact rejects"] += 1
    return result


def sphere_controls():
    """Exhaust the unscaled ball directly, independently of basis reduction."""
    unit_ball = [z for z in product(range(-2, 3), repeat=6) if inner(z, z) <= 6]
    stats = Counter()
    for modulus, coefficients in (
        (6, (2, 3, 4, 3, 0, -2)),
        (12, (4, 6, 0, 2, 8, -6)),
        (27, (-8, 4, 3, 2, 9, 0)),
    ):
        data = mixed_basis(coefficients, modulus, (1,)*6)
        expected = defaultdict(set)
        for z in unit_ball:
            expected[inner(z, coefficients) % modulus].add(z)
        for target in range(modulus):
            actual = list(sphere(data, target, stats, audit=True))
            assert len(actual) == len(expected[target]) and set(actual) == expected[target]
            stats["targets"] += 1
            stats["solutions"] += len(actual)
    assert stats["incompatible"] and stats["beyond sphere"]
    print("six-dimensional cosets", dict(stats))


def replay_base(n, d, base):
    """Independent right-to-left power and direct small divisor check."""
    exponent = (n-1)//3
    value = 1
    while exponent:
        if exponent % 2:
            value = value*base % n
        base = base*base % n
        exponent //= 2
    if value**3 % n != 1 or gcd(value-1, n) != 1:
        return False
    return all(n % f for f in range(d+1, isqrt(n)+1, d))


def selection_controls():
    """Try every possible selected index, with fixed bases for both branches."""
    stats = Counter()
    d, size, slots = 3**5, 3, 3
    for residue in (0, 1, 2, 4, 7, 8, 18, 29, 30, 40):
        start, step = residue % size, 1+residue % 2
        actual = coarse_reader(d, 5, size, residue, start, step, slots, 5, Counter())
        stream = addresses(d, 5, size, residue, Counter())
        assert actual == read_slots(stream, size, start, step, slots, Counter())
        stats["empty"] += not any(actual)
        for u, marked in enumerate(actual):
            x = (start+step*u) % size
            n = 8*d*d*(size+x)+1+4*d+8*d*residue
            assert 2*n < d**3 and marked == positive(n, 4) % 2
            is_prime = trial(n)
            assert marked or not is_prime
            stats["slots"] += 1
            if not marked:
                continue
            stats["primes" if is_prime else "composites"] += 1
            for base in (2, 3):
                passed = witness(n, d, base)
                assert passed == replay_base(n, d, base)
                stats["replays"] += 1
                if passed:
                    assert is_prime
                    stats["first" if base == 2 else "second"] += 1
                    break
            else:
                stats["missed primes"] += is_prime
    assert all(stats[k] for k in ("empty", "composites", "first", "second", "missed primes"))
    print("selection", dict(stats))


def coarse_controls():
    stats = Counter()
    for depth, coarse, slots in [(4, 4, 4), (5, 5, 4), (7, 6, 3), (6, 6, 4)]:
        d, size, period = 3**depth, 3, 3**(2*depth)
        for residue, start, step in [(0, 0, 1), (1, 2, 2), (period//d-1, 1, 0)]:
            actual = coarse_reader(d, depth, size, residue, start, step, slots, coarse, stats)
            direct = []
            for slot in range(slots):
                x = (start+slot*step) % size
                label = 8*period*size+1+4*d+8*d*residue+8*period*x
                direct.append(positive(label, 4) % 2)
            raw = addresses(d, depth, size, residue, Counter())
            assert actual == read_slots(raw, size, start, step, slots, Counter())
            assert list(actual) == direct
            stats["panels"] += 1
            stats["slots"] += slots
    assert all(stats[key] for key in ("thin", "loose", "thick hits", "exact rejects"))
    print("coarse", dict(stats))


def norm_controls():
    stats = Counter()
    for n in range(13, 75_000, 24):
        old = positive(n, 4)
        new = dropped = 0
        for m in range(1, isqrt(5*n//16)+1, 2):
            square = 5*n-16*m*m
            s = isqrt(square)
            if not s*s == square:
                continue
            assert s % 2 and m % 3 and s % 3
            if m % 5:
                new += 1
            else:
                dropped += 1
        assert new+2*dropped == old
        assert not trial(n) or new == 1
        stats["labels"] += 1
        stats["kept"] += new
        stats["discarded"] += dropped
        stats["wrong parity with fives"] += dropped % 2
    assert stats["wrong parity with fives"]
    print("norm", dict(stats))


def line_controls():
    stats = Counter()
    wide = 2**100
    assert list(line_points(range(1), range(wide), 0, wide//32, 4*wide, stats)) == [(0, wide//32)]
    assert list(line_points(range(wide), range(1), 1, 1, wide, stats)) == [(wide-1, 0)]
    rng = Random(204)
    for length in (3, 9, 27, 81):
        for _ in range(70):
            a, b, c, d = (rng.randrange(-30, 35) for _ in range(4))
            xs, ys = range(min(a, b), max(a, b)), range(min(c, d), max(c, d))
            slope, offset = (rng.randrange(-length, 2*length) for _ in range(2))
            direct = [(x, y) for x in xs for y in ys if (y-x*slope-offset) % length == 0]
            assert list(line_points(xs, ys, slope, offset, length, stats)) == direct
            stats["lines"] += 1
            stats["hits"] += len(direct)
    print("affine lines", dict(stats))


def panel_controls():
    stats = Counter()
    for depth, d, size in [(1, 3, 9), (2, 9, 27), (3, 27, 27), (4, 81, 9), (4, 27, 81)]:
        period = 3**(2*depth)
        choices = period//d
        for r in sorted({0, 1, choices//3, choices//2, choices-1}):
            base = 8*period*size+1+4*d+8*d*r
            reports = list(addresses(d, depth, size, r, stats))
            mask = [positive(base+8*period*x, 4) % 2 for x in range(size)]
            counts = Counter(reports)
            assert [counts[x] % 2 for x in range(size)] == mask
            stats["mark checks"] += size
            for a in (0, size-1, size//2):
                for b in (0, 1, 3, 6, size-1):
                    slots = min(size+3, 23)
                    actual = read_slots(iter(reports), size, a, b, slots, stats)
                    expected = [mask[(a+u*b) % size] for u in range(slots)]
                    assert list(actual) == expected
                    stats["without address wrap"] += expected != [
                        mask[a+u*b] if a+u*b < size else 0 for u in range(slots)]
                    stats["nonunit steps"] += gcd(b, size) != 1
                    stats["slots"] += slots
            stats["panels"] += 1
    assert all(stats[key] for key in ("carry needed", "annulus rejects", "without address wrap"))
    print("panels", dict(stats))


def geometry_controls():
    stats = Counter()
    # Work in the Euclidean metric on (u,v). All lines have determinant L.
    for depth in range(1, 7):
        length = 3**depth
        slopes = set()
        base = 4*length+1
        for m in range(1, 2*length, 6):
            s = square_root(5*base-16*m*m, depth)
            slopes.add(-16*m*pow(s, -1, length) % length)
        assert slopes == set(range(2, length, 3))
        squares = []
        for slope in slopes:
            candidates = []
            for x in range(1, isqrt(2*length)+1):
                y = (slope*x+length//2) % length-length//2
                candidates.append(x*x+y*y)
            squares.append(min(candidates))
        assert max(squares) <= 2*length
        for t in range(1, isqrt(2*length)+1):
            assert sum(v <= t*t for v in squares) <= 3*t*t
            stats["short vector caps"] += 1
        assert sum(1/v**.5 for v in squares) < 2*length**.5
        stats["slopes"] += len(slopes)
    print("geometry", dict(stats))


def law_controls():
    stats = Counter()
    for d, t, size in [(3, 3, 9), (9, 9, 27)]:
        slots = min(size, 11)
        for u in range(slots):
            for v in range(u):
                shared = gcd(u-v, size)
                counts = Counter()
                for a, b in product(range(size), repeat=2):
                    x, y = (a+u*b) % size, (a+v*b) % size
                    assert (x-y) % shared == 0
                    counts[(x % shared, x//shared, y//shared)] += 1
                assert len(counts)*shared == size*size and set(counts.values()) == {shared}
                stats["ordered draws"] += size*size
                stats["pairs"] += 1
        g = d*t*size
        labels = [8*g+1+4*d+8*d*(r+t*x) for r in range(t) for x in range(size)]
        assert sorted(labels) == list(range(8*g+1+4*d, 16*g, 8*d))
        stats["uniform labels"] += len(labels)
    print("law", dict(stats))


def kernel_controls():
    """Translate equal-residue differences onto actual sites at multiple cuts."""
    stats = Counter()
    slots, d, period, size = 128, 9, 27**2, 81
    g = period*size
    # Start two gives two known signed pairs at the last slot (N = 881893).
    residue, start, step = 17, 2, 5
    for depth in (1, 2, 3):
        q = 3**depth
        ratio = period//(q*q)
        high, low = divmod(residue, q*q//d)
        base = 1+4*d+8*d*low
        modulus = 10*g//(q*q)
        offset = 10*(high+ratio*start)
        narrow_sites = 0
        charts = {}
        for m0 in range(1, 2*q, 6):
            s0, slope, intercept, _ = chart(m0, depth, base)
            left, right = gauss((1, slope), (0, q))
            root = (m0, s0+2*q*intercept)
            center, (a, b) = origin_and_widths(root, (left, right), q, g)
            charts[m0] = center, left, right, a, b
            if b < 32:
                narrow_sites += (2*a+1)*(2*b+1)
        assert narrow_sites < 2**15*q
        stats["narrow box sites"] += narrow_sites
        for u in range(slots):
            label = 8*g+1+4*d+8*d*residue+8*period*((start+step*u) % size)
            for m_abs in range(1, isqrt(5*label//16)+1, 2):
                square = 5*label-16*m_abs*m_abs
                s_abs = isqrt(square)
                if not m_abs % 5 or s_abs*s_abs != square:
                    continue
                m = m_abs if m_abs % 3 == 1 else -m_abs
                s = s_abs if s_abs % 3 == 1 else -s_abs
                center, left, right, a, b = charts[m % (2*q)]
                point = (m-center[0], s-center[1])
                den = 2*q*det(left, right)
                i, rem_i = divmod(det(point, right), den)
                j, rem_j = divmod(det(left, point), den)
                assert not rem_i and not rem_j and abs(i) <= a and abs(j) <= b
                if b < 32:
                    stats["narrow hits"] += 1
                    continue
                assert a*b*q**3 >= 5*g
                assert 10*abs(i) < 9*a or 10*abs(j) < 9*b
                constant, coeff = linearization(center, left, right, q, base, ratio*step)
                z = i, j, i*i, i*j, j*j, u
                widths = a, b, a*a, a*b, b*b, slots
                assert (constant+inner(z, coeff)-offset) % modulus == 0
                stats["broad hits"] += 1
                stats["last slot"] += u == slots-1
                # Perturb from the full-width endpoint beyond the final slot.
                extreme = (*z[:5], slots)
                assert sum((F(abs(x), w)+F(1, 64))**2 for x, w in zip(extreme, widths)) < 6
                fibers = defaultdict(list)
                for v in product(*(range(min(8, w//64)+1) for w in widths[2:5])):
                    fibers[inner(v, coeff[2:5]) % modulus].append(v)
                fiber = max(fibers.values(), key=len)
                for v in fiber[1:]:
                    shift = tuple(x-y for x, y in zip(v, fiber[0]))
                    translated = (i, j, *(x+y for x, y in zip(z[2:5], shift)), u)
                    assert (constant+inner(translated, coeff)-offset) % modulus == 0
                    assert sum(F(x, w)**2 for x, w in zip(translated, widths)) < 6
                    stats["extra leaves"] += 1
    assert stats["last slot"] == 2 and stats["narrow hits"] and stats["extra leaves"]
    print("kernel translations", dict(stats))


def physical():
    ctx.prec = 160
    log_three = arb(3).log()/arb(2).log()
    ld, lt, ll, lj, lg = (k*log_three for k in (D_EXP, T_EXP, L_EXP, J_EXP, G_EXP))
    assert 3*ld > H+1 and H-30 < lg+3 and lg+4 < H
    assert (lg+3)*arb(2).log() > 99_999_999*arb(10).log()
    assert 3**17 < SLOTS < 3**18
    assert 110_730_726 < ll < 110_730_727 and 110_731_355 < lj < 110_731_356
    assert lj-ll > 629
    assert lt+lj > 221_461_860
    # Per-character weighted error < 2^41 sqrt(X), log Y > 2^27.
    variance = H-lt-2*lj+28
    assert variance+17*log_three < -320 < variance+18*log_three
    assert variance+219*log_three < 0 < variance+220*log_three
    assert (lg+3)*arb(2).log() > 2**27
    # Chord errors across the eight CRT pairs and both ellipse boundaries.
    assert 16*60*2**-314 < 2**-304
    assert lj+(arb(32)/15+arb(2)**-304).log()/arb(2).log() < 110_731_357
    lc = COARSE_EXP*log_three
    assert D_EXP <= 2*COARSE_EXP <= 2*L_EXP
    assert 41**6 * 93**4 * SLOTS < 2**87
    assert 3*lg-10*lc+87 < -133
    assert 99_657_864 < lc < 99_657_865
    assert lc+arb(16).log()/arb(2).log() < 99_657_869
    assert 63*(6*32**2/20*2**-629+24*32/arb(3).sqrt()) < 2**15
    assert 15+28+1-629 == -585
    assert (arb(3).sqrt()/2*(32+arb(".5"))+arb(".5"))/32 < arb(".9")
    assert F("5.81")+6*(F(2, 64)+F(1, 64**2)) < 6
    assert SLOTS*5**4*8 > 10*64**6
    floor = (3*lg-3-10*log_three)/11
    assert floor > 90_598_037
    assert 3*lg-3-10*99_657_835 > 67
    assert 9*93*SLOTS < 2**38
    assert 99_657_500+67+38+1-99_657_835 == -229
    print("log2 lower from setup or actual leaves", float(floor))
    print("coarse prefix log2, loose mean ratio log2", float(lc-log_three), float(3*lg-10*lc+87))
    print("log2 D, T, L, J, g", *(float(x) for x in (ld, lt, ll, lj, lg)))
    print("line prefix, report and retained log2",
          float(ll-log_three), float(lj+(arb(32)/15).log()/arb(2).log()),
          float(lj+(4*arb.pi()/15).log()/arb(2).log()))
    low, high = log_interval(3)
    err = F(1, 2**180)
    lower = 3/(H*high)-err
    upper = 3/((H-34)*low)+err
    extra = F(".096622712")*3/((H-290)*low)+F(1, 2**126)
    mean = SLOTS*lower
    mixed = SLOTS*(SLOTS-1)*(upper*(upper+extra)+F(1, 2**160))
    gross = (8*mean-mixed)/20
    net = gross*F(8, 9)-LOSS
    assert gross > F(".72827597") and net > F(".64535442")
    print("expected primes, false cap, ordered mixed cap, gross, net",
          *(float(x) for x in (mean, SLOTS*extra, mixed, gross, net)))
    bits = 110_730_505+2*110_731_356+2*H+28
    assert lt < 110_730_505
    path = (H+1+2*(ceil(F(H, 5))+30))*SQUARE
    remaining = 290*86400-3*3600-120-3*path-F(SLOTS, 1000)
    print("draw bytes, bitmap bytes, seconds per path, remaining",
          bits*10, SLOTS//8, float(path), int(remaining))


if __name__ == "__main__":
    physical()
    norm_controls()
    line_controls()
    panel_controls()
    geometry_controls()
    law_controls()
    sphere_controls()
    coarse_controls()
    selection_controls()
    kernel_controls()
