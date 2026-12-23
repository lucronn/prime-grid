"""Final-residue boundary sums and a compressed affine-row calculation."""

from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt, lcm
from random import Random

from pell import floor_sum
from prime_norm_half_curve import order
from prime_norm_half_lottery_intervals import invert
from prime_norm_half_lottery_pull import first, second
from prime_norm_half_rows import inverse_extrema
from prime_norm_prefix import H
from theta_decode import Field


def centered(value, modulus):
    return (value+modulus//2) % modulus-modulus//2


def rational_orbits():
    """Move the pole and the periodic weight index back by the same shift."""
    field = Field(4)
    period = field.order
    stats = Counter()
    for size, branch in product((32, 64, 128), (0, 1)):
        # Use formal coefficients of the squared pole after transporting
        # to its unique center. A pair is the shift of the two arguments.
        for binary in (True, False):
            orbit = Counter()
            source = Counter()
            for r, i, j in product(range(4), range(period), range(period)):
                for x, y, factor in ((0, 0, -2), (1, 0, 3), (0, 1, -1)):
                    label = size+3+6*r
                    exponent = first(i+x, branch)+second(j+y)-label
                    tag = 1 if binary else field.power(2, exponent)
                    key = label, (i+x) % period, (j+y) % period
                    orbit[key] += factor*tag
                    if x == y == 0:
                        source[key] += tag
            assert not any(orbit.values()) and all(source.values())
            stats["pole classes"] += len(source)
    print("orbits", dict(stats))


def flows():
    field = Field(4)
    stats = Counter()
    for size in (32, 64, 128):
        axis = range(-size//2, size//2)
        cut = range(-size//8, size//8)
        left = [[None]*size for _ in range(2)]
        for branch, v in product(range(2), axis):
            left[branch][first(v, branch) % size] = v
        for branch, target in product((0, 1), (0, 7, size+3)):
            direct = 0
            for v in cut:
                a = first(v, branch)
                root = invert(target-a, size)
                rho = cut.start+(root-cut.start) % size
                tag = field.power(2, a+second(rho)-target)

                def potential(t):
                    return tag*((t-rho-1)//size % 2)

                line = 0
                for t in cut:
                    total = a+second(t)-target
                    expected = field.power(2, total) if total % size == 0 else 0
                    assert potential(t) ^ potential(t+1) == expected
                    stats["digital differences"] += 1
                    stats["hits"] += bool(expected)
                    line ^= expected
                assert line == potential(cut.start) ^ potential(cut.stop)
                direct ^= line
            for jump in (1, 3, 5):
                boundary = correction = 0
                for v, t in product(cut, repeat=2):
                    level = first(v, branch)+second(t)
                    t2 = centered(t+jump*(-1 if t % 2 else 1), size)
                    v2 = left[branch][(level-second(t2)) % size]
                    assert (first(v2, branch)+second(t2)-level) % size == 0
                    assert centered(t2+jump*(-1 if t2 % 2 else 1), size) == t
                    inside = v2 in cut and t2 in cut
                    stats["vertices"] += 1
                    stats["crossings"] += not inside
                    if (level-target) % size:
                        continue
                    tag = field.power(2, level-target)
                    if not inside:
                        boundary ^= tag
                        stats["hit crossings"] += 1
                    elif t % 2:
                        correction ^= tag ^ field.power(2, first(v2, branch)+second(t2)-target)
                        stats["internal pairs"] += 1
                assert direct == boundary ^ correction
                stats["tag errors"] += direct != boundary
                stats["sums"] += 1
    assert stats["tag errors"] and stats["internal pairs"]
    print("flows", dict(stats))


def odd_bands():
    stats = Counter()
    for base in (4, 8, 16, 32):
        groups = defaultdict(set)
        wrong = defaultdict(set)
        for z, y in product(range(-4*base, 4*base+1), repeat=2):
            odd = 2*(z+y)-1
            diff = (z-y)*odd
            if not 0 < abs(diff) < (2*base)**3:
                continue
            key = diff, odd > 0, abs(odd).bit_length()
            groups[key, odd % (2*base)].add(odd)
            wrong[key].add(odd)
        assert max(map(len, groups.values())) <= 2
        stats["bands"] += len(groups)
        stats["residue omissions"] += sum(len(group) > 2 for group in wrong.values())
        # Do not assume a band must contain only one divisor.
        for start in range(1, 64, 2):
            a = 256+start
            b, c = a+2*base, a+4*base
            assert lcm(a, b, c) > (2*base)**3
            stats["lcm checks"] += 1
    assert stats["residue omissions"]
    print("bands", dict(stats))


def head_line(rows, x, y, stats):
    """Derive the primitive (row, wrap) line using only the two prefix cells."""
    grid = 2*rows**2
    rise = 2*x+1
    offset = rows*(2*y+1)
    radius = 2*rows-1
    ends = inverse_extrema(rows, -radius, radius, offset, rise, 2*grid, stats)
    stats["small endpoints", len(ends)] += 1
    if not ends:
        return None
    wrap = [(r, (rise*r+offset-value)//(2*grid)) for r, value in ends]
    r, n = wrap[0]
    last, top = wrap[-1]
    hi = gcd(last-r, top-n)
    dr, dn = (last-r)//max(1, hi), (top-n)//max(1, hi)
    # Both d and r+R-1-d must be nonnegative.
    lo = 0
    d = grid*n-r*x-rows*y
    change = grid*dn-dr*x
    for a, b in ((d, change), (r+rows-1-d, dr-change)):
        if b > 0:
            lo = max(lo, -(a//b))
        elif b < 0:
            hi = min(hi, a//(-b))
        elif a < 0:
            hi = -1
    if lo > hi:
        stats["extra rejects"] += 1
        return None
    return r+lo*dr, n+lo*dn, dr, dn, hi-lo+1


def clipped_run(rows, modulus, slope, start, width, stats):
    """Return (r0, w0, delta_r, delta_w, count), with increasing r."""
    assert 4*rows**2*width < modulus
    slope %= modulus
    start %= modulus
    line = head_line(rows, slope*2*rows**2//modulus, start*2*rows//modulus, stats)
    if not line:
        return None
    r, n, dr, dn, count = line
    w = start+slope*r-modulus*n
    if count == 1:
        return (r, w, 0, 0, 1) if 0 <= w < width else None
    dw = slope*dr-modulus*dn
    assert dw
    stats["negative slopes"] += dw < 0
    # Intersection with the exact, unrounded interval.
    if dw > 0:
        lo, hi = -(w//dw), (width-1-w)//dw
    else:
        lo, hi = -((width-1-w)//(-dw)), w//(-dw)
    lo, hi = max(0, lo), min(count-1, hi)
    if lo > hi:
        return None
    return r+lo*dr, w+lo*dw, dr, dw, hi-lo+1


def cell_counts(rows):
    """Count nonempty cells as the number of points minus primitive edges."""
    cells = 4*rows**3
    points = rows**2*(3*rows-1)
    adjacent, pairs = 0, 0
    for gap in range(1, rows):
        scale = gap & -gap
        odd = gap//scale
        inverse = pow(odd, -1, rows)
        for d in range(-2*rows+scale, 2*rows-gap, scale):
            # u-v=d, 0 <= u < R+r, 0 <= v < R+r+gap.
            start = max(0, d)
            limit = rows+min(0, gap+d)
            first_r = max(0, start-limit+1)
            length = rows-gap-first_r
            if length <= 0:
                continue
            x = (d//scale)*inverse % rows
            upper = floor_sum(length, rows, x+1, (x+1)*first_r+limit-1)
            lower = floor_sum(length, rows, x, x*first_r+start-1)
            amount = upper-lower
            pairs += scale*amount
            if gcd(d, odd) == 1:
                adjacent += max(1, scale//2)*amount
    return cells-points+adjacent, pairs, adjacent


def head_tests():
    for rows in (4, 8, 16):
        stats = Counter()
        grid, scale = 2*rows**2, 8*rows
        for x, y in product(range(grid), range(2*rows)):
            line = head_line(rows, x, y, stats)
            actual = []
            if line:
                start, wrap, dr, dn, length = line
                actual = [(start+j*dr, wrap+j*dn) for j in range(length)]
            expected = []
            for r in range(rows):
                lower = r*x+rows*y
                n = -(-lower//grid)
                d = n*grid-lower
                stats["closed endpoint errors"] += d == r+rows
                if d >= r+rows:
                    continue
                expected.append((r, n))
                # Construct compatible suffixes and verify the exact wrap.
                extra = 1 if d < rows else scale-1
                slope = x*scale+extra
                start = y*rows*scale+max(0, d*scale-r*extra)
                assert slope % 2 and slope//scale == x and start//(rows*scale) == y
                assert 0 <= r*slope+start-n*grid*scale < rows+1
            assert actual == expected
            stats["draws"] += 1
            stats["possible"] += len(actual)
            stats["empty"] += not actual
            stats["pairs"] += len(actual)*(len(actual)-1)//2
        assert 4*rows*stats["possible"] == (3*rows-1)*stats["draws"]
        assert stats["closed endpoint errors"] and stats["extra rejects"]
        empty, pairs, adjacent = cell_counts(rows)
        assert (empty, pairs) == (stats["empty"], stats["pairs"])
        assert pairs > adjacent
        print("head cells", rows, dict(stats))


def physical_cells():
    empty, pairs, adjacent = cell_counts(1024)
    assert pairs > adjacent
    print("physical empty cells, pairs, primitive, probability",
          empty, pairs, adjacent, empty/2**32)


def lift_roots(a, b, c, bits):
    """Lift simple roots or odd square roots one bit at a time."""
    roots = [0]
    for level in range(bits):
        step = 1 << level
        roots = [x for r in roots for x in (r, r+step)
                 if ((a*x+b)*x+c) % (2*step) == 0]
        assert len(roots) <= 4
        if not roots:
            break
    return roots


def quadratic(a, b, c, bits, length):
    """All roots modulo 2^bits inside a short interval, as short residue lists."""
    common = min([bits]+[order(x) for x in (a, b, c) if x])
    if common == bits:
        return list(range(length))
    bits -= common
    a, b, c = a >> common, b >> common, c >> common
    modulus = 2**bits
    if b % 2:
        residues = lift_roots(a, b, c, bits)
    elif a % 2:
        inverse = pow(a, -1, modulus)
        center = (b//2)*inverse % modulus
        target = (center**2-inverse*c) % modulus
        if target == 0:
            modulus = 2**((bits+1)//2)
            residues = [-center % modulus]
        elif order(target) % 2:
            return []
        else:
            shift = order(target)//2
            roots = lift_roots(1, 0, -(target >> (2*shift)), bits-2*shift)
            modulus = 2**(bits-shift)
            residues = [((r << shift)-center) % modulus for r in roots]
    else:
        return []
    return sorted(j for r in residues for j in range(r, length, modulus))


def reduced_run(run, base, tstar, origin, step, rows, stats):
    """Solve on the single clipped line before testing the full equation."""
    if not run:
        return []
    r, w, dr, dw, length = run
    scale = 16*base**2
    extra = 2*order(rows)-3

    def value(j):
        total = second(tstar+base*(w+j*dw))-origin-(r+j*dr)*step
        assert total % scale == 0
        return (total//scale) % 2**extra

    if length <= 2:
        keep = [j for j in range(length) if value(j) == 0]
    else:
        x, y, z = map(value, range(3))
        a = z-2*y+x
        b, c = 2*(y-x)-a, 2*x
        assert order(a) == 2*order(dr)
        keep = quadratic(a, b, c, extra+1, length)
        stats["long runs"] += 1
    assert len(keep) <= 2
    return [(r+j*dr, tstar+base*(w+j*dw)) for j in keep]


def short_tests():
    stats = Counter()
    for bits in range(2, 9):
        for a, b, c in product(range(-4, 5), repeat=3):
            expected = [x for x in range(2**bits) if ((a*x+b)*x+c) % 2**bits == 0]
            assert quadratic(a, b, c, bits, 2**bits) == expected
            stats["quadratics"] += 1
    print("roots", dict(stats))


def check(rows, base, tstar, width, origin, step, size, stats):
    """Compare the short method with every row of the affine and full inverse."""
    modulus = 16*base
    strip = modulus*base
    unit = pow(16*tstar+3+8*base, -1, modulus)
    slope = step//base*unit % modulus
    assert slope % 2 and (origin-second(tstar)) % base == 0
    start = (origin-second(tstar))//base*unit % modulus
    run = clipped_run(rows, modulus, slope, start, width, stats)
    simple = []
    for r in range(rows):
        w = (start+r*slope) % modulus
        if w < width:
            simple.append((r, w))
    if run:
        r0, w0, dr, dw, count = run
        assert [(r0+j*dr, w0+j*dw) for j in range(count)] == simple
    else:
        assert not simple
    precision = strip*2**(2*order(rows)-3)
    assert size % precision == 0
    keep = reduced_run(run, base, tstar, origin, step, rows, stats)
    expected = [(r, tstar+base*w) for r, w in simple
                if (second(tstar+base*w)-origin-step*r) % precision == 0]
    assert expected == keep
    full = [(r, t) for r, t in keep if (second(t)-origin-step*r) % size == 0]
    direct = []
    for r in range(rows):
        t = tstar+(invert(origin+r*step, size)-tstar) % size
        if t < tstar+base*width:
            direct.append((r, t))
    assert full == direct
    field = Field(4)
    tag = 0
    for r, t in full:
        tag ^= field.power(2, second(t)-origin)
    ref = 0
    for r, t in direct:
        i = (second(t)-origin-step*r)//size
        ref ^= field.power(2, step*r+i*size)
    assert tag == ref
    stats["panels"] += 1
    stats["row checks"] += rows
    stats["affine hits"] += len(simple)
    stats["substitutions"] += len(keep)
    stats["full hits"] += len(full)
    return full


def grids():
    rng = Random(160)
    stats = Counter()
    for rows, b in ((8, 14), (16, 18), (32, 24), (1024, 42)):
        base, size = 2**b, 2**(3*b+5)
        modulus = 16*base
        width = modulus//(8*rows**2)
        for _ in range(32 if rows == 1024 else 128):
            tstar = rng.randrange(-base*width//2, base*width//2)
            origin = second(tstar)+base*rng.randrange(-size//base, size//base)
            step = base*(2*rng.randrange(size//(2*base))+1)
            check(rows, base, tstar, width, origin, step, size, stats)
        for gap in (1, 2, 3, 4):
            for scale in (-3, -1, 1, 3):
                tstar = -base*(width//2)+5
                # Arrange a step with this gap and small signed displacement.
                count = min(rows, 6)
                shift = scale*gap
                if abs(shift)*count >= width:
                    continue
                w = width//2
                root = tstar+base*w
                step = (second(root+base*shift)-second(root))//gap
                for adjustment in (0, 16*base**2, 8*base**2):
                    check(rows, base, tstar, width, second(root), step+adjustment, size, stats)
        for w in (0, width-1):
            tstar = -base*width//2
            root = tstar+base*w
            for slope in (-1, 1):
                step = second(root+base*slope)-second(root)
                check(rows, base, tstar, width, second(root), step, size, stats)
    assert stats["long runs"] and stats["negative slopes"]
    print("strips", dict(stats))


def guarded():
    base, size, rows = 2**12, 2**41, 4
    step = 25*base
    bound = isqrt(9+32*(size-1))
    low, high = (-3-bound+15)//16, (-3+bound)//16
    stats = Counter()
    field = Field(3)
    unit = field.power(2, pow(step, -1, field.order))
    for u in range(-16, 17):
        left = u*(3*u-1)//2
        bottom = isqrt(3*size//32)
        for t in range(bottom, bottom+25):
            origin = left+second(t)
            if (96*(origin+size)+31) % 25 != 5:
                continue
            assert 0 < origin < origin+step*(rows-1) < size
            direct = via = 0
            for x in range(-5, 6):
                source = x*(3*x-1)//2
                start = origin-source
                tstar = low+(invert(start, base)-low) % base
                width = (high-tstar)//base+1
                for r, partner in check(rows, base, tstar, width, start, step, size, stats):
                    delta = second(partner)-start
                    assert delta == r*step
                    via ^= field.power(unit, delta)
                    direct ^= field.power(2, r)
            assert via == direct
            stats["guarded origins"] += 1
    assert stats["guarded origins"] and stats["full hits"]
    print("guarded", dict(stats))


def sharp_extra():
    stats = Counter()
    for power in range(3, 11):
        rows = 2**power
        base = 2**(2*power+16)
        scale = 16*base**2
        tstar = -base*(2*rows)+7
        width = 6*rows+1
        root = tstar+base*2*rows
        origin = second(root)
        step = (16*root+3)*base+2*rows*base**2
        extra = 2*power-3
        modulus = scale*2**extra
        run = clipped_run(rows, 16*base, 1+8*base, 2*rows, width, stats)
        assert run and run[-1] == rows//2
        survivors = reduced_run(run, base, tstar, origin, step, rows, stats)
        wrong = []
        for r in range(0, rows, 2):
            value = second(root+base*r)-origin-r*step
            if value % (modulus//2) == 0:
                wrong.append(r)
        assert {0, rows//4, rows//2} <= set(wrong)
        assert len(survivors) == 2
        stats["short errors"] += 1
    print("sharp extra", dict(stats))


def sharp_heads():
    """The same prefixes must cover every feasible (row, wrap) pair."""
    rows, modulus = 1024, 2**46
    stats = Counter()
    for slope_bits in range(32):
        start_bits = 31-slope_bits
        if slope_bits <= 19:
            r1, r2 = rows-2, rows-3
            a1 = (modulus+r1-1)//r1 | 1
            a2 = (modulus+r2-1)//r2 | 1
            choices = [(0, a1, 0), (r1, a1, 0), (r2, a2, 0)]
        else:
            r1, r2 = rows-1, rows-2
            a1 = (modulus+r1-1)//r1 | 1
            if slope_bits in (20, 21):
                grid = 2**slope_bits
                a2 = ((4*(grid//r1)+3)*modulus//(4*grid)) | 1
            else:
                a2 = a1
            choices = [(0, a1, 0), (r1, a1, 0), (r2, a2, modulus-r2*a2)]
        heads = set()
        for r, slope, start in choices:
            assert slope % 2 and 0 <= start < modulus
            heads.add((slope*2**slope_bits//modulus, start*2**start_bits//modulus))
            n, w = divmod(r*slope+start, modulus)
            assert n == int(r != 0) and w < 2*rows
        assert len(heads) == 1 and r1 != r2
        stats["failed allocations"] += 1
    print("sharp heads", dict(stats))


def physical():
    k, b, m = H//2, 110_730_997, H-59
    assert 3*b > H
    assert 4*(k+5) < 2**30
    assert k+31+50-(178_011_516-11_000_000) == -915_015
    assert 17_200_003+k-b+3 < k
    assert k+17_200_003+22+20+68 < 2*k-49
    assert 2*b+21 < m and b+21 < 178_011_480
    assert k-b+22 < b+4 and k-24-b > 12
    assert 1023*(4*1024-2) < 4*1024**2
    assert 2*b+21 == 221_462_015
    print("physical precision", 2*b+21, "row size", 2**10)


def rotation_bound(modulus, slope, common):
    """Fourier bound on the absolute count error, in units of 1/(4*common²)."""
    def weight(x):
        return common//min(x, modulus-x)

    return modulus*sum(weight(h)*weight(h*slope % modulus) for h in range(1, modulus))


def census():
    stats = Counter()
    for base in (8, 16, 32, 64):
        modulus, period = 16*base, 2*base
        denominator = lcm(*range(1, base+1))
        bounds = {d: rotation_bound(period, d, denominator) for d in range(1, period, 2)}
        for branch, target, odd in product((0, 1), (0, 7, 51), (1, 3)):
            ratios, slopes, paired = Counter(), Counter(), Counter()
            for v in range(base):
                lower = -base*3-1
                t = lower+(invert(target-first(v, branch), base)-lower) % base
                inv = pow(16*t+3+8*base, -1, modulus)
                slope = odd*inv % modulus
                slopes[slope] += 1
                ratio = -(12*v+6*branch-1)*inv % period
                ratios[ratio] += 1

                def offset(h):
                    value = target-first(v+base*h, branch)-second(t)
                    assert value % base == 0
                    return value//base*inv % modulus

                for parity in (0, 1):
                    derivative = 12*v+6*branch-1+12*base*(parity+1)
                    step = -derivative*inv % (8*base)
                    paired[step] += 1
                    origin = offset(parity)
                    for j in range(-9, 11):
                        assert (origin+2*step*j-offset(parity+2*j)) % modulus == 0
                        stats["two-class lifts"] += 1
                for residue in range(-11, -3):
                    start = offset(residue)
                    n = 11+(v+residue) % 9
                    counts = [0]*period
                    for j in range(n):
                        actual = offset(residue+8*j)
                        assert actual == (start+8*ratio*j) % modulus
                        counts[actual//8] += 1
                    prefix = low = high = 0
                    for count in counts:
                        prefix += period*count-n
                        low, high = min(low, prefix), max(high, prefix)
                    assert (high-low)*4*denominator**2 <= period*bounds[ratio]
                    stats["progressions"] += 1
                    linear = -(12*v+6*branch-1)*inv
                    stats["curvature errors"] += start != (offset(0)+linear*residue) % modulus
            assert len(slopes) == base and len({a % 16 for a in slopes}) == 1
            assert len(paired) == 2*base and len({d % 4 for d in paired}) == 1
            assert len(ratios) == base//2 and set(ratios.values()) == {2}
            assert len({r % 4 for r in ratios}) == 1
            assert sum(bounds[r] for r in ratios) < 4*denominator**2*len(ratios)*2*period.bit_length()**2
            for cells in (2, 4, 8):
                heads = Counter(a*cells//modulus for a in slopes)
                assert set(heads.values()) == {base//cells}
            stats["panels"] += 1
    assert stats["curvature errors"]
    for base in (128, 256):
        modulus = 16*base
        for rows, cells in product((4, 8), (8, 16, 32)):
            for gap in range(1, rows):
                if modulus//cells < 16*(gap & -gap):
                    continue
                shifts = [a*gap % modulus for a in range(3, modulus, 16)]
                close = sum(min(x, modulus-x) < modulus//cells for x in shifts)
                assert close*cells == 2*base
                stats["close shifts"] += 1
    k, b, q = H//2, 110_730_997, 55_365_300
    assert (2+(b+2)*7//10+1)**2 < 2**53 and b+4-q > 13
    assert b+1+10+53+1-(k-24) <= -55_365_334
    assert b+1+10+53+1-(k-24) < 10-q-40
    print("rotation census", dict(stats))


if __name__ == "__main__":
    physical()
    rational_orbits()
    flows()
    odd_bands()
    short_tests()
    head_tests()
    sharp_heads()
    sharp_extra()
    grids()
    guarded()
    census()
    physical_cells()

