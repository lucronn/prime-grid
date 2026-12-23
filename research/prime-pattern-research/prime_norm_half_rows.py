"""Small signed-row experiments with two modular projections and one quadratic."""

from collections import Counter
from itertools import product
from math import gcd, isqrt

from pell import floor_sum
from prime_norm_extrema import minimum
from prime_norm_half_jump import address, first, positive, second
from theta_decode import Field


def endpoints(n, low, high, start, step, modulus, stats):
    """First and last indices in the strip, with their signed ordinates."""
    width = high-low+1
    assert 0 < width <= modulus

    def count(length):
        stats["prefixes"] += 1
        return (floor_sum(length, modulus, step, start-low)
                - floor_sum(length, modulus, step, start-high-1))

    total = count(n)
    if not total:
        return []
    ends = []
    for target in sorted({1, total}):
        left, right = 0, n
        while right-left > 1:
            mid = (left+right)//2
            if count(mid) < target:
                left = mid
            else:
                right = mid
        ends.append((left, low+(start+left*step-low) % modulus))
    return ends


def inverse_extrema(n, low, high, start, step, modulus, stats):
    """Independent index extrema using the image lattice, including nonunits."""
    g = gcd(step, modulus)
    base = low+(start-low) % g
    if base > high:
        return []
    period = modulus//g
    length = (high-base)//g+1
    a = pow(step//g, -1, period)
    b = (base-start)//g*a
    left = minimum(length, period, a, b, stats)
    if left >= n:
        return []
    right = n-1-minimum(length, period, -a, n-1-b, stats)
    return [(i, low+(start+i*step-low) % modulus) for i in sorted({left, right})]


def strip(n, low, high, start, step, modulus, stats):
    """Give (constant, slope, denominator) for a collinear strip, or no hits."""
    assert (n-1)*(high-low) < modulus and high-low < modulus
    ends = endpoints(n, low, high, start, step, modulus, stats)
    stats["strip size", len(ends)] += 1
    if not ends:
        return None
    i, w = ends[0]
    if len(ends) == 1:
        return w, 0, 1
    j, z = ends[1]
    stats["constant ordinates"] += w == z
    return j*w-i*z, z-w, j-i


def reduced(x, y, modulus):
    """Gauss reduction in the metric |(2a,b)| of aY=bX modulo modulus."""
    a, b = 1, y*pow(x, -1, modulus) % modulus
    c, d = 0, modulus
    while True:
        length = 4*a*a+b*b
        if length > 4*c*c+d*d:
            a, b, c, d = c, d, a, b
            continue
        dot = 4*a*c+b*d
        if 2*abs(dot) <= length:
            assert abs(a*d-b*c) == modulus
            return (a, b), (c, d)
        q = (2*dot+length)//(2*length)
        c, d = c-q*a, d-q*b


def roots(a, b, c):
    if not a:
        assert b
        return {-c//b} if c % b == 0 else set()
    delta = b*b-4*a*c
    if delta < 0 or isqrt(delta)**2 != delta:
        return set()
    z = isqrt(delta)
    return {j//(2*a) for j in {-b-z, -b+z} if j % (2*a) == 0}


def intersect(row, base, direction, denominator, stats):
    """Solve on the rational line (base + j*direction)/denominator in (u,v,i)."""
    r, s, scale, width, height, origin, gap, n = row
    u, v, i = base
    du, dv, di = direction
    x, y = denominator*r+scale*u, denominator*s+scale*v
    dx, dy = scale*du, scale*dv
    a = 2*dx*dx+24*dy*dy
    b = (4*x+denominator)*dx+(48*y+9*denominator)*dy-gap*di*denominator
    c = 2*x*x+24*y*y+denominator*(x+9*y-denominator*origin-gap*i)
    stats["quadratics" if a else "linear"] += 1
    counts = Counter()
    for j in roots(a, b, c):
        values = [divmod(p+j*q, denominator) for p, q in zip(base, direction)]
        if any(rem for _, rem in values):
            stats["nonintegral"] += 1
            continue
        (u1, _), (v1, _), (i1, _) = values
        if 0 <= u1 < width and 0 <= v1 < height and 0 <= i1 < n:
            assert first(r+scale*u1)+second(s+scale*v1) == origin+gap*i1
            counts[i1] += 1
    stats["exact"] += counts.total()
    return counts


def fixed_r(row, stats):
    r, s, scale, width, height, origin, gap, n = row
    assert width == 1
    modulus = 4*scale
    inverse = pow(48*s+9, -1, modulus)
    intercept = (origin-first(r)-second(s))//scale
    line = strip(n, 0, height-1, inverse*intercept, inverse*(gap//scale), modulus, stats)
    if line is None:
        return Counter()
    c, f, d = line
    return intersect(row, (0, c, 0), (0, f, d), d, stats)


def fixed_slot(row, stats):
    r, s, scale, width, height, origin, gap, n = row
    modulus = 4*scale
    inverse = pow(4*r+1+2*scale, -1, modulus)
    slope = -(48*s+9)*inverse
    counts = Counter()
    for i in range(n):
        stats["fallback slots"] += 1
        start = (origin+i*gap-first(r)-second(s))//scale*inverse
        line = strip(height, 0, width-1, start, slope, modulus, stats)
        if line is not None:
            c, f, d = line
            counts.update(intersect(row, (c, 0, i*d), (f, d, 0), d, stats))
    return counts


def projected(row, stats):
    """Return None for an unresolved class. An empty Counter certifies no hits."""
    r, s, scale, width, height, origin, gap, n = row
    modulus = 4*scale
    x, y = 4*r+1+2*scale, 48*s+9
    intercept, rem = divmod(origin-first(r)-second(s), scale)
    assert not rem and gap % scale == 0
    inverse = pow(x, -1, modulus)
    rows = reduced(x, y, modulus)
    lines = []
    for a, b in rows:
        left, top = a*(width-1), b*(height-1)
        low, high = min(0, left)+min(0, top), max(0, left)+max(0, top)
        if max(1, n-1)*(high-low) >= modulus:
            continue
        m = a*inverse % modulus
        line = strip(n, low, high, m*intercept, m*(gap//scale), modulus, stats)
        if line is None:
            stats["empty by projection"] += 1
            return Counter()
        lines.append(line)
    if len(lines) != 2:
        a, b = rows[0]
        assert 4*a*a+b*b < (4*n*height)**2
        return None
    (a, b), (c, d) = rows
    (e, f, g), (h, j, l) = lines
    denom = g*l*(a*d-b*c)
    base = (e*l*d-h*g*b, h*g*a-e*l*c, 0)
    direction = (f*l*d-j*g*b, j*g*a-f*l*c, denom)
    stats["paired"] += 1
    return intersect(row, base, direction, denom, stats)


def signed_row(k, bits, r, origin, gap, n, fixed=False):
    scale = 2**bits
    radius = 2**(k-4)
    s = address(origin, r, bits)
    s = -radius+(s+radius) % scale
    if not fixed:
        r = -2*radius+(r+2*radius) % scale
    width = 1 if fixed else 4*radius//scale
    return r, s, scale, width, 2*radius//scale, origin, gap, n


def adaptive(k, t, origin, gap, n, stats):
    stack = [(2, r) for r in range(4)]
    counts = Counter()
    while stack:
        bits, r = stack.pop()
        row = signed_row(k, bits, r, origin, gap, n)
        stats["classes"] += 1
        hits = projected(row, stats)
        if hits is None:
            if bits < t:
                stats["split"] += 1
                stack.extend([(bits+1, r), (bits+1, r+2**bits)])
                continue
            hits = fixed_slot(row, stats)
            stats["missed by skipping"] += hits.total()
        counts.update(hits)
    return counts


def strips():
    stats = Counter()
    for modulus in (1, 2, 4, 8, 16):
        for step, start, width in product(range(modulus), range(modulus), range(1, modulus+1)):
            low = -modulus//2
            high = low+width-1
            for n in (1, modulus//2+1, 2*modulus+1):
                direct = [(i, low+(start+i*step-low) % modulus) for i in range(n)
                          if (start+i*step-low) % modulus < width]
                ends = sorted(set(direct[:1]+direct[-1:]))
                assert ends == endpoints(n, low, high, start, step, modulus, stats)
                assert ends == inverse_extrema(n, low, high, start, step, modulus, stats)
                if (n-1)*(width-1) < modulus and len(ends) == 2:
                    (i, w), (j, z) = ends
                    assert all((q-i)*(z-w) == (h-w)*(j-i) for q, h in direct)
                    stats["tied ends"] += w == z
                stats["strips"] += 1
    border = [(i, i*4 % 16) for i in range(5) if i*4 % 16 <= 4]
    assert border == [(0, 0), (1, 4), (4, 0)]
    assert stats["tied ends"]
    print("strips", dict(stats))


def ratio_key(target, ratio, bits):
    """Invert a slope class by lifting the other signed coordinate."""
    scale = 2**bits
    inverse = pow(ratio, -1, scale)
    shift = (9-ratio-2*scale*ratio)//4*inverse % scale
    slope = 12*inverse % scale
    s = (target-first(shift)) % 2
    precision = 1
    while precision < bits:
        precision = min(2*precision, bits)
        modulus = 2**precision
        r = (shift+slope*s) % modulus
        error = target-first(r)-second(s)
        derivative = (4*r+1)*slope+48*s+9
        s = (s+error*pow(derivative, -1, modulus)) % modulus
    return (shift+slope*s) % scale, s


def graphs():
    stats = Counter()
    for bits in range(2, 7):
        scale, modulus = 2**bits, 2**(bits+2)
        for target in range(scale):
            counts = Counter()
            keys = set()
            short = Counter()
            for r in range(scale):
                s = address(target, r, bits)
                x, y = 4*r+1+2*scale, 48*s+9
                (a, b), (c, d) = reduced(x, y, modulus)
                best = 4*a*a+b*b
                assert 3*best*(4*c*c+d*d) <= 16*modulus**2
                assert (a*y-b*x) % modulus == (c*y-d*x) % modulus == 0
                ratio = y*pow(x, -1, modulus) % modulus
                assert ratio_key(target, ratio, bits) == (r, s)
                assert (ratio-y*pow(4*r+1, -1, modulus)) % modulus == 2*scale
                keys.add(ratio)
                children = set()
                for child in (r, r+scale):
                    other = address(target, child, bits+1)
                    lifted = (48*other+9)*pow(4*child+1+4*scale, -1, 2*modulus)
                    children.add(lifted % (2*modulus))
                low = (ratio+2*scale) % modulus
                assert children == {low, low+modulus}
                for j in range(2, bits+1):
                    short[j] += best < 4**j
                bound = isqrt(best)//2
                for u in range(1, scale):
                    v = (u*ratio+modulus//2) % modulus-modulus//2
                    counts[u, v] += 1
                    if u <= bound:
                        assert 4*u*u+v*v >= best
                assert bound < scale
                stats["bases"] += 1
            assert keys == set(range(1, modulus, 4))
            assert all(count < 4**(j-1) for j, count in short.items())
            stats["short bounds"] += len(short)
            diamonds = Counter()
            for (u, v), number in counts.items():
                g = gcd(u, scale)
                assert number <= g and gcd(v, scale) == g and (u-v) % (4*g) == 0
                diamonds[(2*u+abs(v)).bit_length()] += number
                stats["directions"] += 1
                stats["tight"] += number == g
            cumulative = 0
            for j in range(2, bits+1):
                cumulative += diamonds[j]
                assert cumulative == 4**j//8-2**(j-2)
                stats["diamond counts"] += 1
    assert stats["tight"]
    print("graphs", dict(stats))


def runs():
    stats, horizontal = Counter(), Counter()
    for k in (8, 9, 10):
        radius = 2**(k-4)
        grid = Counter(first(r)+second(s) for r in range(-2*radius, 2*radius)
                       for s in range(-radius, radius))
        norms = positive(2**(2*k)-1)
        for t, multiplier, a, high, reverse in product((k-4, k-3), range(1, 5), range(4),
                                                       (False, True), (False, True)):
            scale = 2**t
            gap = 3*scale*multiplier
            origin = 3*((2**(2*k-5)-1-3*gap)//3-a) if high else 3*a
            if reverse:
                origin, gap = origin+3*gap, -gap
            assert min(origin, origin+3*gap) >= 0
            direct = Counter({i: grid[origin+i*gap] for i in range(4)})
            assert all(direct[i] == norms[31+32*(origin+i*gap)] for i in range(4))
            assert adaptive(k, t, origin, gap, 4, stats) == direct
            result = Counter()
            for r in range(-2*radius, 2*radius):
                row = signed_row(k, t, r, origin, gap, 4, fixed=True)
                hits = fixed_r(row, horizontal)
                result.update(hits)
                # Relative to the least signed r in this low class, odd
                # horizontal offsets require the extra 2T term modulo 4T.
                if (r+2*radius)//scale % 2:
                    stats["lost without correction"] += hits.total()
            assert result == direct
            stats["progressions"] += 1
    assert stats["missed by skipping"] and stats["lost without correction"]
    print("adaptive", dict(stats))
    print("fixed r", dict(horizontal))
    scale = 32
    origin, gap = 24*scale**2-18*scale, 9*scale
    row = signed_row(11, 5, 0, origin, gap, 5, fixed=True)
    assert fixed_r(row, horizontal) == Counter({1: 1, 3: 1})
    tied = signed_row(11, 5, 0, 0, 12*scale**2, 5, fixed=True)
    assert fixed_r(tied, horizontal) == Counter({0: 1})


def masks():
    field = Field(22)
    stats = Counter()
    norms = positive(2**16-1)
    for gap in (48, 96, 144, 192):
        rows = {}
        for n, a in product((8, 4), range(4)):
            rows[n, a] = adaptive(8, 4, 3*a, gap, n, stats)
        for origins in product(range(4), repeat=3):
            direct = reply = 0
            for row, a in enumerate(origins):
                n = 4 if row else 8
                for i in range(n):
                    tag = ((i+4*(row-1)) << 23 if row
                           else 1 ^ (i << 1) ^ (field.power(i, 3) << 23))
                    if rows[n, a][i] % 2:
                        reply ^= tag
                    if norms[31+32*(3*a+i*gap)] % 2:
                        direct ^= tag
            assert reply == direct
            stats["masks"] += 1
    print("masks", dict(stats))


def physical():
    k, t, p = 166_096_420, 117_521_795, 110_730_961
    assert 2*k-3*p+40 == -3
    assert 2*k-3*(p-1)+38 == -2
    assert 2*k-3*t+40+24 == -20_372_481
    assert 3*t > 2*k and 2**67 > 365*86400*320*10**9*8
    last = p-3
    assert 3*last-2*k-37 == -3
    assert 2*last-k-17 == 55_365_479
    assert (2**22-1)*(2**30-1)*(2**20+1) > 2**72
    assert (2**20+1)**2+1 < 2**40+2**22
    assert 5*(14*(2**18+1)+8*2**18) < 8*14*2**18
    print("initial bits, fallback exponent, rare-class exponent",
          p, 2*(k-t)+40+23, 2*k-3*t+40+24)


if __name__ == "__main__":
    strips()
    graphs()
    runs()
    masks()
    physical()
