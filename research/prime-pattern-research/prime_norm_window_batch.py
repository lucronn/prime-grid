"""All high anchor completions on a single shared secant pass. Tiny checks only."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb, isqrt, prod

from prime_norm_half_batch import add, clip, direct_table, positive_count, projection, reduced_basis
from prime_norm_half_jump import address, first, second
from prime_norm_half_rounds import HIGH, L, LOW, PAIR, U, V, WHEEL
from prime_norm_section_shift import log_bounds
from prime_norm_prefix import H, LOSS


def valuation(x):
    assert x
    return (x & -x).bit_length()-1


def cut(interval, slope, intercept, lo, hi):
    """Intersect lo <= slope*t + intercept <= hi with an integer interval."""
    if slope < 0:
        slope, intercept, lo, hi = -slope, -intercept, -hi, -lo
    return range(max(interval.start, -((intercept-lo)//slope)),
                 min(interval.stop, (hi-intercept)//slope+1))


def real_band(a, b, c, width, interval):
    """Return disjoint integer intervals with 0 <= a*t²+b*t+c < width."""
    if not a:
        yield cut(interval, b, c, 0, width-1)
        return
    low = b*b-4*a*c
    high = low+4*a*(width-1)
    if high < 0:
        return
    top = isqrt(high)
    if low <= 0:
        yield cut(interval, 2*a, b, -top, top)
        return
    bottom = isqrt(low-1)+1
    yield cut(interval, 2*a, b, -top, -bottom)
    yield cut(interval, 2*a, b, bottom, top)


def simple(a, b, c, bits):
    """One precision-doubling lift per admissible parity when b is odd."""
    for t in (0, 1):
        if ((a*t+b)*t+c) & 1:
            continue
        precision = 1
        while precision < bits:
            precision = min(2*precision, bits)
            q = 1 << precision
            value = (a*t+b)*t+c
            t = (t-value*pow(2*a*t+b, -1, q)) % q
        yield t


def quadratic_classes(a, b, c, bits):
    """Primitive quadratic zero set modulo 2**bits as (origin, step) pairs."""
    assert (a | b) & 1 and bits > 0
    if b & 1:
        for root in simple(a, b, c, bits):
            yield root, 1 << bits
        return
    half = b//2
    delta = (half*half-a*c) % (1 << bits)
    if not delta:
        step = 1 << ((bits+1)//2)
        yield -half*pow(a, -1, step) % step, step
        return
    order = valuation(delta)
    if order % 2:
        return
    f = order//2
    residual = bits-order
    unit = delta >> order
    if unit % (1 << min(residual, 3)) != 1:
        return
    if residual <= 2:
        roots, step = (1,), 1 << (f+1)
    else:
        # (1+4z)^2 = unit iff z+2z² = (unit-1)/8.
        z = next(simple(2, 1, (1-unit)//8, max(1, residual-3)))
        roots, step = (1+4*z, -1-4*z), 1 << (bits-f-1)
    for root in roots:
        yield ((root << f)-half)*pow(a, -1, step) % step, step


def spatial(a, b, c, p, bits, interval, stats):
    common = min(valuation(a), valuation(b) if b else bits)
    assert common in (2*p+1, 2*p+2, 2*p+3)
    if c % (1 << common):
        return
    aa, bb, cc = a >> common, b >> common, c >> common
    stats["singular"] += not bb % 2
    for root, step in quadratic_classes(aa, bb, cc, bits-common):
        start = interval.start+(root-interval.start) % step
        yield from range(start, interval.stop, step)


def small_arithmetic():
    stats = Counter()
    interval = range(-13, 17)
    for a, b, c, width in product(range(5), range(-6, 7), range(-12, 13), (1, 4, 31)):
        if not (a or b):
            continue
        found = sorted(t for segment in real_band(a, b, c, width, interval) for t in segment)
        assert found == [t for t in interval if 0 <= (a*t+b)*t+c < width]
        stats["bands"] += 1
        stats["wide controls"] += len(found) > 2
    for bits, a, b, c in product(range(1, 9), range(1, 6), range(-5, 6), range(-6, 7)):
        if not ((a | b) & 1):
            continue
        q = 1 << bits
        classes = list(quadratic_classes(a, b, c, bits))
        assert len(classes) <= 2
        assert all(step >= 1 << ((bits+1)//2) for _, step in classes)
        found = sorted(t for x, step in classes for t in range(x, q, step))
        assert found == [t for t in range(q) if ((a*t+b)*t+c) % q == 0]
        stats["dyadic"] += 1
        stats["many roots"] += len(found) > 2
    # a=2,b=-2 is primitive for the secant kernel at x=12y+2.
    # Choose a compatible physical low graph and a translated square.
    for p in (4, 6, 9, 13):
        size = 1 << p
        y = next(y for y in range(size)
                 if (first(12*y+2)+second(y)+1) % size == 0)
        x = (12*y+2) % size
        alpha, beta = 4*x+1+2*size, 48*y+9
        assert (alpha-beta) % (4*size) == 2*size
        for common in (1, 2, 4, 8):
            # Make the direction primitive by giving its undivided
            # secant expression exactly the required valuation.
            a = common
            b = ((4*size-alpha*a)*pow(beta, -1, 8*size)) % (8*size)
            if common == 2:
                b = -2
            assert valuation(a) == valuation(b)
            dr, ds = size*a, size*b
            aa = 2*dr*dr+24*ds*ds
            r = 12*y+2 if common == 2 else x
            bb = (4*r+1)*dr+(48*y+9)*ds
            assert valuation(aa) == 2*p+1+2*valuation(a)
            assert (bb % (1 << (2*p+3)) == 0) == (common == 2)
            bits = 2*p+11
            for shift in (-15, 0, 2, 16):
                cc = -(aa*shift+bb)*shift
                interval = range(-80, 81)
                found = sorted(spatial(aa, bb, cc, p, bits, interval, stats))
                truth = [t for t in interval if ((aa*t+bb)*t+cc) % (1 << bits) == 0]
                assert found == truth and shift in found
                stats["long primitive"] += len(found) > 2
            if common == 2:
                # Move the origin until the scaled derivative vanishes
                # modulo 2^8, then the zero target has many roots.
                q = 1 << (2*p+3)
                if bb % (2*q) == 0:
                    t0 = -(bb//(2*q))*pow(aa//q, -1, 256) % 256
                    shifted = bb+2*aa*t0
                    found = list(spatial(aa, shifted, 0, p, bits, range(-80, 81), stats))
                    assert len(found) == 11 and all(t % 16 == 0 for t in found)
                    stats["square case"] += 1
            stats["bad halvings"] += (alpha*a+beta*b) % (8*size) != 0
            if common == 2:
                assert valuation(4*aa) > 2*p+3
                stats["nonprimitive"] += 1
    assert all(stats[key] for key in ("wide controls", "many roots", "long primitive",
                                      "square case", "bad halvings", "nonprimitive"))
    print("local controls", dict(stats))


def narrow_bands():
    """Generate short exact lines within the real separation regime."""
    stats = Counter()
    k, p = 52, 36
    size = 1 << p
    ceiling = 1 << (2*k-5)
    jump = 3 << (2*p+4)
    width = 8*jump
    interval = range(-12, 13)
    for a, b, di in product((-90, 0, 17, 61), (-30, 0, 21), (-2, -1, 1, 2)):
        dr, ds = size*a, size*b
        r, s = (1 << (k-4))+7, (1 << (k-6))+3
        aa = 2*dr*dr+24*ds*ds
        slope = (4*r+1)*dr+(48*s+9)*ds
        for t0 in (-12, -3, 0, 5, 12):
            for stride in (ceiling//32, abs(slope+aa*(2*t0+1))):
                if stride <= width or (stride-width)**2 <= 4*ceiling*width:
                    continue
                bb = slope-di*stride
                cc = 5*jump-(aa*t0+bb)*t0
                expected = []
                for t in interval:
                    norm = first(r+dr*t)+second(s+ds*t)
                    assert 0 <= norm < ceiling
                    if 0 <= (aa*t+bb)*t+cc < width:
                        expected.append(t)
                found = sorted(t for seg in real_band(aa, bb, cc, width, interval) for t in seg)
                assert t0 in found and found == expected and len(found) <= 2
                stats[len(found)] += 1
    print("narrow band hits", dict(stats))
    assert stats[1] and stats[2]

def replay_lines():
    stats = Counter()
    for p, u, n in ((4, 2, 2), (5, 2, 4), (6, 4, 2), (7, 4, 4),
                    (8, 8, 2), (9, 8, 4), (9, 16, 1)):
        size, v = 1 << p, u//2
        modulus = 4*size**2
        scale = max(u, n)
        scales = (scale//u, scale//v, scale//n)
        table = direct_table(size, u, v, -1)
        limit = min(first(size*u//2), second(size*v//2))-1
        for multiplier, wheel, w in ((2, 1, 1), (6, 3, 2), (4*size, 1, 2),
                                      (12*size, 3, 1), (5, 5, 3)):
            stride = size*multiplier
            bits, count = 2*p+4, 1 << w
            jump = wheel << bits
            starts = (3*size-1, 7*size-1)
            if p == 9:
                # Plant both a nonzero completion and its neighboring false turn.
                y = address(-1, 1, p)
                position = 1 if n > 1 else 0
                starts = (first(1-size)+second(y-size)-jump-position*stride, starts[1])
            found = set()
            for x in range(size):
                y = address(-1, x, p)
                inverse = pow(48*y+9, -1, 4*size)
                slopes = (-(4*x+1+2*size)*inverse % (4*size),
                          multiplier*inverse % (4*size))
                a, b, c, planar, normal = reduced_basis(slopes, 4*size, scales)
                stats["setups"] += 1
                bottom = (-u//2, (-size*v//2-y+size-1)//size, 0)
                box = [(q*lo, q*(lo+length-1))
                       for q, lo, length in zip(scales, bottom, (u, v, n))]
                for row, start in enumerate(starts):
                    carry = (start-first(x)-second(y))//size
                    origin = (0, scales[1]*(carry*inverse % (4*size)), 0)
                    planes = projection(normal, c, origin, box)
                    assert len(planes) <= 1
                    for plane in planes:
                        base = add(origin, plane, c)
                        for line in projection(planar, b, base, box):
                            point = add(base, line, b)
                            interval = clip(point, a, box)
                            stats["clips"] += 1
                            if not interval:
                                continue
                            r, s, i = (z//q for z, q in zip(point, scales))
                            r, s = x+size*r, y+size*s
                            dr, ds, di = (z//q for z, q in zip(a, scales))
                            dr, ds = size*dr, size*ds
                            aa = 2*dr*dr+24*ds*ds
                            bb = (4*r+1)*dr+(48*s+9)*ds-di*stride
                            cc = first(r)+second(s)-start-i*stride
                            stats["solves"] += 1
                            stats["members"] += len(interval)
                            if di:
                                stats["pure"] += not aa
                                bounds = real_band(aa, bb, cc, count*jump, interval)
                                roots = [t for segment in bounds for t in segment]
                                stats["wide toy lines"] += len(roots) > 2
                            else:
                                roots = spatial(aa, bb, cc, p, bits, interval, stats)
                            for t in roots:
                                stats["candidates"] += 1
                                value = (aa*t+bb)*t+cc
                                idx, rem = divmod(value, jump)
                                if not 0 <= idx < count:
                                    continue
                                if rem:
                                    stats["remainder losses"] += 1
                                    continue
                                hit = row, idx, i+t*di, r+t*dr, s+t*ds
                                assert hit not in found
                                found.add(hit)
                                stats["interior"] += interval[0] < t < interval[-1]
            truth = set()
            parity = Counter()
            for row, idx, i in product(range(2), range(count), range(n)):
                target = starts[row]+i*stride+idx*jump
                for x in range(size):
                    for r, s in table.get((x, target % modulus), ()):
                        if first(r)+second(s) == target:
                            truth.add((row, idx, i, r, s))
                            stats["tangent losses"] += (r//size) % 2
                            parity[row, idx, i] += 1
                if 0 <= target <= limit and target % 3 == 0:
                    assert positive_count(32*target+31) == parity[row, idx, i]
                    stats["positive"] += 1
            assert found == truth
            stats["hits"] += len(found)
            stats["upper completions"] += sum(idx != 0 for _, idx, *_ in found)
            masks = Counter()
            for row, idx, i, r, s in found:
                masks[row, idx] ^= 1 << i
            for row, idx in product(range(2), range(count)):
                direct = sum((parity[row, idx, i] % 2) << i for i in range(n))
                assert direct == masks[row, idx]
                stats["answers"] += 1
                if idx:
                    toggles = masks[row, idx-1] ^ direct
                    stats["fresh bits"] += toggles.bit_count()
                    stats["unchanged"] += not toggles
    print("secants", dict(stats))
    assert all(stats[key] for key in ("pure", "tangent losses", "remainder losses",
                                      "positive", "upper completions", "interior"))

def collisions():
    stats = Counter()
    for p, h, k, length in ((2, 3, 6, 6), (3, 5, 8, 8), (4, 6, 10, 11)):
        size, modulus = 1 << p, 1 << h
        depth = h+length
        words = 1 << length
        low = -1
        graph = [address(low, r, h) for r in range(modulus)]
        points = []
        buckets = defaultdict(list)
        for r in range(-(1 << (k-3)), 1 << (k-3)):
            residue = graph[r % modulus]
            start = -(1 << (k-4))
            for s in range(start+(residue-start) % modulus, -start, modulus):
                shift = ((first(r)+second(s)-low)//modulus) % words
                buckets[r % size, shift].append((r, s))
                points.append((r, s))
        assert len(points) == 1 << (2*k-5-h)
        actual = Counter()
        for group in buckets.values():
            for r, s in group:
                for rr, ss in group:
                    if rr != r:
                        actual[(rr-r)//size, (ss-s)//size] += 1
        for a in range(1, 1 << (k-p-2)):
            for b in range(1-(1 << (k-p-3)), 1 << (k-p-3)):
                if not b or valuation(a) != valuation(b):
                    assert not actual[a, b]
                    continue
                j = valuation(a)
                aa, bb = a >> j, b >> j
                e = depth-p-j
                assert e >= h+2
                lows = [r for r, s in enumerate(graph)
                        if ((4*r+1)*aa+(48*s+9)*bb+2*(size << j)*(aa*aa+12*bb*bb))
                        % (4*modulus) == 0]
                assert len(lows) <= 1
                upper = (1 << (k-3-h+max(0, k-e)))*len(lows)
                assert actual[a, b] <= upper
                stats["differences"] += 1
                stats["even"] += j > 0
                stats["occupied"] += actual[a, b] > 0
        for slope_bits in range(0, min(6, length)+1):
            for gap in (1, 2, 3, 4, 6):
                images = Counter((gap*b) % words for b in range(1 << slope_bits))
                cap = 1 << max(0, slope_bits+valuation(gap)-length)
                assert max(images.values()) == cap
                stats["slope panels"] += 1
                stats["independence errors"] += len(images) != words
                for residue in range(words):
                    assert images[residue] <= cap
                    stats["slope residues"] += 1
    print("collision checks", dict(stats))
    assert stats["occupied"] and stats["even"] and stats["independence errors"]


def physical():
    k, h, p = H//2, 110944625, 110730954
    ell = k+375
    same = 2*k-2*p-h-359
    cross = 4*k-2*p-h-10-2*ell+28+46
    assert same == -214052 and cross < same
    assert 3*p == 2*k+22
    assert h-p-1 == 213670
    assert 24+13-(h-p-1)//2 < -106000
    print("log2 same, cross", same, cross)
    for width in (25, 55000000):
        depth = h+k+400-width
        bits = depth-2*p-3
        spacing = (bits+1)//2
        assert spacing >= 289767
        print("width, dyadic bits, chunk exponent", width, bits, spacing)
    max_h = 111817598
    spacing = (max_h+ell-2*p-3+1)//2
    assert k-p-64-spacing-1 > 27139150
    assert 3*(p-16) == 2*(k-16)+6
    assert (H-33)*LOW > 99999999*(3*HIGH+log_bounds(F(5, 4))[1])
    # All bounds use probabilities before taking products.
    eta = F("5.801e-13")
    u, v, c = U/L, V/L, PAIR/L**2
    error = F("8.4e-9")/L
    n = 2**22-1
    fresh = n*(u-eta-error)
    changes = min(2*(i*u-2*i*(i-1)*c-i*(eta+error)) for i in (2050800, 2143504))
    print("adjacent additions, flips, scalar change", float(fresh), float(2*fresh), float(changes))
    assert changes > F(".2444")
    print("per row expected additions over full window", float((2**25-1)*fresh))
    assert F(1, 2**46)-F(1, 2**61)-F(1, 2**100) > F(1, 2**47)
    assert 2*47-37+2 < 61


def group_floor(slots, width):
    count = 1 << width
    positions = slots*count
    rate = 1/(WHEEL*(H-33)*LOW)
    assert 1/(F(".03240017180909")*H*HIGH)-F(1, 2**180) > U/L
    assert rate*L < F(".28110394")
    cross = rate**2+F(1, 2**180)
    gap = 2*(1+F(1, 2**700))/(WHEEL*83048000*LOW)**2
    assert gap < F("5.801e-13")
    mean = positions*U/L
    moment = positions*((count-1)*gap+(positions-count)*cross)
    r = int(moment/mean)+1
    gross = (2*r*mean-moment)/(r*(r+1))
    assert (r-1)*mean <= moment <= r*mean
    extra = rate*(H-33)/(H-289)/2**25+F(1, 2**127)
    assert extra < F("8.4e-9")/L
    net = gross-positions*extra-LOSS
    return mean, moment, r, gross, net


def supply():
    for n, width in ((32, 20), (64, 17), (64, 18), (64, 19), (64, 20), (64, 21)):
        mean, moment, r, gross, net = group_floor(n, width)
        print("grid", n, width, float(mean), float(moment), r, float(gross), float(net))
        assert (net > F(".5")) == (n == 64 and width >= 18)
        for z in range(2*r+5):
            assert z*(2*r+1-z) <= (z > 0)*r*(r+1)
    for width in range(17, 24):
        slots = next(n for n in range(1, 129) if group_floor(n, width)[-1] > F(".5"))
        print("first certified slot count", width, slots, float(group_floor(slots, width)[-1]))
    beta = F("30.865")/(83048000*F(".69314718"))
    assert LOW > F(".69314718")
    for width, order, t, blocks in ((16, 2, 1, 92), (17, 2, 1, 55), (18, 2, 2, 42),
                                     (19, 3, 2, 29), (22, 4, 12, 15)):
        count = 1 << width
        cap = prod(count-j for j in range(order))*beta**order*(1+F(1, 2**700))
        probability = (count*U/L-cap/comb(t, order-1))*order/((t+1)*(order-1))
        for z in range(3*t+9):
            value = z-F(comb(z, order), comb(t, order-1))
            assert value*order <= (z > 0)*(t+1)*(order-1)
        def success(b):
            return 1-(1-probability)**b-LOSS-b*count*F("8.4e-9")/L
        assert success(blocks-1) < F(1, 2) < success(blocks)
        print("independent", width, blocks, float(probability), float(success(blocks)))
    for length in range(1, 9):
        for word in range(1 << length):
            bits = [i for i in range(length) if word >> i & 1]
            assert (bits[0] if bits else -1) == (word & -word).bit_length()-1
    print("bitmap tests", 2**9-2)
    d = 110944629
    assert 3*d-H-26 > 60
    prefix = H-32-d-1
    squares, linear = 2*prefix+d-2, 3*prefix+d-2
    print("proof per path", squares, linear)
    for width, price in product((18, 19), (F(".001"), 0)):
        left = (365-75)*86400-10800-40-4-4*64*2**width*F(".001")
        left -= 2*(squares*F(".0066899224")+linear*price)
        print("seconds after costs", float(left))
    print("two-dimensional exponent", (H-32-7)//3+1)


if __name__ == "__main__":
    small_arithmetic()
    narrow_bands()
    replay_lines()
    collisions()
    physical()
    supply()
