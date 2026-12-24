"""Validate the weighted six-coordinate pivot and both 52-bit roundings.

Run with Python 3.10 or later and assertions enabled. Standard library only.
"""

from fractions import Fraction as Fr
from itertools import product
from math import prod
from random import Random


M = 1 << 18
H_MIN, MAX_HEIGHT, UPPER = 833_544_587_590, 905_348_082_328, 1_087_000
# gfn_family_four_sign_host.FIELDS in native order. Each prime is 1 mod 2M.
FIELDS = tuple(1+2*M*k for k in (2070, 2067, 2049, 2015, 2010, 2105, 2102, 2097, 2090, 2084, 2081))
Q = FIELDS[5:]
V = prod(Q)
COFACTORS = [V//q for q in Q]
HALF = [q//2 for q in Q]
# To reconstruct these (a,b,j) in the project, import grid, targets and
# PILOTS from gfn_family_four_sign_pell24_carry. For x,y,k,s in targets()
# use a,r=grid.eighth(x,y), b=s*r, j=PILOTS[k]. Equivalently, a+b√2 is
# the eighth power of 928746−8019√2, 916592−57287√2, or 922270+92227√2.
SIGNED = (
    (555885873123511453264464383151252101691968093712, -38277361856816102997311318896112008281841560192, 1),
    (609323144475040155744730257173266757268947168272, -262832092468126432670001638392187110568611611648, -3),
    (831335744028780506121011081440484937189956282896, 478550654442653783903723228569366535817049683840, 4),
)
CONTROLS = (609_837_546_164, 589_428_981_388, 589_422_391_597)  # gfn_family_four_sign_visits
BEST = (
    *((15, x, 9, 5, 5, 11) for x in (8, 16)),
    *((5, x, 9, 10, 5, 11) for x in (4, 8, 14, 16)),
    *((15, x, 9, 10, 5, 11) for x in (8, 16)),
    (7, 8, 9, 10, 7, 11), (14, 16, 9, 10, 14, 11),
)
L_BOUND = max(Q)+(102*max(HALF)+M-1)//M
PHASE = (2**17-1) << 17


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def fits(x, bits):
    return -(1 << (bits-1)) <= x < 1 << (bits-1)


def rounded(num, den):
    return (2*num+den)//(2*den)


def rotate(values):
    a, b, c, d = values
    return b-d, a+c, b+d, c-a


def guards():
    radius, offset = 2*UPPER**8, 2_140_758_220_993
    inverse = Fr(radius, H_MIN**8)
    tail = 3*V*offset*inverse**2/(1-offset*inverse)
    for length in (M+sum(HALF), L_BOUND+sum(HALF)-min(HALF)):
        assert Fr(3*length, 2**53)+tail < Fr(1, 2**19)
    for c in COFACTORS:
        unit = Fr(3*c << 52, M*MAX_HEIGHT**4)
        assert 17*unit < 2**31-Fr(1, 2) < 18*unit
    # Reserve half a level per unit of output scale. Check the next S too.
    for total, cap in ((6, 2235), (12, 2230), (102, 2153)):
        base = M*Fr(995, 1000)+Fr(total, 2)
        step = M*Fr(radius+offset, V)
        assert base+cap*step < M <= base+(cap+1)*step
    assert max(102*(2*M-1)+M, 102*((max(HALF)+2*M-1)//(2*M)), L_BOUND) < 2**31


def floor_scale(x, scale):
    """Arithmetic shift for powers of two, otherwise emulate SQRDMULH."""
    assert fits(x, 30)
    s = scale.bit_length()-1
    if scale == 1 << s:
        return x >> s
    extra = int(scale == 15)
    s += extra
    reciprocal = rounded(1 << (31+s), scale)
    error = scale*reciprocal-(1 << (31+s))
    assert 2*scale+abs(error) < 4 << s
    word = reciprocal-(extra << 31)
    assert fits(word, 32)
    high = ((x*word+(1 << 30)) >> 31)+extra*x
    assert fits(high, 32)
    return high >> s


def packets(scales):
    """Corners stress the arithmetic box. Other rows encode known integers."""
    encoders = [(-M*pow(c*l, -1, q)) % q for q, c, l in zip(Q, COFACTORS, scales, strict=True)]
    rng = Random(20261224)
    limit = 995*V//1000
    known = [-limit, limit, -1, 1, 0, -limit+1, limit-1, 2]
    known.extend(rng.randint(-limit, limit) for _ in range(24))
    corners = list(product(*[(-h, h) for h in HALF]))
    result = []
    for i in range(len(corners)+len(known)):
        if i < len(corners):
            y, parity = corners[i], i % 2
        else:
            d = known[i-len(corners)]
            y = tuple((d*w+q//2) % q-q//2 for q, w in zip(Q, encoders, strict=True))
            parity = d & 1
        low = dot(scales, [v % (2*M) for v in y])
        high = dot(scales, [v >> 19 for v in y])
        level = (low+M*parity+M) % (2*M)-M
        correction = ((level-low) >> 18)-2*high
        levels = tuple(((q-1)//M)*level+correction for q in Q)
        assert all(abs(l) <= L_BOUND and M*l == q*level-dot(scales, y)
                   for q, l in zip(Q, levels, strict=True))
        numerator = V*level-sum(c*l*v for c, l, v in zip(COFACTORS, scales, y, strict=True))
        digit, remainder = divmod(numerator, M)
        assert not remainder and digit % 2 == parity
        if i >= len(corners):
            assert digit == d
        draw = (0, 65535, 32767, 32768)[i % 4] if i < 72 else rng.randrange(65536)
        result.append((level, y, levels, digit, 2*draw+1))
    return result


def pivot_coefficients(a, b, f, scales, pivot, others, coords):
    """Quantize in seven coordinates and separately in six coordinates."""
    before, after, original = [], [], []
    den = a*a-2*b*b
    scale = scales[pivot]
    for channel in (a, -b):
        num = (f*channel) << 52
        head = rounded(num*V, M*den)
        digits = [rounded(-num*c*l, M*den) for c, l in zip(COFACTORS, scales, strict=True)]
        assert fits(head, 64)
        original.append((head, *digits))
        e = digits[pivot]
        low = [scale*head+Q[pivot]*e, *(scale*digits[i]-scales[i]*e for i in others)]
        before.append((low, -e))
        direct = [rounded(num*c, den) for c in coords]
        high = rounded(direct[0], M)
        direct[0] -= M*high
        after.append((direct, high))
    return original, before, after


def signed_bounds(plan, scale, limits):
    low_bound = high_bound = 0
    for factor, (weights, high) in zip((1, 2), plan, strict=True):
        assert all(fits(x, 32) for x in (*weights, high))
        low_bound += factor*dot(limits, map(abs, weights))
        high_bound += factor*L_BOUND*abs(high)
    assert fits(low_bound, 64)
    assert fits(high_bound+(low_bound+M-1)//M+scale*PHASE, 64)


def emissions(a, b, f, j, coords, limits):
    # Actual first five output fields for scalar or signed Shared interiors.
    split = abs(j) == 4
    u, v = 1, 0
    # (1+√2)^8 = 577+408√2. Only the magnitudes enter the bound.
    for _ in range(abs(j)//2 if split else abs(j)):
        u, v = 577*u+816*v, 408*u+577*v
    for p in FIELDS[:5]:
        scale = pow(2*u, -1, p) if split else (1 if b else 1 << 32)
        def center(x):
            return (x*scale+p//2) % p-p//2
        taps = abs(center(a))+2*abs(center(b))
        if b:
            taps += abs(u)+2*abs(v)+int(split)*abs(center(1))
        weights = [center(f*x) for x in coords]
        bound = dot(limits, map(abs, weights))+(taps << 27)
        assert bound+(p << 31) < p << 32 < 2**63
        yield p, weights, scale*f


def check(a, b, f, j, scales, pivot, data, use_before):
    others = [i for i in range(6) if i != pivot]
    coords = [COFACTORS[pivot]]
    coords.extend(scales[i]*((coords[0]-COFACTORS[i])//M) for i in others)
    limits = [L_BOUND, *(HALF[i] for i in others)]
    original, before, after = pivot_coefficients(a, b, f, scales, pivot, others, coords)
    paths = [(after, 1)]
    if use_before:
        assert all(fits(x, 32) for channel in original for x in channel[1:])
        paths.append((before, scales[pivot]))
        signed_bounds(before, scales[pivot], [M, *limits[1:]])
    signed_bounds(after, 1, limits)
    fields = list(emissions(a, b, f, j, coords, limits))
    den = a*a-2*b*b
    wrong = changes = boundary = 0
    witness = None
    for start in range(0, len(data), 4):
        packet = data[start:start+4]
        exact = rotate([digit for _, _, _, digit, _ in packet])
        plain = [(level, *y) for level, y, *_ in packet]
        baseline = rotate([dot(original[1], row) for row in plain])
        baseline = [w+dot(original[0], row) for w, row in zip(baseline, plain, strict=True)]
        vectors = []
        for level, y, levels, digit, _ in packet:
            vector = [levels[pivot], *(y[i] for i in others)]
            assert dot(coords, vector) == digit
            for p, weights, mult in fields:
                assert (dot(weights, vector)-mult*digit) % p == 0
            vectors.append(vector)
        for plan, scale in paths:
            (local, h0), (side, h1) = plan
            rows = vectors if plan is after else [[lane[0], *x[1:]] for lane, x in zip(packet, vectors)]
            low = rotate([dot(side, row) for row in rows])
            high = rotate([h1*x[0] for x in vectors])
            for i, (_, _, _, digit, draw) in enumerate(packet):
                t = low[i]+dot(local, rows[i])
                z = high[i]+h0*vectors[i][0]
                combined = t+M*z
                if plan is before:
                    assert combined == scale*baseline[i]
                target = f*(a*digit-b*exact[i]) << 52
                assert abs(combined*den-scale*target) < scale*(den << 33)
                top = z+(t >> 18)+scale*(draw << 17)
                h = floor_scale(top >> 34, scale)
                assert h == (combined+scale*(draw << 35))//(scale << 52)
                assert abs(h) < 2**27
                changes += h != ((baseline[i]+(draw << 35)) >> 52)
                wrong += scale > 1 and h != (top >> 34)
                if plan is after and use_before and start >= 64:
                    # Deliberately choose the closest rounding boundary. This
                    # tests bit equivalence, independently of the normal draws.
                    near = (-(baseline[i] >> 36)-1) % (1 << 16)
                    midpoint = (2*near+1) << 35
                    old_h = (baseline[i]+midpoint) >> 52
                    new_h = (combined+midpoint) >> 52
                    if old_h != new_h:
                        boundary += 1
                        if witness is None:
                            witness = (start+i, near, old_h, new_h)
    return wrong, changes, boundary, witness


def geometries():
    for k, (a, b, j) in enumerate(SIGNED):
        yield f"Pell {k}", a, b, j
        yield f"Scalar {k}", 4*CONTROLS[k]**4, 0, 0
    yield "Synthetic maximum height", MAX_HEIGHT**4, 0, 0


def check_scale_19():
    """Test direct rounding beyond the weighted seven-coordinate cap."""
    scales = (19, 16, 9, 2, 1, 1)
    assert sum(scales) <= 102  # The level and carry bounds depend on the sum.
    data = packets(scales)
    total = changes = 0
    print("Direct rounding, scales", scales)
    for family, a, b, j in geometries():
        den = M*(a*a-2*b*b)
        first = rounded((-3*a*COFACTORS[0]*scales[0]) << 52, den)
        assert not fits(first, 32)
        count = 0
        for pivot, f in product(range(6), (1, 3)):
            _, changed, _, _ = check(a, b, f, j, scales, pivot, data, use_before=False)
            count += len(data)
            changes += changed
        print(family, "original f=3 coefficient outside int32, direct checks", first, count)
        total += count
    print("Scale 19 direct, five-field checks, changed h vs unbounded original",
          total, 5*total, changes)


def main():
    guards()
    for scale in range(1, 18):
        for x in (-(1 << 29), -(1 << 29)+1, -scale-1, -scale, -1, 0, 1, scale-1, scale, 2**29-1):
            assert floor_scale(x, scale) == x//scale
    before = after = wrong = changes = boundary = 0
    for family, a, b, j in geometries():
        den = M*(a*a-2*b*b)
        caps = [max(l for l in range(1, 18) if fits(rounded((-3*a*c*l) << 52, den), 32))
                for c in COFACTORS]
        choices = list(BEST)+[(1,)*6, tuple(caps)]
        if family.startswith("Synthetic"):
            choices.extend((l,)*6 for l in range(2, 17))
        legal = []
        for index, scales in enumerate(choices, 1):
            use_before = all(x <= y for x, y in zip(scales, caps, strict=True))
            if index <= len(BEST) and use_before:
                legal.append(index)
            data = packets(scales)
            for pivot, f in product(range(6), (1, 3)):
                result = check(a, b, f, j, scales, pivot, data, use_before)
                errors, changed, nearby, witness = result
                before += len(data)*use_before
                after += len(data)
                wrong += errors
                changes += changed
                if witness and not boundary:
                    print("First boundary discrepancy, scales, pivot, multiplier",
                          family, scales, pivot, f)
                    print("Zero-based row, 16-bit draw, original h, direct h", witness)
                boundary += nearby
        print(family, "caps, admissible before, after", caps, legal, len(BEST))
    assert wrong and boundary
    print("Before, after, five-field checks, missing division failures, changed h",
          before, after, 5*after, wrong, changes)
    print("Adaptive midpoint checks, distinct outputs", before//3, boundary)
    check_scale_19()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
