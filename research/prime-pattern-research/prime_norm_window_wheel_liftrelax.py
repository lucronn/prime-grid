"""Small coarse lift boxes and the two short linear congruences."""

from collections import Counter
from itertools import product
from math import gcd, isqrt

from prime_norm_window_wheel_skipblocks import basis, low_root, norm


STATS = Counter()


def center(value, period):
    return (value+period//2) % period-period//2


def spatial(q, x, y):
    return q[0]+q[1]*x+q[2]*y+q[3]*x*x+q[4]*x*y+q[5]*y*y


def setup(v, r, width, m, start, z0, direct):
    u = v//r
    g = gcd(u, m//u)
    d = u//g
    n0 = low_root(start-z0*(9*z0-2), u.bit_length()-1)
    inverse = pow(4*n0+1, -1, u)
    offset = inverse*((start-norm(n0, z0))//u) % u
    slope = inverse*(2-18*z0) % u
    p, q, s, t = basis(slope, u)
    a, a0 = divmod(t*offset, g)
    c, c0 = divmod(-q*offset, g)
    nx = n0+a0*p+c0*s
    zx = z0+a0*q+c0*t
    constant = norm(nx, zx)-start
    first = (4*nx+1)*p+(18*zx-2)*q
    second = (4*nx+1)*s+(18*zx-2)*t
    assert constant % (g*g) == first % g == second % g == 0
    modulus = r*r << direct
    ring = d*d*modulus
    phi = (constant//(g*g), first//g, second//g, 2*p*p+9*q*q,
           4*p*s+18*q*t, 2*s*s+9*t*t)
    phi = tuple(x % ring for x in phi)
    xcap = isqrt((2*r*width)**2//(p*p+q*q))
    ycap = isqrt((2*r*width)**2//(s*s+t*t))
    exceptional = (p*p+q*q)*r**4 < width**2
    assert xcap*ycap <= 2*r**3
    assert not exceptional or ycap == 0
    assert exceptional or xcap <= 2*r**3
    STATS["exception"] += exceptional
    STATS["ordinary thin"] += not exceptional and ycap == 0
    step = inverse*(m//(g*u))

    def panel(word):
        # Center the determinant coordinates, including the d=1 case.
        x0 = center(a+t*step*word, d) if d > 1 else -(a0 >= u//2)
        y0 = center(c-q*step*word, d) if d > 1 else -(c0 >= u//2)
        ax, ay = a0+g*x0, c0+g*y0
        assert -u//2 <= ax < u//2 and -u//2 <= ay < u//2
        ox, oy = n0+ax*p+ay*s, z0+ax*q+ay*t
        level = start+m*word
        e = spatial(phi, x0, y0)-word*(m//(g*g))
        b1 = d*(phi[1]+2*phi[3]*x0+phi[4]*y0)
        b2 = d*(phi[2]+2*phi[5]*y0+phi[4]*x0)
        assert e % (d*d) == b1 % (d*d) == b2 % (d*d) == 0
        small = tuple((val % ring)//(d*d) for val in (e, b1, b2))
        small += tuple(val % modulus for val in phi[3:])
        assert (norm(ox, oy)-level) % (u*u) == 0
        STATS["wrong offset"] += (norm(ox, oy)-start) % (v*v) != (
            (norm(ox, oy)-level) % (v*v))
        return small, (ax, ay), (ox, oy)

    return (n0, p, q, s, t, xcap, ycap, exceptional), panel


def gate(value, rank, r, direct, crop, seed, step):
    bucket = 1 << crop
    remainder = (seed+rank*step) % bucket
    delta = bucket*value-r*r*(seed+rank*step-remainder)
    return not value % (r*r) and not delta % (r*r << (direct+crop))


def relaxed(coeff, r, direct, crop, ranks, seed, step):
    bucket = 1 << crop
    for x, y, xx, xy, yy in product(range(-1, 2), repeat=5):
        value = sum(a*b for a, b in zip(coeff, (1, x, y, xx, xy, yy)))
        for rank in range(ranks):
            code = seed+rank*step
            for rem in range(bucket):
                congruent = (bucket*value-r*r*(code-rem)) % (r*r << (direct+crop)) == 0
                low = value % (r*r) == 0
                reference = (rem == code % bucket and
                             (value-r*r*(code//bucket)) % (r*r << direct) == 0)
                assert (low and congruent) == reference
                STATS["low omitted"] += congruent and not low
                STATS["nonlinear error"] += reference and (xx, xy, yy) != (x*x, x*y, y*y)
                STATS["relaxed"] += 1


def roots(a, b, c):
    delta = b*b-4*a*c
    if delta < 0 or isqrt(delta)**2 != delta:
        return set()
    radius = isqrt(delta)
    return {k//(2*a) for k in (-b-radius, -b+radius) if k % (2*a) == 0}


def grid(v, r, width, digits, direct):
    u = v//r
    m = v*v//digits
    start = m//3+17
    ranks, crop = (2, 1) if direct == 1 else (3, 2)
    stride = v*v << (direct+3)
    panels = [0, 1, 1, digits-1]
    rows = []
    for word in panels:
        seed, step = 7*word+13, 3*word+5
        labels = []
        for rank in range(ranks):
            code = (seed+rank*step) >> crop
            low = code % (1 << direct)
            unit = 1+(code >> direct) % 4
            base = start+word*m+rank*stride+v*v*low
            extra = (unit-17-72*base)*pow(72*v*v << direct, -1, 5) % 5
            label = base+((v*v*extra) << direct)
            assert (17+72*label) % 5 == unit and label < (rank+1)*stride
            labels.append(label)
        rows.append((word, seed, step, labels))
    actual = set()
    for z0 in range(u):
        common, panel = setup(v, r, width, m, start, z0, direct)
        n0, p, q, s, t, xcap, ycap, exceptional = common
        lifts = {}
        for a in range(-r*width//2, r*width//2):
            n = n0+u*a
            for b in range(-r*width//4, r*width//4):
                z = z0+u*b
                value = norm(n, z)
                lifts.setdefault(value % (u*u), []).append((a, b, value))
        for j, (word, seed, step, labels) in enumerate(rows):
            coeff, (ax, ay), (ox, oy) = panel(word)
            target = start+word*m
            if z0 < 2 and j != 2:
                relaxed(coeff, r, direct, crop, ranks, seed, step)
            if exceptional:
                for i, label in enumerate(labels):
                    for x in roots(u*u*(2*p*p+9*q*q),
                                   u*((4*ox+1)*p+(18*oy-2)*q), norm(ox, oy)-label):
                        n, z = ox+u*x*p, oy+u*x*q
                        if -v*width//2 <= n < v*width//2 and -v*width//4 <= z < v*width//4:
                            actual.add((j, i, abs(12*n+3), abs(18*z-2)))
                            STATS["fallback hits"] += 1
            for a, b, value in lifts.get(target % (u*u), ()):
                x, rem = divmod(t*a-s*b-ax, u)
                y, rem2 = divmod(-q*a+p*b-ay, u)
                assert not rem and not rem2 and abs(x) <= xcap and abs(y) <= ycap
                n, z = ox+u*(p*x+s*y), oy+u*(q*x+t*y)
                assert norm(n, z) == value
                modulus = r*r << direct
                residue = spatial(coeff, x, y)
                assert (residue-(value-target)//(u*u)) % modulus == 0
                STATS["lifts"] += 1
                STATS["lost mixed"] += (coeff[4]*x*y) % modulus != 0
                STATS["wrong sign"] += (2*coeff[1]*x) % modulus != 0
                for i, label in enumerate(labels):
                    keep = gate(residue, i, r, direct, crop, seed, step)
                    assert keep == ((value-label) % (v*v << direct) == 0)
                    STATS["aliases"] += keep and value != label
                    if keep and value == label and not exceptional:
                        actual.add((j, i, abs(12*n+3), abs(18*z-2)))
    reference = set()
    for j, (_, _, _, labels) in enumerate(rows):
        for i, level in enumerate(labels):
            label = 17+72*level
            for x in range(3, isqrt(label)+1, 6):
                y = isqrt((label-x*x)//2)
                if y and x*x+2*y*y == label:
                    reference.add((j, i, x, y))
    assert actual == reference
    print("grid", v, r, width, digits, "sites", len(actual))
    STATS["direct hits"] += len(actual)


def marginal():
    for b, crop, direct in ((1, 1, 2), (2, 2, 1)):
        r = 1 << b
        for value, rank, step, rem in product(range(7), range(3), range(5), range(1 << crop)):
            hits = 0
            for theta in range(r*r):
                q = value-theta
                for seed in range(1 << (crop+direct)):
                    delta = (q << crop)-r*r*(seed+rank*step-rem)
                    hits += q % (r*r) == 0 and delta % (r*r << (crop+direct)) == 0
            assert hits == 1
            STATS["marginals"] += 1


def extra_checks():
    v, r, width, m = 128, 2, 8, 1024
    u = v//r
    z0 = pow(9, -1, u//2)
    n = 2*u+3
    label = norm(n, z0)
    word, start = divmod(label % (v*v), m)
    common, panel = setup(v, r, width, m, start, z0, 1)
    _, p, q, _, _, xcap, ycap, exceptional = common
    assert exceptional and not ycap
    _, _, (ox, oy) = panel(word)
    a = u*u*(2*p*p+9*q*q)
    b = u*((4*ox+1)*p+(18*oy-2)*q)
    actual = {x for x in roots(a, b, norm(ox, oy)-label) if abs(x) <= xcap}
    reference = {x for x in range(-xcap, xcap+1) if norm(ox+u*p*x, oy+u*q*x) == label}
    assert actual == reference and (n, z0) in {(ox+u*p*x, oy+u*q*x) for x in actual}
    print("planted exceptional roots", len(actual))

    v, r, width, m = 512, 2, 8, 131072
    u, start = v//r, m//3+17
    for z0 in range(u):
        common, panel = setup(v, r, width, m, start, z0, 1)
        _, p, q, s, t, xcap, ycap, _ = common
        if not 1 <= ycap <= xcap <= 2:
            continue
        coeff, _, (ox, oy) = panel(1)
        limits = (xcap, ycap, xcap*xcap, xcap*ycap, ycap*ycap)
        actual, reference = set(), set()
        for x, y, xx, xy, yy in product(*(range(-n, n+1) for n in limits)):
            value = sum(a*b for a, b in zip(coeff, (1, x, y, xx, xy, yy)))
            for i in range(2):
                STATS["complete rank tuples"] += 1
                if gate(value, i, r, 1, 1, 20, 8) and (x*x, x*y, y*y) == (xx, xy, yy):
                    actual.add((x, y, i))
        for x in range(-xcap, xcap+1):
            for y in range(-ycap, ycap+1):
                value = norm(ox+u*(p*x+s*y), oy+u*(q*x+t*y))
                for i in range(2):
                    low = ((20+8*i)//2) % 2
                    if (value-start-m-v*v*low) % (2*v*v) == 0:
                        reference.add((x, y, i))
        assert actual == reference
        STATS["complete boxes"] += 1
        STATS["dependent gate hits"] += len(actual)
        if STATS["complete boxes"] == 5:
            break
    assert STATS["complete boxes"] == 5 and STATS["dependent gate hits"] > 0


if __name__ == "__main__":
    grid(128, 2, 8, 16, 1)
    grid(512, 4, 16, 16, 2)
    grid(512, 2, 8, 2, 1)
    marginal()
    extra_checks()
    print(STATS)
    for name in ("exception", "ordinary thin", "lost mixed", "wrong sign", "aliases",
                 "wrong offset", "nonlinear error", "low omitted", "direct hits"):
        assert STATS[name], name
    for available in (62327716, 110729060):
        assert 10*((available-136)//10+1)+136 > available
        for b in (8, 32, 64, 128, 512, 960, (available-136)//10):
            p = 10*b+136
            d = max(0, 1919-2*b)
            exponent = 110730941-b
            assert 110730963 <= 2*exponent and p <= available
            print("b U-bits p ring", b, exponent, p, 2*d+2*b+p)
