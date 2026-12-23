"""Tangent identities, exact signed addresses and a rank-independent row decoder."""

from collections import Counter
from math import comb, gcd, isqrt, prod
from random import Random

from flint import fmpz, fmpz_mat

from prime_norm_half_lottery_runs import inner, perpendiculars
from prime_norm_window_bilateral import (
    BOOST, D, DIGIT_LOSS, GROUPS, LN2, LOSS, PAIR, R, SMALL, WHEEL,
)
from prime_norm_window_gaussian_lifts import roots
from prime_norm_window_joint import direct, even_root, labels, tag, value
from prime_norm_window_slope import centered


def norm(u, c):
    return u*u+8*c*c


def tangent():
    stats = Counter()
    for m in (16, 32):
        length = m*m
        for target in range(24):
            label = 72*target+17
            root = next(a for a in range(1, 4*length, 4) if (a*a-label) % (8*length) == 0)
            for x in range(-3, 4):
                for v in range(-2, 3):
                    u, c = -3*(4*x+1), 9*v-1
                    a, b = (root+u)//2, (root-u)//4
                    error = value(2*x, v)-target
                    assert abs(error) < length//4
                    address = c*pow(a, -1, m) % m
                    walk = {(b % length, -c % length)}
                    wrong = {(b % length, -c % m)}
                    for i in range(m.bit_length()-1):
                        step = 1 << i
                        for states, period in ((walk, length), (wrong, m)):
                            states.update({((g+2*step*h+step*step*a) % length,
                                            (h+step*a) % period) for g, h in states})
                    expected = set()
                    total = 0
                    for z in range(m):
                        g = (a*z*z-2*c*z+b) % length
                        h = a*z-c
                        assert (a*g-h*h+9*error) % length == 0
                        expected.add((g, h % length))
                        total += g == 0
                        signed = 0
                        for ell in range(m):
                            lift = (g+2*h*m*ell) % length
                            signed += (lift == 0)-(lift == length//2)
                        assert signed == m*(error == 0 and z == address)
                        stats["packets"] += 1
                    assert walk == expected
                    assert sum(g == 0 and h % m == 0 for g, h in walk) == (error == 0)
                    stats["early fold"] += ((0, 0) in wrong) != (error == 0)
                    stats["no derivative"] += total != (error == 0)
                    stats["sites"] += error == 0
                    stats["cases"] += 1
    assert stats["no derivative"] and stats["early fold"]
    print("tangent", dict(stats))


def signed_shears():
    stats = Counter()
    for b, n in ((4, 3), (2, 4)):
        for base in (0, 1, 4, 13, 24):
            m = 16
            length = m*m
            targets = labels(base, 3, b, n)
            maximum = max(targets.values())
            bound_x = (isqrt(8*maximum+1)+1)//4
            bound_v = (isqrt(9*maximum+1)+1)//9
            assert value(-2*bound_x-2, 0) > maximum and value(0, bound_v+1) > maximum
            polynomial = Counter()
            for j, target in targets.items():
                label = 72*target+17
                root = next(a for a in range(1, 4*length, 4) if (a*a-label) % (8*length) == 0)
                weight = tag([(0, 0, j)], b, 1) << 1 | 1
                for x in range(-bound_x, bound_x+1):
                    u = -3*(4*x+1)
                    a, intercept = (root+u)//2, (root-u)//4
                    for v in range(-bound_v, bound_v+1):
                        assert abs(value(2*x, v)-target) < length
                        polynomial[intercept % length, (1-9*v) % length, a % length] ^= weight
            for k in range(m.bit_length()-1):
                step = 1 << k
                for (g, h, a), weight in list(polynomial.items()):
                    dest = ((g+2*step*h+step*step*a) % length, (h+step*a) % length, a)
                    polynomial[dest] ^= weight
                stats["stages"] += 1
            answer = 0
            for (g, h, _), weight in polynomial.items():
                if g == 0 and h % m == 0:
                    answer ^= weight
            expected = direct(targets)
            assert answer == (tag(expected, b, 1) << 1 | (len(expected) % 2))
            stats["blocks"] += 1
            stats["sites"] += len(expected)
            stats["nonzero"] += bool(answer)
    print("signed shear", dict(stats))


def line_interval(origin, step, radius):
    """Closed integer interval inside the Euclidean ball, including a tangent."""
    a = inner(step, step)
    b = inner(origin, step)
    disc = b*b+a*(radius**2-inner(origin, origin))
    if disc < 0:
        return range(0)
    root = isqrt(disc)
    return range(-((b+root)//a), (root-b)//a+1)


def line_solutions(origin, step, radius, h, p, b, central, low, ranks, stats):
    """Check the short final quadratic after removing the common h²."""
    bounds = line_interval(origin, step, radius)
    if not bounds:
        return

    def coordinates(n):
        u, v, j = (x+n*y for x, y in zip(origin, step))
        assert v % 3 == 0 and j % (6*p) == 0
        return low[0]+h*u, low[1]+h*(v//3), j//(6*p)

    def difference(n):
        u, c, j = coordinates(n)
        return norm(u, c)-central+12*h*p*j*(1+2*h*(p//b)+h*p*j)

    first = bounds.start
    count = bounds.stop-first
    stats["lines"] += 1
    stats["multiple"] += count > 1
    if count == 1:
        choices = [first]
    else:
        # The residual divided by h is affine modulo h.
        constant = difference(first)//h
        linear = difference(first+1)//h-constant
        factor = gcd(linear, h)
        if constant % factor:
            return
        stride = h//factor
        start = (-constant//factor)*pow(linear//factor, -1, stride) % stride
        if start >= count:
            return
        length = (count-1-start)//stride+1
        first += start
        if length == 1:
            choices = [first]
        else:
            errors = [difference(first+stride*i) for i in range(3)]
            assert all(e % (h*h) == 0 for e in errors)
            c0, c1, c2 = (e//(h*h) for e in errors)
            quad = (c2-2*c1+c0)//2
            assert quad > 0
            slope = c1-c0-quad
            stats["quadratics"] += 1
            stats["max bits"] = max(stats["max bits"], *(abs(k).bit_length() for k in (quad, slope, c0)))
            choices = [first+stride*i for i in roots(quad, slope, c0, length)]
    for n in choices:
        u, c, j = coordinates(n)
        if j in ranks and difference(n) == 0:
            assert u % 12 == 9 and c % 9 == 8
            yield (-(u+3)//6, (c+1)//9, j)


def decode(z, h, scale, p, b, central, ranks, stats):
    """Decode a single shortened address. No iteration over the ranks."""
    m = 128*scale
    address_mod = h*m
    precision = 512*m*m
    assert h % (2*precision) == 0 and 7*3*b <= p and p % 21 == 0
    radius = 1536*scale
    root = 1+(central-1)//2
    coeff = root*pow(1+2*z*z, -1, address_mod) % address_mod
    first = coeff*(1-2*z*z) % address_mod
    second = coeff*z % address_mod
    u0, c0 = centered(first, h), centered(second, h)
    assert (central-norm(u0, c0)) % (2*h) == 0
    rhs = (central-norm(u0, c0))//(2*h)
    v_high = (second-c0)//h
    unit = pow(u0, -1, precision)

    def lift(k, j):
        v = (v_high-6*p*c0*j) % m
        v += m*((-1-c0-h*v)*pow(h*m, -1, 9) % 9+9*k)
        u = (rhs-8*c0*v-6*p*j)*unit % precision
        u += precision*((-u0-h*u)*pow(h*precision, -1, 3) % 3)
        assert (u+6*p*u0*j-(first-u0)//h) % m == 0
        return (u, 3*v, 6*p*j)

    start = lift(0, 0)
    rows = [[3*precision, 0, 0]]
    for point in (lift(1, 0), lift(0, 1)):
        rows.append([a-b0 for a, b0 in zip(point, start)])
    reduced = fmpz_mat(rows).lll()
    assert abs(int(reduced.det())) == 486*m*precision*p
    basis = [tuple(map(int, row)) for row in reduced.tolist()]
    # FLINT allows a small tolerance around 1/2. Use exact size reduction here.
    first_norm = inner(basis[0], basis[0])
    quotient = (2*inner(basis[1], basis[0])+first_norm)//(2*first_norm)
    basis[1] = tuple(y-quotient*x for x, y in zip(basis[0], basis[1]))
    stats["exact reductions"] += quotient != 0
    gram = perpendiculars(basis)
    assert 2*abs(inner(basis[1], basis[0])) <= first_norm
    assert gram[1][1] > radius**2 and gram[2][1] > 4*radius**2

    def translate(point, index, offset=0):
        normal, size = gram[index]
        coefficient = round(inner(point, normal)/size)+offset
        return tuple(x-coefficient*y for x, y in zip(point, basis[index]))

    plane = translate(start, 2)
    found = set()
    visited = 0
    for delta in (-1, 0, 1):
        origin = translate(plane, 1, delta)
        if not line_interval(origin, basis[0], radius):
            continue
        visited += 1
        found.update(line_solutions(origin, basis[0], radius, h, p, b, central,
                                    (u0, c0), ranks, stats))
    assert visited <= 2 and len(found) <= 1
    stats["queries"] += 1
    stats["hits"] += len(found)
    return found


def direct_query(z, width, targets):
    """Independent exhaustive ranks via the centered rational chart."""
    found = set()
    inv = pow(1+2*z*z, -1, width)
    for j, target in targets.items():
        root = 1+(72*target+16)//2
        x = centered((-(root+3)//4+root*z*z*inv)*pow(3, -1, width), width)
        v = centered((1+root*z*inv)*pow(9, -1, width), width)
        if value(2*x, v) == target:
            found.add((2*x, v, j))
    return found


def planted():
    rng = Random(256)
    stats = Counter()
    for b, n in ((4, 31), (2, 32)):
        p, h = 21*b, 1 << 100
        scale = 1 << (10-(b == 2))
        width = 128*scale*h
        ranks = range(-(n//2), (n+1)//2)
        for j in ranks:
            v = rng.randrange(-h, h)
            x = (-2*pow(9, -1, h)-9*v*v+2*v) % h
            # Invert x(2x+1) by precision doubling, then move to a higher band.
            x = even_root(x, h)//2+4*scale*h
            target = value(2*x, v)
            central = 72*target+17+12*h*p*j*(1+2*h*(p//b)+h*p*j)
            targets = {k: (central-17-12*h*p*k*(1+2*h*(p//b)+h*p*k))//72 for k in ranks}
            assert min(targets.values()) > 0 and max(targets.values())*72+17 < 2**19*(scale*h)**2
            root = 1+(72*target+16)//2
            address = (9*v-1)*pow((root-3*(4*x+1))//2, -1, width) % width
            for z in (address, address ^ 1, (address+width//2) % width, rng.randrange(width)):
                result = decode(z, h, scale, p, b, central, ranks, stats)
                assert result == direct_query(z, width, targets)
                stats["rank checks"] += n
                if z == address:
                    assert (2*x, v, j) in result

    # At z=0 the tangent direction spans many clipped ranks. Force the quadratic.
    for b in (2, 4):
        for shift in range(96, 121, 3):
            h, p, scale = 1 << shift, 21*b, 1 << 8
            width = 128*scale*h
            c = width if width % 9 == 8 else -width
            u = 1+4*h*(-pow(4*h, -1, 3) % 3)
            central = norm(u, c)
            ranks = range(-15, 16)
            assert decode(0, h, scale, p, b, central, ranks, stats) == {(-(u+3)//6, (c+1)//9, 0)}
    assert stats["quadratics"]
    print("decoder", dict(stats))


def full_width_ranks():
    """Keep the actual wheel and rank ranges, shrinking the main exponent."""
    stats = Counter()
    rng = Random(2561)
    r = 5526  # Match the production exponent modulo six for N = 17 mod 72.
    h, size = 1 << (r-1428), 1 << r
    spacing = size >> 175
    q = 3*WHEEL*h
    for b, n in ((4, 65535), (2, 65528)):
        scale = 1 << (1428-(b == 2))
        width = 128*scale*h
        p = 3*b*WHEEL
        ranks = range(-(n//2), (n+1)//2)
        last = q*(b*ranks[-1]+1)
        for j in (ranks[0], -1, 0, ranks[-1]):
            k = q*(b*j+1)
            minimum = size**2+3*spacing+1+12*(last*(last+1)-k*(k+1))
            assert minimum % 72 == 17
            for _ in range(256):
                v = rng.randrange(-size//256, size//256)
                x0 = even_root((minimum-17)//72-9*v*v+2*v, spacing//4)//2
                x = (isqrt(minimum+size**2//4-8*(9*v-1)**2)-3)//12
                x -= (x-x0) % (spacing//4)
                label = norm(-3*(4*x+1), 9*v-1)
                if gcd(label, WHEEL) == 1:
                    break
            else:
                raise AssertionError("no passing toy start")
            start, rem = divmod(label-minimum, 18*spacing)
            assert rem == 0 and 0 <= start < WHEEL << (r+172-1417-2)
            address = (9*v-1)*pow((1+(label-1)//2-3*(4*x+1))//2, -1, width) % width
            central = label+12*h*p*j*(1+2*q+h*p*j)
            assert decode(address, h, scale, p, b, central, ranks, stats) == {(2*x, v, j)}
    print("reduced exponent, real wheel and ranks", dict(stats))


def primitive():
    limit = 8192
    counts = Counter()
    for x in range(-isqrt(limit), isqrt(limit)+1):
        for v in range(-isqrt(limit//9)-1, isqrt(limit//9)+2):
            target = value(2*x, v)
            if target < limit and gcd(4*x+1, 9*v-1) == 1:
                counts[target] += 1
    stats = Counter()
    for target in range(limit):
        label = 72*target+17
        factors = fmpz(label).factor()
        expected = 0 if any(int(p) % 8 not in (1, 3) for p, _ in factors) else 2**(len(factors)-1)
        assert counts[target] == expected
        stats["prime"] += bool(fmpz(label).is_prime())
        stats["higher power"] += (counts[target] == 1 and len(factors) == 1 and factors[0][1] > 1)
        if (label-1) % 128 == 0:
            assert (counts[target] % 2 == 1) == bool(fmpz(label).is_prime())
            stats["restricted"] += 1
    print("primitive", limit, dict(stats))


def site_bounds():
    # Count the two possible lines or isolated origin of the zero-norm conic.
    coefficients = [D(1)]+[D(0)]*16
    for prime in SMALL:
        values = Counter(x*x % prime for x in range(prime))
        count = sum(values[-8*y*y % prime] for y in range(prime))
        assert count == (2*prime-1 if prime % 8 in (1, 3) else 1)
        for k in range(16, 0, -1):
            coefficients[k] -= coefficients[k-1]*count/prime**2
    error = D(2)**-155*sum(comb(len(SMALL), k)*2**k for k in range(17))
    assert error < D(2)**-60
    pi = D("3.141592653589793238462643383279")
    low = pi*BOOST*sum(coefficients[:16])/D(18).sqrt()-error
    high = (pi+D("1e-30"))*BOOST*sum(coefficients)/D(18).sqrt()+error
    assert 0 < high-low < low*D("1e-6")
    print("sites per slot, lower, upper, geometric error", float(low), float(high), float(error))
    for slots, seconds in ((16776960, 18997023), (16775168, 2276072)):
        cap = int(high*slots/D(".0004"))+1
        print("mean bounds, cap, us each", int(low*slots), int(high*slots)+1,
              cap, round(seconds*1e6/cap, 3))


def physical():
    possible = {n for n in range(-8, 9) if n % 16 in {0, 1, 4, 9} and (8*n) % 3 in {0, 1}}
    assert possible == {-7, 0}
    assert all((x*x+8*y*y) % 7 for x in range(7) for y in range(7) if x or y)
    for b, n, height in ((4, 65535, 19), (2, 65528, 17)):
        scale = 1 << (1428-(b == 2))
        p = 3*WHEEL*b
        m = 128*scale
        radius = 1536*scale
        precision = 512*m*m
        assert 486*m*precision*p > 32*radius**3
        assert 4*radius**2 == 8*72*m*m
        assert 3*(R-1428+3) > 2*R+height
        for j in range(-(n//2), (n+1)//2):
            assert abs(6*p*j) <= 1152*scale
            assert (6*p*j) % 3 == 0 and (6*p*j) % 7 == 0
        assert 9*2**19//8+1152**2 < 1535**2
        rate = 3*(1-D(2)**-80)/((2*R+height)*LN2)
        mean = n*BOOST*rate
        z = mean-PAIR*mean*mean
        floors = []
        for groups in ((127, *GROUPS[1:]), GROUPS):
            score = 1-prod((1+(1-2*z)**size)/2 for size in groups)
            floors.append(score-LOSS-DIGIT_LOSS-D(2)**-78)
        assert floors[0] < D(".5") < floors[1]
        print("positions, address bits, primitive 255, 256", n, R+7-(b == 2), *map(float, floors))


if __name__ == "__main__":
    physical()
    site_bounds()
    tangent()
    signed_shears()
    primitive()
    planted()
    full_width_ranks()
