"""Filter long minus runs by a dyadic lattice and a finite square sieve."""

from collections import Counter
from cmath import exp as cexp
from itertools import product
from math import isqrt, log, pi

from quadratic_line_radius_strip_singular_grid_cmspinjoin import spin


def signed_root(bits, delta=7):
    # Unique residue one modulo four solving the equation one bit further.
    root = 1
    for bit in range(2, bits):
        if (root*root+delta) % (4 << bit):
            root += 1 << bit
    assert (root*root+delta) % (2 << bits) == 0
    return root


def basis(d, q):
    # Start with 2^(D+1), repeatedly multiply by (1+sqrt(-7))/2.
    a, b = 2 << d, 0
    for _ in range(q-1):
        a, b = (a-7*b)//2, (a+b)//2
    x, y = (a-7*b)//2, (a+b)//2
    assert a*y-b*x == 1 << (2*d+q)
    assert a*a+7*b*b == 2*(a*y-b*x)
    return (a, b), (x, y)


def grid(k, stats):
    height = 2*k+3
    pairs = []
    for half in product((-1, 1), repeat=k):
        t, z, b = spin(half, False)
        y = (t+b)//4
        if not y:
            continue
        h = 5*b-2*t
        assert h*h+7*z*z+160*y*y == 7 << height
        length = 2*(y & -y).bit_length()-1
        pairs.append((h, z, length))

    for d in range(2, k):
        eligible = [(h, z, run) for h, z, run in pairs if (z-1) % (1 << d) == 0]
        for s in range(1, 2*k+2, 2):
            q = s+3-d
            if q < 1:
                continue
            rho = signed_root(s+3)
            modulus = 8 << s
            (a, b), (x, y) = basis(d, q)
            det = a*y-b*x
            for u, v in ((a, b), (x, y)):
                assert v % (1 << d) == (u-rho*v) % modulus == 0
            for u, v in ((modulus, 0), (rho << d, 1 << d)):
                assert (u*y-v*x) % det == (a*v-b*u) % det == 0
            for i, j in product(range(-2, 3), repeat=2):
                h, z = rho+i*a+j*x, 1+i*b+j*y
                assert h % 4 == 1 and (h*h+7*z*z) % (2*modulus) == 0
                if i or j:
                    assert (h-rho)**2+7*(z-1)**2 >= 2*det
                stats["affine points"] += 1
            count = 0
            for h, z, length in eligible:
                direct = (h*h+7*z*z) % (2*modulus) == 0
                inside = (h-rho*z) % modulus == 0
                assert inside == direct == (length >= s)
                assert inside == (((h-rho)*y-(z-1)*x) % det == (a*(z-1)-b*(h-rho)) % det == 0)
                count += inside
                stats["wrong orientation"] += inside != ((h+rho*z) % modulus == 0)
                stats["one fewer bit"] += inside != ((h-rho*z) % (modulus//2) == 0)
                stats["one extra bit"] += inside != ((h-signed_root(s+4)*z) % (2*modulus) == 0)
                stats["exact conics"] += 1
            if 2*det > 4*(7 << height):
                assert count <= 1
                stats["one-point caps"] += 1
            stats["lattices"] += 1


def chi(x, prime):
    r = pow(x, (prime-1)//2, prime)
    return -1 if r == prime-1 else r


def fourier(p):
    residues = range(p)
    phase = [cexp(2j*pi*x/p) for x in residues]
    g = sum(chi(x, p)*phase[x] for x in residues)
    a = (7 << 13) % p
    values = [[chi(160*(a-u*u-7*v*v), p) for v in residues] for u in residues]
    rows = [[sum(phase[b*v % p]*row[v] for v in residues) for b in residues] for row in values]
    maximum = 0.
    for i, j in product(residues, repeat=2):
        actual = sum(phase[i*u % p]*rows[u][j] for u in residues)
        h = (i*i+j*j*pow(7, -1, p))*pow(4, -1, p) % p
        salie = g*chi(a, p)*sum(phase[x] for x in residues if (x*x-4*a*h) % p == 0)
        predicted = chi(160*7, p)*g*salie
        assert abs(actual-predicted) < 1e-9 and abs(actual) < 2*p+1e-9
        maximum = max(maximum, abs(actual))
    return maximum


def tent_sieve():
    primes = (11, 13, 17, 19, 23)
    side = 18
    for k, d, s in ((4, 2, 3), (6, 3, 5), (8, 4, 7)):
        (a, b), (x, y) = basis(d, s+3-d)
        modulus = 8 << s
        h0 = signed_root(s+3)
        if h0*2 > modulus:
            h0 -= modulus
        pairs = Counter()
        squares = 0
        for i, j in product(range(1-side, side), repeat=2):
            h, z = h0+i*a+j*x, 1+i*b+j*y
            value = 160*((7 << (2*k+3))-h*h-7*z*z)
            weight = (side-abs(i))*(side-abs(j))
            symbols = [chi(value, p) for p in primes]
            if 2*max(abs(i), abs(j)) <= side and value > 0 and isqrt(value)**2 == value:
                squares += 1
                assert sum(symbols)*2 >= len(primes)
            for l, p in enumerate(primes):
                for m, t in enumerate(primes):
                    pairs[p, t] += weight*symbols[l]*symbols[m]
        assert squares*side**2*len(primes)**2 <= 16*sum(pairs.values())
        for (p, t), value in pairs.items():
            assert abs(value) <= (side**4 if p == t else 4*p*t*side**2)
        print("Tent height, exact squares, weighted sum", k, squares, sum(pairs.values()))


def reduced_basis(delta, d, s, rho):
    def dot(left, right):
        return left[0]*right[0]+delta*left[1]*right[1]

    first = (8 << s, 0)
    second = (rho << d, 1 << d)
    while True:
        if dot(first, first) > dot(second, second):
            first, second = second, first
        norm = dot(first, first)
        mixed = dot(first, second)
        if 2*abs(mixed) <= norm:
            break
        nearest = (2*mixed+norm)//(2*norm)
        second = (second[0]-nearest*first[0], second[1]-nearest*first[1])
    det = abs(first[0]*second[1]-first[1]*second[0])
    assert det == 8 << (s+d)
    assert norm >= 2*det and 3*norm*dot(second, second) <= 4*delta*det*det
    for x, y in (first, second):
        assert y % (1 << d) == (x-rho*y) % (8 << s) == 0
    return first, second


def repeated_blocks(lengths):
    stats = Counter()
    for length in lengths:
        for half in product((-1, 1), repeat=length//2):
            block = half+(-1,)+half[::-1]
            t0, a0, b0 = spin(half, True)
            delta = (4 << length)-t0*t0
            assert delta % 8 == 7 and a0*a0+5*b0*b0 == 2*delta
            for copies in (1, 3, 5):
                s = length*copies
                inner = (block*copies)[:s//2]
                trace, a1, b1 = spin(inner, True)
                scale = a1//a0
                assert (a1, b1) == (scale*a0, scale*b0) and scale % 4 == 1
                assert trace*trace+delta*scale*scale == 4 << s
                rho = signed_root(s+3, delta)
                for d in {2, s//2+2, s+2}:
                    reduced_basis(delta, d, s, rho)
                    stats["reduced bases"] += 1
                for p in (2, 4, 6, 8):
                    height = p+s+2
                    for outer in product((-1, 1), repeat=p//2):
                        t, a, b = spin(outer, False)
                        dot = (a*a0+5*b*b0)//2
                        cross = (a*b0-b*a0)//8
                        assert 8*cross == a*b0-b*a0
                        assert dot*dot+80*cross*cross == delta*((4 << p)-t*t)
                        z = spin(outer[::-1]+inner, True)[0]
                        assert t*trace-scale*dot == (-2 if s == 1 else 2)*z
                        h = (delta*scale*t+trace*dot)//2
                        assert h % 2
                        if h % 4 == 3:
                            h = -h
                        gap = (delta << height)-h*h-delta*z*z
                        assert gap == (80*cross*cross) << s
                        assert (h-rho*z) % (8 << s) == 0
                        left = outer+outer[::-1]
                        assert (cross == 0) == (left+block == block+left)
                        stats["zero crosses"] += cross == 0
                        stats["wrong center sign"] += t*trace-scale*dot != 2*z
                        stats["unscaled failures"] += gap != 80*cross*cross
                        stats["folds"] += 1
    print("Block lengths", lengths, dict(stats))


def block_budget(k, width):
    d = k-width-1
    height = 2*k+3
    bounds = []
    # Each inequality is affine within a residue, using s < threshold+2*length.
    for residue in (1, 3, 5, 7):
        for length in (residue, width-8+residue):
            threshold = k-width//2+(7*length+3)//4+501
            assert threshold+2*length <= height-4 and threshold+3 > d
            e = 3*width//4-3*length//8-244
            b = width//2-(length+3)//4-160
            assert height+length-d-threshold <= 2*(e-2)
            assert e+1 < 2*b and b >= 295008 and 3*(b+1)*log(2) < 3*(1 << 20)
            assert length+2 < 5*b and height+length+10 < 1141*b
            diagonal = 4+2*e-(b-22)-(width-75)+length//2
            off = 8+2*b-(width-75)+length//2
            bounds.append((diagonal, off))
    diagonal, off = map(max, zip(*bounds))
    assert (diagonal, off) == (-225, -238)
    assert 5*width//2 < 1 << 23 and 5*width//2*(2.**diagonal+2.**off) < 2.**-201
    print("Width and worst exponents including all center patterns", width, diagonal, off)


def production():
    k = 166490646
    height = 2*k+3
    for width in (1180672, 2753536):
        d = k-width-1
        s = k-width//2+501
        q = s+3-d
        b = width//2-160
        ell = 3*width//4-247
        assert q >= 1 and s % 2 and 2*(ell-1) == height-d-s+1
        assert ell+1 < 2*b and 3*(b+1)*log(2) < 1 << 22
        assert (height+10)//b <= 564 and b-22 > 11
        assert (height-4)-s >= 0 and d+k+width+5+4 == height+5
        diagonal = 4+2*ell-(b-22)-(width-75)
        off = 8+2*b-(width-75)
        assert (diagonal, off) == (-233, -237)
        assert 5*(2.**diagonal+2.**off) < 2.**-230
        print("Width, cutoff, q, prime bits exponent, tent exponent, errors",
              width, s, q, b, ell, diagonal, off)
        block_budget(k, width)


if __name__ == "__main__":
    for heights in ((4, 6, 8), (10, 12)):
        stats = Counter()
        for height in heights:
            grid(height, stats)
        print("K", heights, dict(stats))
    for p in (3, 11, 13, 17, 19):
        print("Prime and maximum twist", p, round(fourier(p), 9))
    assert sum(chi(u*u, 11) for u, v in product(range(11), repeat=2)) > 2*11
    tent_sieve()
    repeated_blocks((1, 3, 5))
    repeated_blocks((7, 9))
    production()
