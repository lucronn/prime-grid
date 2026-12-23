"""Test central divisor lifts and endpoint aliases on the single progression."""

from math import gcd, isqrt, prod

from gfn_theta_line import FIRST, STEP
from structure import primes_through, progression_primes


LAST = 2748124
TOP = FIRST + LAST*STEP
L = 1 << 22


def residue_filters():
    moduli = (3, 25, 17, 257, 65537)
    squares = {p: {i*i % p for i in range(p)} for p in moduli}
    for p in moduli:
        assert pow(2, 40*L, p) == 1
    for j in range(1, 10):
        v = 4**j
        possible = [1] if j == 1 else list(range(1, v, 8))
        sizes = [len(possible)]
        for p in moduli:
            values = (1,) if p == 3 else (0,) if p == 25 else (0, 1)
            possible = [m for m in possible if any(
                (m*(m+4*v)-4*v*v*r) % p in squares[p] for r in values)]
            if j == 3 and p == 25:
                assert possible == [25]
            sizes.append(len(possible))
        print("Depth and counts", j, *sizes)
        assert bool(possible) == (j >= 5)
        if j == 5:
            assert possible == [25, 337, 577, 697, 817, 937]


def inverse(a, t, j):
    w, v = a >> j, 4**j
    b = 1+w*t
    # Tiny fixtures may have W not divisible by V. Recover the general lift.
    m = t*t*pow(b, -1, v) % v or v
    h = a*a
    partner = 1-w*t+(h//v)*m
    r = (m*b-t*t)//v
    assert (2*(1 << j)*t-a*m)**2 == m*(h*m+4*v)-4*v*v*r
    assert partner*b == h*r+1
    return b, partner, r, m


def tiny_panels():
    tests = hits = 0
    # Retain exact depth zero, and depths one through four.
    for power, shift, ds in ((2, 10, (5, 25, 55, 127)), (4, 5, (5, 7, 11)),
                             (8, 5, (1, 5))):
        a = 1 << (power*shift//2)
        h = a*a
        assert h % 25 == 1
        for d in ds:
            y = d**power
            x = a*d**(power//2)
            n = h*y+1
            for j in range(5):
                w = a >> j
                start = (y-1)//w+1
                if j and not start % 2:
                    start += 1
                for t in range(start, (x-1)//w+1, 2 if j else 1):
                    b, partner, r, _ = inverse(a, t, j)
                    assert b > y and b <= x
                    # Outside the positive representative range, retain the wrap.
                    correction = (partner-1)//h
                    canonical = partner-h*correction
                    assert pow(b, -1, h) == canonical
                    match = r-correction*b == y and canonical > b
                    assert match == (n % b == 0)
                    if not j and not d % 5:
                        assert not match
                    if power == 2 and d == 127 and j == 0 and t == 16:
                        assert match
                    tests += 1
                    hits += match
    assert hits >= 2
    print("Small central pairs, exact hits", tests, hits)


def root2(z, bits):
    assert z % 8 == 1 and bits >= 3
    x, n = 1, 3
    while n < bits:
        n = min(bits, 2*n-2)
        modulus = 1 << n
        x = (x-((x*x-z)//2)*pow(x, -1, modulus)) % modulus
    assert (x*x-z) % (1 << bits) == 0
    return x


def physical():
    # All required magnitudes follow from these short integer bounds.
    assert (1 << 39) < FIRST and (FIRST+STEP*5509999)**4 < 1 << 157
    assert 7*L+6+3*L+4*L+1264*37 < 15*L
    assert 150*(1 << 33) > TOP
    n = (1-pow(TOP-11*STEP, L, 1 << 47)) % (1 << 47)
    assert n == 4469921 << 24
    assert (root2(n >> 24, 23) << 12)**2 % (1 << 47) == n
    root = root2(-39, 30)
    gap = min(2*root % (1 << 29), -2*root % (1 << 29))
    assert gap == 158791882 > 1 << 27
    assert (347831397**2+39) % (1 << 30) == 0
    print("Physical low odd part and gap", n >> 24, gap)


def add_congruence(x, modulus, y, q):
    return x + modulus*((y-x)*pow(modulus, -1, q) % q), modulus*q


def scaled(e):
    power = 1 << e
    a = 1 << (20*power)
    w, h = a//8, a*a
    top = TOP**power
    delta = top >> (4*power)
    t = root2(25-64*top, 7*power+6)
    period = 1 << (7*power+6)
    z, mod = 1, 5
    while mod < 5**(power-2):
        mod = min(mod*mod, 5**(power-2))
        z = (z-(z*z-5*w*z-1)*pow(2*z-5*w, -1, mod)) % mod
    t, period = add_congruence(t, period, 5*z, 5**power)
    primes = primes_through(257)[1:]+progression_primes(2*power, (1 << 16)-1)
    for p in primes:
        if p == 5:
            continue
        y = next(y for y in range(3) if (1+w*y)*(1+25*(h//64)-w*y) % p)
        t, period = add_congruence(t, period, y, p)
    # First crossing of the lower threshold, followed by a CRT step.
    lower = top-3*delta//4
    edge = (25*w-isqrt((25*w)**2+100-256*lower)+1)//2
    t += ((edge-t+period-1)//period)*period
    b, partner, r, m = inverse(a, t, 3)
    assert m == 25 and top < b < partner < h
    assert b < a*isqrt(top) and (TOP-STEP)**power < r < top
    assert top-delta < r < top-delta//2
    assert (r-top) % ((1 << (7*power))*5**power) == 0
    assert r % 3 == 1 and gcd(prod(primes), b*partner) == 1
    assert pow(b, -1, h) == partner
    assert (b*partner-1) % h == 0
    gap = min(2*t % (1 << (e+7)), -2*t % (1 << (e+7)))
    if e == 8:
        aliases = hits = 0
        for j in range(gap):
            other = b+j*w
            # One Newton step from 1, after the first linear correction.
            # (1+W*t)^(-1) = 1-W*t+(W*t)^2 mod H since H divides W^3.
            mate = (2-other+(h//64)*((t+j)**2 % 64)) % h
            if j in (0, 1, gap-1):
                assert mate == pow(other, -1, h)
            value = (other*mate-1)//h
            if value % 3 != 1 or value % 25 or (value-1) % (4*power):
                continue
            aliases += 1
            hits += value == top
            assert j == 0
        assert aliases == 1 and not hits
    print("Scaled exponent, period bits, gap", power, period.bit_length(), gap)


if __name__ == "__main__":
    residue_filters()
    tiny_panels()
    physical()
    for exponent in (8, 9, 10):
        scaled(exponent)
