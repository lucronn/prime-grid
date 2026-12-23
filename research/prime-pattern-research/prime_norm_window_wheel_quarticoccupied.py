"""Construct distinct coprime pair positions in the finite signed sections."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from math import comb, factorial, gcd, isqrt, prod

from prime_norm_window_wheel_quarticgaussian import rows, value
from prime_norm_window_wheel_quarticthreeforms import HIGH, LOW, prime_list


POSITIVE = [(v, s) for v, s in rows() if v > 0]


def parabola():
    raw = hits = 0
    for a in (8, 9, 10):
        x = 1 << a
        for v, s in POSITIVE:
            t = (-1)**a*s
            b = 1+v*x*x+t*x**3
            start = isqrt(v*x*x)//4+1
            stop = isqrt((v+1)*x*x)//4
            for w in range(start, stop+1):
                y = 4*w
                first = abs(1+(v*x*x-y*y)//2)
                z = first**2+y**2
                n, rem = divmod(z-b, 4*x**3)
                raw += 1
                valuation = (y & -y).bit_length()-1
                valid = t == 1 and 4*valuation == 3*a+2
                assert (not rem) == valid
                if valid:
                    u = y >> valuation
                    scale = 1 << ((a-2)//4)
                    assert 4*n == (u*u-v*scale**2)**2-1 and 0 <= n < x//4
                    hits += 1
    assert (raw, hits) == (8574, 16)
    print("Parabola, raw and occupied", raw, hits)


def nearest(v, e, ell):
    numerator = v << (2+4*ell-2*e)
    floor = isqrt(isqrt(numerator//3))
    before = max(n for n in range(floor-4, floor+1) if gcd(n, 6) == 1)
    after = min(n for n in range(floor+1, floor+6) if gcd(n, 6) == 1)
    middle = (before+after)//2
    return before if numerator <= 3*middle**4 else after


def cube_root(rhs, bits):
    x = 1
    precision = 1
    while precision < bits:
        precision = min(2*precision, bits)
        modulus = 1 << precision
        x = (x-(x**3-rhs)*pow(3*x*x, -1, modulus)) % modulus
    assert (x**3-rhs) % (1 << bits) == 0
    return x


@dataclass(frozen=True)
class Curve:
    a: int
    v: int
    t: int
    base: int
    step: int
    start: int
    period: int

    @property
    def constant(self):
        return 1+(self.v << (2*self.a-1))-3*self.base**4//8

    @property
    def slope(self):
        return 1-3*self.base**2//4

    @property
    def resultant(self):
        return 16*self.constant*self.slope**2-8*self.base**6

    def point(self, h):
        u = self.base+self.step*h
        return self.constant-u*u//2, self.slope*u+self.base**3

    def position(self, h):
        first, second = self.point(h)
        height = 1 << self.a
        offset = 1+self.v*height**2+self.t*height**3
        return divmod(first**2+second**2-offset, 4*height**3)


def make_curve(a, v, t, refined=False):
    e = a % 2
    if refined:
        ell = (10, 11, 8, 9, 9, 10)[a % 6]
    else:
        ell, = [l for l in range(10, 13) if (a-5*l+e-4) % 3 == 0]
    assert (a-5*ell+e-4) % 3 == 0
    k = (a-5*ell+e-4)//3
    w = 4+6*ell-3*e
    b = nearest(v, e, ell)
    b2 = Fraction(b*b << e, 1 << (2*ell))
    adjustment = (v-3*b2**2/4)/2
    assert 1 < b2 < Fraction(17, 4)**2
    assert abs(adjustment) < Fraction(90 if refined else 52, 100)
    assert 9*b2**2/8-2*adjustment > 1
    modulus = 1 << (w+2)
    rhs = (t*(1 << w)-7*b**6+(v*b*b << (3+4*ell-2*e)))*pow(b, -1, modulus)
    h = cube_root(rhs, w+2)
    assert h == pow(rhs, pow(3, -1, 1 << w), modulus)
    base = b << ((a+e)//2-ell)
    step = 1 << ((a+e)//2+k)
    desired = base if v % 3 == 1 else 0
    h += modulus*((desired-base-step*h)*pow(step*modulus, -1, 3) % 3)
    power = (a-e)//2-k-5 if refined else a//6-10
    return Curve(a, v, t, base, step, h, 3*modulus), adjustment, power


def local(curve, primes, stats):
    for p in primes:
        if p == 3:
            first, second = curve.point(curve.start)
            assert (first*first+second*second) % 3 == 2
            continue
        base = curve.base % p
        step = curve.step % p
        c = curve.constant % p
        slope = curve.slope % p
        inv2 = (p+1)//2
        zeros = common = 0
        for h in range(p):
            u = (base+step*h) % p
            first = (c-inv2*u*u) % p
            second = (slope*u+base**3) % p
            zeros += (first*first+second*second) % p == 0
            common += first == second == 0
        assert zeros <= (4 if p % 4 == 1 else 1)
        assert common == (curve.resultant % p == 0)
        stats["local primes"] += 1
        stats["residues"] += p
        stats["common roots"] += common
        stats["four roots"] += zeros == 4


def points(heights, wheel, small=None, refined=False):
    stats = Counter()
    max_adjustment = Fraction()
    for a in heights:
        for v, s in POSITIVE:
            t = (-1)**a*s
            curve, adjustment, power = make_curve(a, v, t, refined)
            upper = 1 << power
            if refined:
                assert upper//(curve.period//3) >= 1 << (a//6-55)
            max_adjustment = max(max_adjustment, abs(adjustment))
            assert curve.resultant % 32 == 16 and abs(curve.resultant) < 1 << (4*a+18)
            count = (upper-curve.start)//curve.period+1
            assert count >= 1
            previous = -1
            for i in sorted({0, min(1, count-1), count//2, count-1}):
                h = curve.start+curve.period*i
                assert 0 < h <= upper and h % 2 == 1
                first, second = curve.point(h)
                assert first % 2 == 1 and second % 4 == 0 and second != 0
                if refined:
                    assert 1000*abs(first) < 901 << (2*a)
                    assert 1000*abs(second) < 424 << (2*a)
                    assert 1000*(first**2+second**2) < 992 << (4*a)
                else:
                    assert 100*abs(first) < 53 << (2*a) and abs(second) < 1 << (2*a-20)
                assert (first*first+second*second) % 3 == 2
                n, rem = curve.position(h)
                assert not rem and previous < n < 1 << (a-2)
                previous = n
                stats["points"] += 1
                stats["coprime"] += gcd(first, second) == 1
                if v in (1, 3, 5, 239) and small:
                    stats["wheel tested"] += 1
                    stats["wheel and coprime"] += (gcd(first, second) == 1 and
                                                    gcd(first**2+second**2, wheel) == 1)
            assert curve.position(curve.start+2)[1] != 0
            assert curve.position(curve.start+curve.period//6)[1] == 1 << (3*a+1)
            stats["curves"] += 1
            if small:
                local(curve, small, stats)
    print("Heights, max absolute A, checks", list(heights), float(max_adjustment), dict(stats))


def deep_sieve(mass, density):
    # The first omitted term bounds the Bonferroni loss. Check rationally.
    for depth in (19, 24, 61, 50000):
        lower = Fraction(prod(range(10, 18)), prod(range(depth-8, depth)))
        if depth <= 61:
            assert lower == prod(Fraction(j-8, j) for j in range(18, depth))
        if depth < 61:
            continue
        unit = 10**12
        tail = Fraction(4*HIGH+18, depth*2**depth)
        assert tail < Fraction(1, 2**36)
        extra = sum((8*unit+j-1)//j for j in range(18, depth))
        total = mass+Fraction(extra, unit)+Fraction(1, 2**36)
        product_lower = density*lower*(1-Fraction(1, 2**36))
        omitted = total**266/factorial(266)
        retained = product_lower-omitted
        assert retained > 0
        loss = 0
        while retained < Fraction(1, 2**loss):
            loss += 1
        # Fewer than 2^depth primes including any additional common primes.
        assert 2**(depth-1)+4*HIGH+18 < 2**depth
        rounding_bits = 265*(depth+2)+1
        assert rounding_bits < LOW//6-58-loss and 58+loss <= 170
        print("Deep bits, mass upper, product lower, error upper, loss bits, rounding bits, support",
              depth, float(total), float(product_lower), float(omitted),
              loss, rounding_bits, LOW//6-58-loss)


def refined_sieve(primes):
    unit = 10**20
    density = unit
    mass = 0
    for p in primes:
        if p < 5:
            continue
        bad = 4 if p % 4 == 1 else 1
        mass += (unit*bad+p-1)//p
        density = density*(p-bad)//p
    deep_sieve(Fraction(mass, unit), Fraction(density, unit))
    tail = Fraction(4*HIGH+18, 27*2**27)
    large = [Fraction(2, j) for j in range(18, 27)]+[tail]
    lower = Fraction(density, unit)*prod(1-x for x in large)
    total = Fraction(mass, unit)+sum(large)
    omitted = Fraction(29, 5)**22/factorial(22)
    assert total < Fraction(29, 5)
    assert lower-omitted > Fraction(105, 100000)
    size = len(primes)-2+(4*HIGH+18)//18
    rounding = sum(comb(size, j)*4**j for j in range(1, 22))
    assert rounding < 2**484
    assert 105*(2**500//3)-100000*2**484 > 100000*2**488
    losses = []
    for i, ell in enumerate((10, 11, 8, 9, 9, 10)):
        a = 810+i
        e = a % 2
        k = (a-5*ell+e-4)//3
        w = 4+6*ell-3*e
        losses.append(a//6-((a-e)//2-k-5-w-2))
    assert max(losses) == 55
    print("Refinement, primes, mass, product, omission, rounding bits", size,
          float(total), float(lower), float(omitted), rounding.bit_length())
    print("Losses before screening, support exponent endpoints", losses, LOW//6-67, HIGH//6-67)


def sieve(primes):
    # Outward integer bounds on the small-prime sum and remaining density.
    unit = 10**20
    density = unit
    mass = 0
    for p in primes:
        if p < 5:
            continue
        mass += (4*unit+p-1)//p
        density = density*(p-4)//p
    large = sum(Fraction(2, j) for j in range(18, 27))+Fraction(4*HIGH+18, 27*2**27)
    assert large < Fraction(93, 100) and mass < 8*unit
    product_lower = (1-large)*density/unit
    omitted = Fraction(9**40, factorial(40))
    assert product_lower-omitted > Fraction(1, 2**20)
    assert 4*HIGH+18+len(primes) < 2**29
    assert sum(2**(31*j) for j in range(1, 40)) < 2**1210
    assert LOW//6-90-20 >= 1212
    print("Small mass upper, density lower, large mass upper, full lower, omission upper",
          mass/unit, density/unit, float(large), float(product_lower), float(omitted))
    print("Minimum and maximum support exponents", LOW//6-111, HIGH//6-111)


if __name__ == "__main__":
    assert len(POSITIVE) == 318
    primes = prime_list(1 << 18)
    wheel = prod(primes[1:])
    parabola()
    points([*range(540, 546), 622, 623], wheel)
    points(range(720, 726), wheel, [p for p in primes if 3 <= p <= 97])
    sieve(primes)
    points(range(810, 816), wheel, refined=True)
    refined_sieve(primes)
