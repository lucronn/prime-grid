"""Small exact controls for the enlarged odd norm stride."""

from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import gcd, isqrt, pi, prod, sqrt


def f(x):
    return 2 * x * x + x


def c(z):
    return 9 * z * z - 2 * z


def smooth_step(primes, target, scale):
    wheel = prod(primes)
    assert wheel * scale <= target < wheel**2 * scale
    prefix = wheel
    for p in reversed(primes):
        if prefix * p * scale <= target:
            prefix *= p
    h = (target + prefix - 1) // prefix
    while gcd(h, 6) > 1:
        h += 1
    assert scale <= h < 5 * scale + 4
    step = h * prefix
    assert target <= step and (step - target) * scale < 4 * target
    tail = step
    for p in primes:
        assert tail % p == 0
        while tail % p == 0:
            tail //= p
    assert tail == 1
    return step


def conic(modulus, target):
    vertical = {}
    for z in range(modulus):
        vertical.setdefault(c(z) % modulus, []).append(z)
    return [(x, z) for x in range(modulus)
            for z in vertical.get((target - f(x)) % modulus, [])]


def join(residue, base, extra, modulus):
    return residue + base * ((extra - residue) * pow(base, -1, modulus) % modulus)


def crt_conic(factors, target):
    points = [(0, 0)]
    base = 1
    for modulus in factors:
        local = conic(modulus, target)
        points = [(join(x, base, u, modulus), join(z, base, v, modulus))
                  for x, z in points for u, v in local]
        base *= modulus
    return points


def signed_test():
    totals = [0] * 5
    for side, factors, dyadic, size in (
            (256, (5, 7, 11), 2, 2),
            (512, (125, 7), 2, 3),
            (1024, (25, 49), 4, 4)):
        step = prod(factors)
        clip = side**2 // 32
        xs = [x for x in range(-side, side) if f(x) < clip]
        zs = [z for z in range(-side, side) if c(z) < clip]
        sums = {}
        for x, z in product(xs, zs):
            sums.setdefault(f(x) + c(z), []).append((x, z))
        for shift in range(60):
            target = side**2 // 72 + shift
            if gcd(72 * target + 17, step) != 1:
                continue
            assert target + dyadic * step * (size - 1) < clip
            actual = {(x, z, i) for i in range(size)
                      for x, z in sums.get(target + dyadic * step * i, [])}
            points = crt_conic(factors, target)
            assert sorted(points) == sorted(crt_conic(factors[::-1], target))
            recovered = set()
            wrong = set()
            first_only = 0
            for u, v in points:
                dx, dz = -int(2 * u > step), -int(2 * v > step)
                x, z = u + step * dx, v + step * dz
                if f(x) >= clip or c(z) >= clip:
                    continue
                first_only += 1
                base, rem = divmod(f(u) + c(v) - target, step)
                assert rem == 0
                delta = (4 * u + 1) * dx + (18 * v - 2) * dz
                for hits, sign in ((recovered, 1), (wrong, -1)):
                    i = (base + sign * delta) * pow(dyadic, -1, step) % step
                    if i < size:
                        hits.add((x, z, i))
            assert actual == recovered
            totals[0] += 1
            totals[1] += len(points)
            totals[2] += len(actual)
            totals[3] += first_only - len(actual)
            totals[4] += int(wrong != actual)
    assert min(totals) > 0
    print("starts, conic states, exact sites, extras before correction, wrong-sign errors", totals)


def lift_test():
    side, dyadic, size = 2**30, 16, 128
    primes = (5, 7, 11, 13, 17, 19, 23)
    wheel = prod(primes)
    target = side**2 // 72
    while gcd(72 * target + 17, wheel) > 1:
        target += 1
    low_x, = [x for x in range(dyadic) if (f(x) - target) % dyadic == 0]
    for exponent in range(28, 53):
        smooth_step(primes, 2**exponent, 4)
    for exponent in (30, 39):
        step = smooth_step(primes, 2**exponent, 4)
        limit = target + (size - 1) * dyadic * step
        assert limit < side**2 // 32
        checked = 0
        moduli = [d for d in range(5, 407) if wheel**2 % d == 0]
        if exponent == 39:
            moduli.extend([1001, 5005])
        for d in moduli:
            period = dyadic * d
            if exponent == 30:
                assert d**3 * dyadic <= side
            else:
                assert d * side <= step * (size - 1)
            for u, v in conic(d, target):
                x0 = join(u, d, low_x, dyadic)
                z0 = join(v, d, 0, dyadic)
                if exponent == 30:
                    x_max = (isqrt(8 * target + 1) - 1) // 4
                    x = x_max - (x_max - x0) % period
                    gap = target - f(x)
                    z_min = (isqrt(9 * gap + 1) + 1) // 9
                    while c(z_min) < gap:
                        z_min += 1
                    z = z_min + (z0 - z_min) % period
                else:
                    z = z0
                    x_min = (isqrt(8 * (target - c(z)) + 1) - 1) // 4
                    if f(x_min) + c(z) < target:
                        x_min += 1
                    x = x_min + (x0 - x_min) % period
                value = f(x) + c(z)
                assert x % d == u and z % d == v
                assert (value - target) % period == 0
                assert target <= value <= limit
                assert 0 <= f(x) < side**2 // 32 and 0 <= c(z) < side**2 // 32
                checked += 1
        print("target exponent, prefix moduli, envelope lifts", exponent, len(moduli), checked)


def sparse_test():
    factors = {
        7: (127,), 11: (23, 89), 13: (8191,), 17: (131071,),
        19: (524287,), 23: (47, 178481), 25: (31, 601, 1801),
        27: (7, 73, 262657), 29: (233, 1103, 2089),
        43: (431, 9719, 2099863), 47: (2351, 4513, 13264529),
        53: (6361, 69431, 20394401),
    }
    period = 1
    for d, primes in factors.items():
        assert gcd(d, period) == 1
        period *= d
        assert len(set(primes)) == len(primes)
        assert 2**d - 1 == prod(primes)
        for p in primes:
            assert 5 <= p <= 105250000
            assert all(p % a for a in range(2, isqrt(p) + 1))
    ceiling = 221461824 + 2
    assert ceiling**2 < 4 * period
    for k in (1, 2, 3):
        value = 1 + 4 * k * period
        assert isqrt(value)**2 != value
    checked = 0
    for d in (7, 11):
        for n in (1, 2, 3):
            for terms in combinations_with_replacement(range(d), n):
                value = sum(2**i for i in terms) % (2**d - 1)
                if value.bit_count() == 1:
                    root = value.bit_length() - 1
                    offsets = {1: [0], 2: [1, 1], 3: [1, 2, 2]}[n]
                    assert sorted((root - i) % d for i in terms) == offsets
                checked += 1
    print("Mersenne periods, product, cyclic carry checks", len(factors), period, checked)


def annulus_test():
    totals = [0] * 4
    for side, step, dyadic, size in ((512, 875, 2, 2), (1024, 1225, 4, 2),
                                     (2048, 6125, 4, 2)):
        base = side**2 // 72
        end = base + dyadic * size * step
        assert end < side**2 // 32
        passing = [gcd(72 * (base + dyadic * u) + 17, step) == 1
                   for u in range(step)]
        counts = [0] * end
        xs = [f(x) for x in range(-side, side) if f(x) < end]
        zs = [c(z) for z in range(-side, side) if c(z) < end]
        for a, b in product(xs, zs):
            if a + b < end:
                counts[a + b] += 1
        direct = sum(counts[base + dyadic * (u + i * step)]
                     for u in range(step) if passing[u] for i in range(size))
        annulus = sum(counts[t] for t in range(base, end, dyadic)
                      if gcd(72 * t + 17, step) == 1)
        raw = sum(counts[base:end:dyadic])
        assert direct == annulus <= raw
        assert abs(raw - pi * size * step / sqrt(18)) < 10 * side
        totals[0] += sum(passing)
        totals[1] += direct
        totals[2] += raw
        totals[3] += sum(counts[base + dyadic * step:end:dyadic])
    print("passing starts, exact sites, raw annular sites, last-rank raw sites", totals)


def price():
    r, bits, label_bits = 166096404, 221461820, 332192809
    z = (bits - r) // 2 - 200
    pair = Fraction(12000099, 10**6)
    assert pair > Fraction(label_bits**2, 2 * r * z) + Fraction(1, 2**200)
    low = Fraction(14288242377, 10**17)
    high = Fraction(14288242912, 10**17)
    wheel_upper = high * label_bits * Fraction(693147181, 10**9) / 3
    geometry = Fraction(8120577, 10**6)
    assert wheel_upper * Fraction(3141592654, 10**9) / Fraction(4242640687, 10**9) < geometry
    sizes = [2**18] * 32 + [2**17, 2**16, 2**16]
    failure = 1
    for n in sizes:
        credit = Fraction(999999, 10**6) * n * low - pair * n * (n - 1) * low**2
        failure *= 1 - credit
    loss = Fraction(2002, 10**6) + sum(sizes) * high / 2**23
    loss += sum(Fraction(1, 2**k) for k in (59, 80, 259))
    floor = 1 - failure - loss
    assert floor > Fraction(1, 2)
    print("sieve exponent, net floor, raw site upper", z, float(floor),
          float(geometry * sum(sizes)))


if __name__ == "__main__":
    signed_test()
    lift_test()
    sparse_test()
    annulus_test()
    price()
