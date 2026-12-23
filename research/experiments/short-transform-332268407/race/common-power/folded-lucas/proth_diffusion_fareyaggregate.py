"""Aggregate slope classes using short lattice lines and small Pell equations."""

from dataclasses import dataclass
from itertools import product
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareypool import FIRST, SIZE, U
from proth_diffusion_fareywhole import lift, pairs
from proth_diffusion_walk import divisors
from proth_eta_strips import ceil_div, roots, simple_root


def seed_bits(u, last):
    return ceil_div(2 * (u - 1) + 2 * last.bit_length() + 3, 3)


def norm(z, j):
    return z + 2 * z**2 + 29 * j**2


def restrict(lo, hi, start, slope, lower, upper):
    """Restrict an integer interval by bounds on start+slope*t."""
    if slope < 0:
        start, slope, lower, upper = -start, -slope, -upper, -lower
    if not slope:
        return (lo, hi) if lower <= start <= upper else (1, 0)
    return max(lo, ceil_div(lower - start, slope)), min(hi, (upper - start) // slope)


def direction(d, period, width):
    """Last convergent of d/period with denominator at most width."""
    r0, q0, r, q = 1, 0, 0, 1
    a, b = period, d
    while b:
        k, rem = divmod(a, b)
        if k * q + q0 > width:
            break
        r0, r = r, k * r + r0
        q0, q = q, k * q + q0
        a, b = b, rem
    w = q * d - r * period
    assert q <= width and abs(w) * width < period
    return r, q, w


def lines(seed, bits, width):
    """At most two candidate lines for one low residue of j."""
    period = 1 << bits
    assert 8 * width**2 < period
    z0 = simple_root(2, 1, 29 * seed**2, seed % 2, bits)
    inv = pow(1 + 4 * z0, -1, period)
    c = -(norm(z0, seed) // period) * inv % period
    d = -58 * seed * inv % period
    r, q, w = direction(d, period, width)
    first = ceil_div(q * (-4 * width - c) - max(0, w * (width - 1)), period)
    last = (q * (4 * width - 1 - c) - min(0, w * (width - 1))) // period
    assert last - first <= 1
    for k in range(first, last + 1):
        y = k * pow(r, -1, q) % q
        x = (w * y + q * c + k * period) // q
        lo, hi = restrict(0, (width-1-y) // q, x, w, -4 * width, 4 * width - 1)
        if lo <= hi:
            yield (z0 + period * (x + w * lo), seed + period * (y + q * lo),
                   w, q, hi - lo + 1)


def lifts(u, last, seed):
    """At most four progressions satisfying the entire common dyadic test."""
    bits = seed_bits(u, last)
    period = 1 << bits
    scale = 1 << (u - 1)
    assert period <= scale
    width = last * (scale // period)
    remaining = 2 * (u - 1 - bits)
    for z, j, w, q, count in lines(seed, bits, width):
        a = 2 * w**2 + 29 * q**2
        b, rem = divmod((1 + 4 * z) * w + 58 * j * q, period)
        assert rem == 0
        c, rem = divmod(norm(z, j), period**2)
        assert rem == 0
        common = min(remaining, ((a | b | c) & -(a | b | c)).bit_length() - 1)
        if common == remaining:
            solutions = [(0, 1)]
        elif (a | b) >> common & 1:
            solutions = roots(a >> common, b >> common, c >> common, remaining - common)
        else:
            continue
        for start, step in solutions:
            if start >= count:
                continue
            vertical, rem = divmod(period * step * q, scale)
            assert rem == 0
            horizontal, rem = divmod(period * step * w, scale)
            assert rem == 0
            yield (z + period * w * start, j + period * q * start,
                   horizontal, vertical, (count - 1 - start) // step + 1)


def factors(n):
    return [(int(p), int(e)) for p, e in fmpz(n).factor()]


def local_roots(d, p, e):
    """All square roots of a squarefree d at a prime power."""
    if p == 2:
        return [r for z, step in roots(1, 0, -d, e) for r in range(z, 1 << e, step)]
    if d % p == 0:
        return [0] if e == 1 else []
    if pow(d, (p - 1) // 2, p) != 1:
        return []
    x = int(fmpz(d).sqrtmod(p))
    power = p
    for _ in range(1, e):
        power *= p
        x = (x - (x*x - d) * pow(2*x, -1, power)) % power
    return [x, power - x]


def modular_roots(d, modulus, factorization):
    lists = []
    for p, e in factorization:
        if e:
            base = p**e
            other = modulus // base
            coeff = other * pow(other, -1, base)
            lists.append([coeff * x for x in local_roots(d, p, e)])
    for terms in product(*lists):
        yield sum(terms) % modulus


def approximants(d, r, modulus, limit):
    """Convergents to (sqrt(d)-r)/modulus, with bounded denominator."""
    whole = isqrt(d)
    offset, divisor = -r, modulus
    x0, x, y0, y = 0, 1, 1, 0
    while True:
        a = (whole + offset + int(divisor < 0)) // divisor
        x0, x = x, a * x + x0
        y0, y = y, a * y + y0
        if y > limit:
            break
        yield x, y
        offset = a * divisor - offset
        divisor = (d - offset**2) // divisor


def pell(d, target, limit):
    """Nonnegative x, positive y with x²−dy²=−target, y<=limit."""
    fac = factors(target)
    if d == 1:
        for small in divisors(fac):
            large = target // small
            if large >= small and (large + small) % 2 == 0 and large + small <= 2 * limit:
                yield (large - small) // 2, (large + small) // 2
        return
    assert d >= 5
    for exponents in product(*(range(e // 2 + 1) for _, e in fac)):
        g = prod(p**k for (p, _), k in zip(fac, exponents))
        if g > limit:
            continue
        modulus = target // g**2
        reduced = [(p, e - 2*k) for (p, e), k in zip(fac, exponents)]
        for r in modular_roots(d, modulus, reduced):
            for z, y in approximants(d, r, modulus, limit // g):
                x = modulus * z + r * y
                if x >= 0 and x*x - d*y*y == -modulus:
                    yield g * x, g * y


def curved(alpha, beta, delta, count, last):
    fac = factors(116 * alpha)
    multiplier = prod(p**(e // 2) for p, e in fac)
    squarefree = prod(p for p, e in fac if e % 2)
    for x, y in pell(squarefree, -delta, multiplier * last):
        if y % multiplier:
            continue
        for sign in ((1, -1) if x else (1,)):
            t, rem = divmod(sign * x - beta, 2 * alpha)
            if rem == 0 and 0 <= t < count:
                yield t, y // multiplier


@dataclass(frozen=True)
class Block:
    count: int
    i: int
    di: int
    a: int
    da: int
    j: int
    dj: int

    def weighted(self, a_limit, j_limit):
        n = self.count
        first = n * (n - 1) // 2
        second = first * (2*n - 1) // 3
        w, v = a_limit - self.a, j_limit - self.j
        return n*w*v - (self.da*v + self.dj*w)*first + self.da*self.dj*second

    def expand(self):
        for t in range(self.count):
            yield self.i + self.di*t, self.a + self.da*t, self.j + self.dj*t


def accepted(first, last, z, j, dz, dj, s0, ds, count):
    """Split the signed square root and a into affine pieces."""
    x = 1 + 4*z
    sign_x = 1 if x % 29 == 1 else -1
    a, rem = divmod(sign_x*x - 1, 58)
    assert rem == 0
    da, rem = divmod(4 * sign_x * dz, 58)
    assert rem == 0
    for sign_s in (1, -1):
        s, step = sign_s*s0, sign_s*ds
        lo, hi = restrict(0, count-1, s, step, first, last)
        common = gcd(step, 6)
        if lo > hi or (first - s) % common:
            continue
        period = 6 // common
        base = (first - s) // common * pow(step // common, -1, period) % period
        for sign_a in (1, -1):
            lower, upper = restrict(lo, hi, sign_a*a, sign_a*da, 1, abs(a) + count*abs(da))
            start = lower + (base - lower) % period
            if start <= upper:
                yield Block((upper - start) // period + 1, (s + step*start - first) // 6,
                            step*period // 6, sign_a*(a + da*start), sign_a*da*period,
                            j + dj*start, dj*period)


def aggregate(u, first, last, depth, seed):
    scale = 1 << (u - 1)
    assert 1 <= depth <= u - 1
    for z, j, du, dv, count in lifts(u, last, seed):
        if j % (1 << depth) == 0:
            continue
        gamma, rem = divmod(norm(z, j), scale**2)
        assert rem == 0
        if count == 1:
            s = isqrt(gamma // 29)
            if gamma == 29*s*s:
                yield from accepted(first, last, z, j, 0, 0, s, 0, 1)
            continue
        alpha = 2*du**2 + 29*dv**2
        beta, rem = divmod((1 + 4*z)*du + 58*j*dv, scale)
        delta = beta**2 - 4*alpha*gamma
        assert rem == 0 and delta <= 0
        assert 2*scale**2*delta == alpha - 29*((1 + 4*z)*dv - 4*j*du)**2
        dz, dj = scale*du, scale*dv
        if delta == 0:
            slope = isqrt(alpha // 29)
            assert alpha == 29*slope**2 and beta % (58*slope) == 0
            yield from accepted(first, last, z, j, dz, dj, beta // (58*slope), slope, count)
        else:
            for t, s in curved(alpha, beta, delta, count, last):
                yield from accepted(first, last, z + dz*t, j + dj*t, 0, 0, s, 0, 1)


def direct(u, first, last, depth):
    for s in range(first, last+1, 6):
        for divisor in pairs(s << u):
            if divisor == 1 or divisor**2 >= 1 + 58*(s << u)**2:
                continue
            x, y = lift(s << u, divisor)
            if y % (2 << depth):
                yield (s - first) // 6, (x + 1) // 58, y // 2


def controls():
    checked = hits = 0
    for u, last, depth in ((13, 7, 2), (15, 13, 14), (16, 7, 1)):
        bits = seed_bits(u, last)
        blocks = [b for seed in range(1 << bits) for b in aggregate(u, 1, last, depth, seed)]
        expected = sorted(direct(u, 1, last, depth))
        assert sorted(point for b in blocks for point in b.expand()) == expected
        checked += 1 << bits
        hits += len(expected)
    print("Complete seeds and points", checked, hits)

    tested = comparisons = 0
    for u in (23, 31, 40):
        last = 1 + 6*50
        mask = (1 << seed_bits(u, last)) - 1
        full = sorted(direct(u, 1, last, u-1))
        for depth in (1, 5, u-1):
            reference = [point for point in full if point[2] % (1 << depth)]
            seeds = {j & mask for _, _, j in reference}
            blocks = [b for seed in seeds for b in aggregate(u, 1, last, depth, seed)]
            assert sorted(point for b in blocks for point in b.expand()) == reference
            weights = 1 << (u+8), 1 << (u+10)
            assert sum(b.weighted(*weights) for b in blocks) == sum(
                (weights[0]-a) * (weights[1]-j) for _, a, j in reference)
            tested += len(seeds)
            comparisons += len(reference)
    print("Occupied seeds and weighted points", tested, comparisons)


def pell_checks():
    rng = Random(20261218)
    checked = solutions = 0
    for _ in range(320):
        v = rng.randrange(1, 25)
        u = 2 * v * rng.randrange(-5, 6)
        alpha = 2*u*u + 29*v*v
        beta = rng.randrange(-200, 201)
        t = rng.randrange(10)
        s = rng.randrange(1, 400)
        gamma = 29*s*s - alpha*t*t - beta*t
        delta = beta*beta - 4*alpha*gamma
        if delta >= 0:
            continue
        found = sorted(curved(alpha, beta, delta, 12, 400))
        expected = [(i, j) for i in range(12) for j in range(1, 401)
                    if alpha*i*i + beta*i + gamma == 29*j*j]
        assert found == expected
        checked += 1
        solutions += len(found)
    for alpha, beta, gamma in ((37, -12, 340), (29, 0, 1740), (37, -12, 339)):
        delta = beta**2 - 4*alpha*gamma
        found = sorted(curved(alpha, beta, delta, 60, 100))
        expected = [(i, j) for i in range(60) for j in range(1, 101)
                    if alpha*i*i + beta*i + gamma == 29*j*j]
        assert found == expected
        checked += 1
        solutions += len(found)
    print("Curved label checks and solutions", checked, solutions)


def target():
    last = FIRST + 6 * (SIZE - 1)
    bits = seed_bits(U, last)
    print("Prize seed bits and grouped bits", bits, U + 29 - bits)
    # Match whole blocks at moderate precision before evaluating the symbolic target.
    for u in (127, 512, 1022):
        period = 1 << seed_bits(u, last)
        scale = 1 << (u - 1)
        for sign in (1, -1):
            seed = sign * pow(31, -1, period) % period
            blocks = list(aggregate(u, FIRST, last, 39, seed))
            start = (sign * pow(4*scale, -1, 31) - FIRST) * pow(6, -1, 31) % 31
            count = 1 + (SIZE - 1 - start) // 31
            s = FIRST + 6*start
            expected = Block(count, start, 31, (4*scale*s-sign)//31, 24*scale,
                             (27*scale*s+sign)//31, 162*scale)
            assert blocks == [expected]
        print("Common 31 blocks at u", u, count)

    total = [0, 0, 0]
    for sign in (1, -1):
        start = (sign * pow(4*pow(2, U-1, 31), -1, 31) - FIRST) * pow(6, -1, 31) % 31
        count = 1 + (SIZE - 1 - start) // 31
        s0 = FIRST + 6*start
        linear = count*(count-1)//2
        square = linear*(2*count-1)//3
        first_moment = count*s0 + 186*linear
        second_moment = count*s0*s0 + 372*s0*linear + 186**2*square
        p, r = 31 << 27, 31 << 29
        total[0] += p*r*count - (27*p+4*r)*first_moment + 108*second_moment
        total[1] += sign*((r-p)*count - 23*first_moment)
        total[2] -= count
        print("Prize sign, start, count", sign, start, count)
    print("Weighted numerator coefficients over 31²", total)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    pell_checks()
    target()
    print("CPU seconds", round(process_time() - start, 4))
