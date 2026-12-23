"""Shared base-A prefixes for 1 + A*v^4. All large-scale bounds use logs only."""
from math import factorial, prod
from statistics import median
from time import process_time

import gmpy2 as g
from flint import arb, ctx, fmpz


def digits(x, radix):
    out = []
    while x:
        x, r = divmod(x, radix)
        out.append(r)
    return out[::-1]


def fold(common, radix, k, n):
    x = common[0]
    for c in common[1:]:
        q, r = divmod(x, k)
        x = c - q + radix*r
        if x < 0:
            x += n
    return x


def panel():
    s, h = 521, 38
    p = (1 << s) - 1
    assert fmpz(p).is_prime()
    radix = g.mpz(p << h)**4
    wheel = g.primorial(65536)
    labels = []
    for v in range(1, 4096, 2):
        n = 1 + radix*v**4
        if v % 3 and g.gcd(n, wheel) == 1:
            labels.append((v, n))
    assert len(labels) == 365
    return radix, labels


def timings(radix, labels):
    for t in (10, 11, 12, 13, 14, 15, 16):
        def normal():
            return [g.powmod(g.powmod(3, v**3, n), 1 << t, n) for v, n in labels]

        def individual():
            return [g.powmod(3, 1 << t, n) for _, n in labels]

        def direct():
            x = g.mpz(3)**(1 << t)
            return [x % n for _, n in labels]

        def shared():
            common = digits(g.mpz(3)**(1 << t), radix)
            return [fold(common, radix, v**4, n) for v, n in labels]

        def continued():
            return [g.powmod(x, v**3, n) for x, (v, n) in zip(shared(), labels)]

        expected = individual()
        seeded = normal()
        cases = (individual, direct, shared, normal, continued)
        samples = {method: [] for method in cases}
        for trial in range(6):
            for method in (cases if trial % 2 else cases[::-1]):
                start = process_time()
                out = method()
                samples[method].append(1000*(process_time() - start))
                assert out == (seeded if method in (normal, continued) else expected)
        times = [median(samples[method]) for method in cases]
        x = g.mpz(3)**(1 << t)
        print("prefix", t, x.bit_length(), len(digits(x, radix)),
              *(round(timing, 3) for timing in times), round(times[3]/times[4], 3))


def search(radix, labels):
    from grid_heritage_supply import backup, verify

    s, h, t = 521, 38, 11
    common = digits(g.mpz(3)**(1 << t), radix)
    hits = []
    for v, n in labels:
        x = g.powmod(fold(common, radix, v**4, n), v**3, n)
        cursor = t
        a, b = [], []
        for i in range(5):
            if i < 4:
                stop = 3*h + i*s
                x = g.powmod(x, 1 << (stop-cursor), n)
                b.append(x)
                cursor = stop
            stop = 4*h - 1 + i*s
            x = g.powmod(x, 1 << (stop-cursor), n)
            a.append(x)
            cursor = stop
        left = a[4]*a[0]*a[2]**6 % n
        right = a[1]**4*a[3]**4 % n
        passed = (g.powmod(left, v, n) + g.powmod(right, v, n)) % n == 0
        assert passed == (g.powmod(3, (n-1)//2, n) == n-1)
        if passed:
            z = b[3]*b[1]**3*g.invert(b[0]*b[2]**3, n) % n
            u = g.powmod(a[2]*a[0]*g.invert(a[1]**2, n), 2*v, n)
            assert backup(s, h, v, u)
            hits.append((v, verify(s, h, v, z)))
    assert hits == [(373, True), (845, False), (2509, True)]
    print("certified", hits)


def lagrange_checks():
    # Near the boundary, use the actual integer weights and errors.
    a = g.mpz(((1 << 521) - 1) << 38)**4
    labels = [v for v in range(1, 512, 2) if v % 3]
    for t in range(11, 15):
        x = g.mpz(3)**(1 << t)
        j = len(digits(x, a)) - 1
        nodes = labels[:4*j+1]
        span = (nodes[-1]-nodes[0])//2
        scale = factorial(span) << (4*j)
        weights = []
        for v in nodes:
            numerator = prod(-w for w in nodes if w != v)
            denominator = prod(v-w for w in nodes if w != v)
            assert scale*numerator % denominator == 0
            weights.append(scale*numerator//denominator)
        assert sum(weights) == scale
        assert sum(map(abs, weights)) <= scale << (9*4*j)
        for r in range(1, 4*j+1):
            assert sum(w*v**r for w, v in zip(weights, nodes)) == 0
        for y, den in ((-x, 3), (0, 1), (x, 2)):
            denominators = [1 + (v % 4 == 1) for v in nodes]
            common = prod(denominators) if den > 1 else 1
            delta = common*(den*x-y)
            expansion = digits(delta, a)
            assert len(expansion) == j+1 and 2*scale*expansion[0] < a
            total = 0
            for v, weight, divisor in zip(nodes, weights, denominators):
                k = v**4
                n = 1 + a*k
                divisor = divisor if den > 1 else 1
                correction = divisor*(den*x-y)*g.invert(den, n) % n
                if 2*correction > n:
                    correction -= n
                error = (den*common//divisor)*correction
                value = sum(c*(-1)**(j-i)*k**i for i, c in enumerate(expansion))
                carry, rem = divmod(value - k**j*error, n)
                assert rem == 0
                total += weight*(carry + k**j*error)
            assert (total - scale*(-1)**j*expansion[0]) % a == 0
        print("weight check", t, len(nodes), scale.bit_length())


def bounds():
    # Only 192-bit interval arithmetic is needed at prize size.
    ctx.prec = 192
    width, b, count = 332192812, 27, 7189692
    log3 = arb(3).log()/arb(2).log()
    for t in range(28, 46):
        logx = log3*(1 << t)
        j = int((logx/width).floor().unique_fmpz())
        c = int((logx-j*width).floor().unique_fmpz())
        m = 4*j + 1
        # Partition the odd v slots into floor(count/m) nearly equal intervals.
        span = ((1 << (b-1)) - 1)//(count//m)
        scale_bits = (m-1) + span*span.bit_length()
        correction_bits = c - 8*b*j - 6
        guard = width - 1 - (scale_bits + c + 4 + 4_000_000 + 128*m)
        assert correction_bits >= 128 and guard > 0
        # Bernoulli gives A^j > 2^(width*j-1) over this range.
        assert 4*j < 1 << 20 and j + c + 1 < width-1
        print("bound", t, j, c, m, span, scale_bits, correction_bits, guard)
    lower = count*(width - 1) - b*count*(count-1)
    print("lcm log2 lower bound", lower)
    for t in (27, 28, 29, 33, 39, 45, 49, 50, 51):
        bits = int((log3*(1 << t)).floor().unique_fmpz()) + 1
        if t <= 49:
            assert bits + 4_000_001 < lower
        print("common power", t, bits, bits/8e12, "TB")


if __name__ == "__main__":
    bounds()
    lagrange_checks()
    radix, labels = panel()
    timings(radix, labels)
    search(radix, labels)
