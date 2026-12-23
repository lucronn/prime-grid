"""Divisor marks, clipped binary traces and disjoint monomials on the radius."""

from collections import Counter
from fractions import Fraction
from math import factorial, gcd, isqrt

import numpy as np
from flint import ctx, fmpz

from character import jacobi
from quadratic_class_product import direct_allocations, factor
from quadratic_line_cartier import ideal_points
from quadratic_line_middle import divisors
from quadratic_line_radius import X_BITS
from quadratic_line_radius_code import Decoder
from quadratic_theta_block import theta
from theta_decode import Field


def label_checks(a, scale, t, k, stats):
    n = a*a-(a+1)*(scale*t)**2
    g = gcd(a, scale*t)
    ds = divisors(n)
    assert len(ds) % 2 == 0 and n % 16 == 1
    pairs = len(ds)//2
    bit = pairs % 2
    assert sum(ds) % 4 == 2*bit
    assert all(p % 8 in (1, 7) for p, _ in factor(n))
    odd = [e for _, e in factor(n) if e % 2]
    assert bit == (len(odd) == 1 and odd[0] % 4 == 1)
    points = ideal_points(n)
    gaussian = {(abs(x), abs(y)//4) for x, y in direct_allocations(factor(n))}
    assert all(x*x+16*y*y == n for x, y in gaussian)
    assert len(points) == len(gaussian) and len(points) % 2 == bit
    if k <= 6:
        assert set(theta(n)) == points
        literal = set()
        for y in range(1, isqrt(n)//4+1):
            x = isqrt(n-16*y*y)
            if x*x+16*y*y == n:
                literal.add((x, y))
        assert literal == gaussian
        stats["literal form checks"] += 1
    assert all(y % 2 == (g % 4 == 1) for _, y in points | gaussian)
    flag = sum(y % 2 for _, y in points) % 2
    assert flag == bit*(g % 4 == 1)
    if n == 236033:
        assert points == {(399, 98)} and gaussian == {(287, 98)}
        assert bit and not flag and g == 7
        stats["witness"] += 1
    if g == 1:
        assert jacobi(n, a) == -1
        for d, e in zip(ds[:pairs], reversed(ds)):
            assert d*e == n and jacobi(d, a)*jacobi(e, a) == -1
        assert sum(jacobi(d, a) == -1 for d in ds) == pairs
        stats["oriented pairs"] += pairs
    prime = bool(fmpz(n).is_prime())
    assert not prime or (bit and flag and g == 1)
    stats["labels"] += 1
    stats["primes"] += prime
    stats["composite marks"] += bit and not prime
    stats["imprimitive labels"] += g > 1
    stats["sign differences"] += flag != bit
    stats["positive pairs per form"] += len(points)
    return pairs, flag


def histogram(limit, steps, first, last):
    """Scatter arithmetic rows. Long rows use slices to avoid large expansions."""
    counts = np.zeros(limit+1, dtype=np.int64)
    short = steps > 256
    for d, b, c in zip(steps[~short], first[~short], last[~short]):
        counts[b:c+1:d] += 1
    steps, first, last = steps[short], first[short], last[short]
    while len(steps):
        counts += np.bincount(first, minlength=limit+1)
        first = first+steps
        live = first <= last
        steps, first, last = steps[live], first[live], last[live]
    return counts


def dyadic_rows(x):
    d = np.arange(1, x-1, 2, dtype=np.int64)
    b = d.copy()
    # Newton inversion in the power-of-two ring, with signed int64 wrap.
    bits = 3
    while 2**bits < x:
        b = b*(2-d*b) % x
        bits *= 2
    assert np.all(d*b % x == 1)
    top = ((x-1)**2-d*b)//x - d*(b <= d)
    keep = top > 0
    d, top = d[keep], top[keep]
    return d, top, histogram(x-2, d, (top-1) % d+1, top)


def reduced_rows(x, m, d, top, stats):
    """First solve the odd trace by the residue of the row step modulo m."""
    table = np.array([pow(i, -1, m) if gcd(i, m) == 1 else -1
                      for i in range(m)], dtype=np.int64)
    inv = table[d % m]
    units = inv >= 0
    steps, high = d[units], top[units]
    first_hit = high-steps*(high*inv[units] % m)
    assert np.all(first_hit % m == 0)
    live = first_hit > 0
    steps = steps[live]
    last = first_hit[live]//m
    first = (last-1) % steps+1
    limit = (x-2)//m
    counts = histogram(limit, steps, first, last)
    stats["dyadic rows"] += len(d)
    stats["unit rows"] += int(units.sum())
    stats["projected rows"] += len(steps)
    stats["projected pairs"] += int(counts.sum())
    if x <= 2**13:
        h = (x-1)**2
        reference = np.zeros_like(counts)
        for step in range(1, x-1, 2):
            if gcd(m, step) != 1:
                continue
            lo = (h*pow(x*m, -1, step)-1) % step+1
            hi = (h-step*step-1)//(x*m)
            reference[lo:hi+1:step] += 1
            stats["direct inverse rows"] += 1
        assert np.array_equal(reference, counts)
        stats["first only errors"] += int(np.count_nonzero(
            (counts-np.bincount(last, minlength=limit+1)) % 2))
        stats["lost last errors"] += int(np.count_nonzero(
            np.bincount(first, minlength=limit+1) % 2))
    return counts


def batch_checks():
    decoder = Decoder(512)
    stats = Counter()
    for k in range(4, 10):
        x = 2*4**k
        d, top, shared = dyadic_rows(x)
        for wheel in (1, 7):
            for u in range(1, 12, 2):
                scale = wheel*u
                m = scale**2
                limit = (x-2)//m
                if not limit:
                    continue
                slopes = range(1, isqrt(limit)+1, 2)
                answers = [label_checks(x-1, scale, t, k, stats) for t in slopes]
                pairs = [p for p, _ in answers]
                ordinary = decoder.encode(i for i, p in enumerate(pairs) if p % 2)
                theta_word = decoder.encode(i for i, (_, b) in enumerate(answers) if b)
                stats["different words"] += ordinary != theta_word
                stats["batches"] += 1
                # On the fixed Mersenne period x-1 all exponents are in 1..x-2.
                squares = np.array(slopes, dtype=np.int64)**2
                assert np.array_equal(shared[m*squares % (x-1)], pairs)
                if gcd(x-1, scale) != 1:
                    stats["nonunit batches"] += 1
                    continue
                projected = reduced_rows(x, m, d, top, stats)
                assert np.array_equal(shared[m::m], projected[1:])
                assert np.array_equal(projected[squares], pairs)
                stats["all quotients"] += limit
                cap = 1 << limit.bit_length()
                tags = {m*t*t % cap: decoder.tags[i] for i, t in enumerate(slopes)}
                word = 0
                for q in np.flatnonzero(projected % 2):
                    word ^= tags.get(m*int(q) % cap, 0)
                assert word == ordinary
                if k <= 6:
                    for t, p in zip(slopes, pairs):
                        # Omit X, retaining only de=H-mt² and the d<e orientation.
                        wrong = len(divisors((x-1)**2-m*t*t))//2
                        stats["lost dyadic errors"] += (wrong-p) % 2
    print("Radius and trace", dict(stats))
    assert stats["labels"] == 1528 and stats["batches"] == 65
    for key in ("witness", "different words", "sign differences", "first only errors",
                "lost last errors", "lost dyadic errors"):
        assert stats[key]


def literal_roots():
    field = Field(12)
    stats = Counter()
    for m in (1, 3, 5, 7, 9, 13, 15, 21, 35, 45, 63, 65):
        root = 1 if m == 1 else field.generator(m)
        powers = [field.power(root, j) for j in range(m)]
        for d in (1, 3, 5, 7, 11, 13):
            for length in (0, 1, 2, m-1, m, m+2, 2*m+1):
                start = 3*m+2*d+1
                expected = sum((start-d*j) % m == 0 for j in range(length)) % 2
                actual = no_singular = no_trivial = 0
                for r in range(m):
                    ratio = powers[-d*r % m]
                    if ratio == 1:
                        geometric = length % 2
                        stats["proper poles"] += r != 0
                        assert r == 0 or gcd(d, m) > 1
                    else:
                        geometric = field.mul(1 ^ powers[-d*r*length % m],
                                              field.inverse(1 ^ ratio))
                    term = field.mul(powers[start*r % m], geometric)
                    actual ^= term
                    if ratio != 1:
                        no_singular ^= term
                    if r:
                        no_trivial ^= term
                assert actual == expected
                stats["literal traces"] += 1
                stats["omitted poles errors"] += no_singular != actual
                stats["omitted trivial errors"] += no_trivial != actual
                stats["proper pole errors"] += no_singular != no_trivial
    assert stats["proper pole errors"] and stats["omitted trivial errors"]
    print("Finite geometric endpoints", dict(stats))


def stationary_checks(stats):
    """Compare full phase sums in the integral power basis with stationary terms."""
    level = 511**2-512*9
    for bits in range(3, 18):
        v = 2**bits
        half = 2**(bits//2)
        i = np.arange(v, dtype=np.int64)
        inv = 9+32*i
        for _ in range(3):
            inv = inv*(2-(9+32*i)*inv) % v
        f = ((level-225)//32-25*i)*inv % v
        assert np.all((9+32*i)*(25+32*f) % (32*v) == level % (32*v))
        assert np.all(np.bincount(f, minlength=v) == 1)
        for h, k in ((1, 0), (0, 1), (-3, 2), (1, 3), (1, 1), (level, 81)):
            active = (h*(9+32*i)**2-k*level) % half == 0
            assert active[:half].sum() <= 64
            phase = (h*i+k*f) % v
            residual = np.bincount(phase[~active], minlength=v)
            assert np.array_equal(residual[:v//2], residual[v//2:])
            stats["stationary sums"] += 1
            stats["stationary terms"] += int(active.sum())
            stats["cancelled terms"] += int((~active).sum())


def isolated_rows(stats):
    for k in range(5, 12):
        x = 2*4**k
        h = (x-1)**2
        for cap in (4, 16, 64):
            u = (isqrt(x//cap)+1) | 1
            m = u*u
            assert m*cap > x and m < x
            v = x*cap//32
            level = h-x*m
            values = Counter()
            products = Counter()
            moment = 0
            for d in range(5*x//8+9, 3*x//4, 32):
                i = (d-9)//32
                z = (((level-225)//32-25*i)*pow(d, -1, v)) % v
                e = 25+32*z
                assert e == level*pow(d, -1, 32*v) % (32*v)
                stats["graph points"] += 1
                if not 3*x//4 <= e < 7*x//8:
                    continue
                assert d < e < x and d*e < h < d*(e+x)
                j = (h-d*e)//x
                assert 0 < j < x and j % cap == m % cap
                assert d*e == h-j*x
                stats["single rows"] += 1
                if gcd(d*e, (x-1)*u*3*5*7) != 1:
                    continue
                if jacobi(d, x-1) != -1 or jacobi(e, x-1) != 1:
                    continue
                values[j % m] += 1
                products[d*e] += 1
                moment += len(divisors(d))*len(divisors(e))
                stats["sieved single rows"] += 1
            assert len(values) == len(products)
            assert sum(values.values())**2 <= len(products)*moment
            stats["distinct residues"] += len(values)


def target_bounds():
    conductor = 2**67-1
    assert X_BITS == 166_096_417 and X_BITS % 67 == 0
    assert pow(2, X_BITS, conductor) == 1 and jacobi(-1, conductor) == -1
    assert all(jacobi(-t*t, conductor) == -1 for t in range(1, 2**14, 2))
    assert X_BITS+X_BITS//2+2**20 < 2**28
    assert Fraction(40**256, factorial(256)) < Fraction(1, 2**300)
    assert 2*28*7 < 10*40 and (X_BITS+23) < 2**28
    assert 2**67 < 135**10 and 2*9 < 135
    assert X_BITS//2 < 2**27
    assert 134+29*256+68+(X_BITS+24)//2 < X_BITS-74
    assert 1+Fraction(7*X_BITS, 10) < 2**27
    dimension = X_BITS-2*74-(3*27-2)
    assert dimension == 166_096_190
    assert 8*320*10**9*365*86400 < 2**67
    print("Monomial, primitive and full stream year exponents",
          dimension, dimension-14, dimension-67)


if __name__ == "__main__":
    ctx.threads = 1
    batch_checks()
    literal_roots()
    evidence = Counter()
    stationary_checks(evidence)
    isolated_rows(evidence)
    assert evidence["sieved single rows"]
    print("Isolated rows and complete sums", dict(evidence))
    target_bounds()
