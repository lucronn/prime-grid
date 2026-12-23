"""One rational reconstruction for a fixed interval across quadratic labels."""

from fractions import Fraction
from math import gcd, isqrt
from random import Random
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareyjump import window
from proth_diffusion_fareypool import FIRST, SIZE


def decode(r, q, residue, labels):
    """Given r/q in the common strip and A mod q, recover the multiplier."""
    if q == 1:
        return None
    k = -residue*r % q
    if not k or gcd(k, q) != 1 or r % k:
        return None
    square = r//k
    s = isqrt(square)
    if s*s != square or s not in labels:
        return None
    assert (1+residue*square) % q == 0
    return s, q, k


def common(a, labels, center, radius):
    """Return the short-denominator hits and whether the strip certifies all."""
    assert radius < center and center+radius < 1+a*labels[0]**2
    width = 2*radius+1
    bound = isqrt((a-1)//width)
    frac = Fraction(2*center-1, 2*a).limit_denominator(bound)
    r, q = frac.numerator, frac.denominator
    if abs((2*center-1)*q-2*a*r) >= width*q:
        return {}, False
    full = q*width*isqrt(1+a*labels[-1]**2) <= a
    hit = decode(r, q, a % q, labels)
    if hit is None:
        return {}, full
    s, q, k = hit
    g = (1+a*s*s)//q
    e = k*g-center
    assert abs(e) <= radius and q <= g and gcd(1+a*s*s, center+e) == g
    return {(s, e): g}, full


def direct(a, labels, center, radius):
    hits = {}
    for s in labels:
        n = 1+a*s*s
        for e in range(-radius, radius+1):
            g = gcd(n, center+e)
            if g < n and g*g >= n:
                hits[s, e] = g
    return hits


def one_label(a, labels, center, radius):
    """Independent rational reconstruction at the same denominator cutoff."""
    bound = isqrt((a-1)//(2*radius+1))
    hits = {}
    for s in labels:
        n = 1+a*s*s
        frac = Fraction(center, n).limit_denominator(bound)
        k, q = frac.numerator, frac.denominator
        if q > 1 and n % q == 0:
            g = n//q
            e = k*g-center
            if abs(e) <= radius:
                hits[s, e] = g
    return hits


def controls():
    rng = Random(32907)
    checks = hits = missed = 0
    for m in (7, 11, 15, 19):
        a = 29 << m
        labels = range(31, 31+6*48, 6)
        minimum = 1+a*labels[0]**2
        radius = 1 << ((minimum.bit_length()-10)//6)
        bound = isqrt((a-1)//(2*radius+1))
        centers = [rng.randrange(radius+1, minimum-radius) for _ in range(64)]
        for s in labels:
            n = 1+a*s*s
            for p, _ in fmpz(n).factor():
                q = int(p)
                if q*q < n and n//q+2*radius < minimum:
                    centers.append(n//q+rng.randint(-radius, radius))
        for center in centers:
            raw = direct(a, labels, center, radius)
            got, full = common(a, labels, center, radius)
            assert got == {key: g for key, g in raw.items() if (1+a*key[0]**2)//g <= bound}
            if full:
                assert raw == got
            checks += len(labels)*(2*radius+1)
            hits += len(got)
            missed += len(raw)-len(got)
    a, labels = 29 << 7, range(31, 31+6*24, 6)
    collision = direct(a, labels, 23594, 4)
    assert collision == {(55, 3): 3371, (91, -3): 23591}
    assert common(a, labels, 23594, 4) == ({}, False)
    print("Brute offsets, short hits, hits beyond cutoff", checks, hits, missed)


def benchmark():
    labels = range(FIRST, FIRST+6*128, 6)
    rng = Random(70023)
    for m in (127, 311):
        before = process_time()
        a = 29 << m
        radius = 1 << ((m-9)//6)
        centers = []
        # Eight planted windows, followed by 24 random short-denominator centers.
        for s in labels:
            q = next((p for p in range(31, 258, 2) if (1+a*s*s) % p == 0), None)
            if q is not None:
                centers.append((1+a*s*s)//q+rng.randint(-radius+1, radius-1))
                if len(centers) == 8:
                    break
        assert len(centers) == 8
        while len(centers) < 32:
            q = rng.randrange(1 << 23, 1 << 24, 2)+1
            r = rng.randrange(1, q//2)*rng.choice(labels)**2
            if gcd(r, q) == 1:
                centers.append(a*r//q+rng.randint(-radius+1, radius-1))
        start = process_time()
        shared = [common(a, labels, c, radius) for c in centers]
        middle = process_time()
        local = [one_label(a, labels, c, radius) for c in centers]
        split = process_time()
        separate = [{(s, e): g for s in labels for e, g in window(1+a*s*s, c, radius).items()}
                    for c in centers]
        end = process_time()
        assert local == separate
        assert all(full and results == expected for (results, full), expected in zip(shared, separate))
        assert all(separate[:8])
        print("M, windows, planted and other hits", m, len(centers)*len(labels),
              sum(map(len, separate[:8])), sum(map(len, separate[8:])))
        print("CPU ms centers, common, individual CF, individual LLL",
              [round(1000*t, 4) for t in (start-before, middle-start, split-middle, end-split)])


def target():
    # Keep only exponents and short residues at the target size.
    m, x, wide, tight, upper = 332_192_807, 55_365_470, 138_413_670, 110_730_905, 166_096_435
    labels = range(FIRST, FIRST+6*SIZE, 6)
    assert 29*labels[-1]**2 < 1 << (2*upper-m)
    assert 3 << (x+2*wide-m) < 29 and 3 << (x+tight+upper-m) < 29
    assert 2 << (x+2*(wide+1)-m) > 29
    # Previously verified divisors, plus one shifted multiplier as a negative control.
    for i, q in [(4, 47), (22_909, 99_791_389), (6_681_758, 4_656_834_139)]:
        s = FIRST+6*i
        assert s*s < q*FIRST**2 and q.bit_length() < tight
        assert (1+29*pow(2, m, q)*s*s) % q == 0
        for z in (s, s+6):
            r = z*z
            assert gcd(r, q) == 1 and r < q*FIRST**2
            result = decode(r, q, 29*pow(2, m, q) % q, labels)
            assert result == ((s, q, 1) if z == s else None)
        print("Target denominator, recovered label", q, i)
    start = process_time()
    rng = Random(3846)
    count = hits = 0
    while count < 4096:
        q = rng.getrandbits(192) | (1 << 191) | 1
        r = rng.choice(labels)**2
        if gcd(r, q) != 1:
            continue
        found = decode(r, q, 29*pow(2, m, q) % q, labels)
        # q exceeds every s², so the congruence gives at most one possible square.
        expected = None
        if q % 29:
            square = -pow(58*pow(4, m//2, q), -1, q) % q
            s = isqrt(square)
            if s in labels and s*s == square and r % square == 0:
                expected = s, q, r//square
        assert found == expected
        hits += found is not None
        count += 1
    print("Target random centers, hits, CPU seconds", count, hits, round(process_time()-start, 5))


if __name__ == "__main__":
    ctx.threads = 1
    started = process_time()
    controls()
    benchmark()
    target()
    print("Total CPU seconds", round(process_time()-started, 5))
