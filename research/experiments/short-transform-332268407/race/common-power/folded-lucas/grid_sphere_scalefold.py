"""Scale the real quadratic form and check aliases in its centered unit interval."""
from collections import Counter
from hashlib import sha256
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from grid_record_pellstrip import mul
from grid_record_phasepair import direct, primitive_points
from grid_translate_family import B, R


BITS = 1 << 19


def unit(t, modulus=None):
    """(3+2√2)^t, in integers or modulo a power of two."""
    acc = (1, 0)
    base = (3, 2 if t >= 0 else -2)
    t = abs(t)
    while t:
        if t % 2:
            acc = mul(acc, base)
            if modulus:
                acc = acc[0] % modulus, acc[1] % modulus
        t //= 2
        if t:
            base = mul(base, base)
            if modulus:
                base = base[0] % modulus, base[1] % modulus
    return acc


def centered(x, y, period):
    a, b = unit(period//2)
    return -2*b*y <= a*x < 2*b*y


def projected(x, y, k):
    """Move one ordinary reduced representative into the scaled interval."""
    period = 1 << (k-1)
    point = mul((x, y), unit(-period//2))
    hits = []
    for _ in range(period+1):
        a, b = point
        if b % (1 << k) == 0 and centered(a, b, period):
            hits.append(point)
        point = mul(point, (3, 2))
    assert len(hits) == 1
    return hits[0]


def small_spheres():
    totals = Counter()
    for r, b in ((6, 2), (7, 2), (8, 3), (9, 3)):
        height = 1 << (r+b)
        modulus = 4 << r
        k = (r+3)//2
        radius = isqrt(2*height*height)
        target = {1+(c << r) for c in (1, 3)}
        observed, expected, shorter = Counter(), Counter(), Counter()
        for z in range(-radius+(1+radius) % 4, radius+1, 4):
            if z % 3 == 0:
                continue
            n = 2*height*height-z*z
            points = primitive_points(n, fmpz(n).factor())
            if r <= 7:
                assert {(abs(x), y) for x, y in points} == set(direct(n))
            totals["labels"] += 1
            if z % modulus in target:
                totals["target labels"] += 1
                prime = int(fmpz(n).is_prime())
                assert len(points) % 2 == prime
                expected[z % modulus] += prime
            for x, y in points:
                a, v = projected(x, y, k)
                assert 2*v*v-a*a == n and gcd(a, v) == 1
                assert (a-z) % modulus == 0
                totals["points"] += 1
                if a % modulus in target:
                    observed[a % modulus] += 1
                short, _ = projected(x, y, k-1)
                if short % modulus in target:
                    shorter[short % modulus] += 1
                if short % modulus in target and short % modulus != z % modulus:
                    totals["one-step smaller aliases"] += 1
        for residue in target:
            assert observed[residue] % 2 == expected[residue] % 2
            totals["one-step smaller wrong bits"] += (shorter[residue]-expected[residue]) % 2
        results = [[counter[u] for u in sorted(target)]
                   for counter in (observed, expected, shorter)]
        print("r, b, primitive counts, prime counts, smaller-scale counts", r, b, *results)
    assert totals["one-step smaller wrong bits"] == 2
    print("Reduced totals", dict(totals))


def odd_series(d, n):
    """Exact ratio for the first n terms of atanh(√2/d)/√2."""
    def segment(start, stop):
        if stop == start+1:
            p = fmpz(2*(2*start+1))
            q = fmpz(d*d*(2*start+3))
            return p, q, q
        middle = (start+stop)//2
        p, q, total = segment(start, middle)
        a, b, tail = segment(middle, stop)
        return p*a, q*b, total*b+p*tail

    _, denominator, numerator = segment(0, n)
    mask = (fmpz(1) << n)-1
    return numerator & mask, (d*denominator) & mask


def scaled_phase():
    """The 2-adic exponent sending (11+6√2)/7 to a rational residue."""
    a, b = odd_series(3, BITS)
    c, d = odd_series(1, BITS)
    modulus = fmpz(1) << BITS
    value = int(-a*d*pow(b*c, -1, modulus) % modulus)
    assert 1 << (BITS-2) < value < 3 << (BITS-2)
    assert (value >> (BITS-32)) == 0xb693bd0f
    digest = sha256(value.to_bytes(BITS//8, "little")).hexdigest()
    assert digest == "ac2f9bde7fc2f60447f8d607075ea3ec466f58b1c0dc751ae15c541abc3ddfec"
    # Independently verify smaller phase residues by powering in the ring.
    for bits in (2, 5, 64, 256, 1024, 2048):
        t = value % (1 << bits)
        scale = 2 << bits
        _, ordinate = mul((11, 6), unit(t, scale))
        assert ordinate % scale == 0
        _, alternate = mul((11, 6), unit(t ^ (1 << (bits-1)), scale))
        assert alternate % scale == scale//2
    print("Phase length, top 32 bits, SHA-256", BITS, hex(value >> (BITS-32)), digest)
    return value


def alias_checks(phase):
    """Construct both actual primitive points, including the off-strip label."""
    r, b = 37, 16
    height = 1 << (r+b)
    modulus = 4 << r
    aliases = 0
    for k in range(2, 18):
        period = 1 << (k-1)
        t = (phase+period//2) % period-period//2
        a, c = mul((11, 6), unit(t))
        assert a*a-2*c*c == 49 and c
        valuation = (c & -c).bit_length()-1
        assert k <= valuation and 2*valuation < r
        assert (a+7) & -(a+7) == 1 << (2*valuation)
        for j in (3, 5):
            inside = 1+(j << r)
            assert centered(inside, height, period) and inside % 3
            base = -7*pow(a, -1, modulus)*inside % modulus
            outside = next(z for z in range(base, 147*modulus, modulus)
                           if z % 3 and (z-4*height) % 7 == 0
                           and (2*height*height-z*z) % 49)
            assert 0 < outside < height//4 and (outside-1) % (1 << r)
            n = 2*height*height-outside*outside
            assert n % 7 == 0
            u, v = mul((outside, height), (a, c))
            assert u % 7 == v % 7 == 0
            x, y = -u//7, v//7
            assert gcd(x, y) == 1 and 2*y*y-x*x == n
            assert centered(x, y, period) and y % (1 << k) == 0
            assert x % modulus == inside % modulus
            aliases += 1
    print("Canonical primitive aliases, both target residues", aliases)


def long_points():
    """Check the two target labels by their short residues only."""
    assert 2*BITS < R and R % 2 and 147*4 < 1 << (B-2)
    scale = pow(2, R+B, 49)
    for j in (77, 35):
        assert (1+pow(2, R, 3)*j) % 3 and 4*(j+1) < 1 << B
        z = 1+pow(2, R, 49)*j
        assert (z-4*scale) % 7 == 0
        assert (2*scale*scale-z*z) % 49
        print("Long representative label, n mod 49", j, (2*scale*scale-z*z) % 49)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    assert (R, B) == (166_096_393, 27)
    print("Sufficient k and period exponent", (R+3)//2, (R+3)//2-1)
    small_spheres()
    alias_checks(scaled_phase())
    long_points()
    print("CPU seconds", round(process_time()-started, 4))
