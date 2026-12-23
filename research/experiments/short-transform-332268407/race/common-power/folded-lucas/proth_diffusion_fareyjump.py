"""Evaluate entire intervals of near-factor probes and test exterior center choices."""

from fractions import Fraction
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import fmpz_mat, ctx

from proth_diffusion_fareypool import FIRST, U, SIZE


def quadratic_roots(a, b, c):
    if a == 0:
        if b and c % b == 0:
            yield -c//b
        return
    disc = b*b-4*a*c
    if disc < 0:
        return
    d = isqrt(disc)
    if d*d == disc:
        for sign in (-1, 1):
            if (-b+sign*d) % (2*a) == 0:
                yield (-b+sign*d)//(2*a)


def window(n, center, x):
    """All offsets with a proper divisor at least sqrt(n), via a short polynomial."""
    assert 216*x**6 < n
    basis = fmpz_mat([[n, 0, 0], [center, x, 0], [0, center*x, x*x]])
    short = basis.lll(gram="exact").tolist()[0]
    c, u, v = map(int, short)
    assert u % x == v % (x*x) == 0
    b, a = u//x, v//(x*x)
    assert (c-center*(b-center*a)) % n == 0
    assert 3*(c*c+u*u+v*v) < n
    hits = {}
    for e in quadratic_roots(a, b, c):
        if abs(e) <= x:
            g = gcd(n, center+e)
            if g < n and g*g >= n:
                assert n % g == 0 and g > 1
                hits[e] = g
    return hits


def brute(n, center, x):
    hits = {}
    for e in range(-x, x+1):
        g = gcd(n, center+e)
        if g < n and g*g >= n:
            hits[e] = g
    return hits


def many(n, center, x):
    """If at least two different mixed endpoint pairs exist, find their common endpoint."""
    assert (2*x)**4 < n
    ratio = Fraction(center, n).limit_denominator(2*x)
    if ratio.denominator == 1 or n % ratio.denominator:
        return None
    endpoint = (n//ratio.denominator)*ratio.numerator
    if abs(endpoint-center) <= x:
        return endpoint
    return None


def controls():
    # Enumerate by exact roots at fixed j, then distribute to all eligible centers.
    boxes = repeated = 0
    for a, b in [(3, 13_129), (5, 19_091), (7, 19_387), (11, 23_491)]:
        n = a*b
        x = isqrt(isqrt(n-1))//2
        groups = {}
        for j in range(1, x+1):
            for w in range(n):
                if (w*w-j*j) % n or (w-j) % n == 0 or (w+j) % n == 0:
                    continue
                for center in range(w+j-x, w-j+x+1):
                    groups.setdefault(center, []).append({w-j, w+j})
        for center, pairs in groups.items():
            boxes += 1
            if len(pairs) > 1:
                repeated += 1
                shared = set.intersection(*pairs)
                assert shared == {many(n, center, x)}
                g = gcd(n, next(iter(shared)))
                assert 1 < g < n
    print("mixed boxes, multiple pairs", boxes, repeated)
    assert repeated > 0


def survivors(u, first_product):
    numbers = []
    index = 0
    while len(numbers) < 64:
        s = FIRST+6*index
        n = 1+58*(s << u)**2
        if gcd(n, first_product) == 1:
            numbers.append(n)
        index += 1
    return numbers, index


def run():
    start = process_time()
    small = [p for p in range(2, 4097) if all(p % q for q in range(2, isqrt(p)+1))]
    first_product = prod(p for p in small if p <= 512)
    second_product = prod(p for p in small if p > 512)
    rng = Random(2026121799)
    planted_rng = Random(2026121800)
    print("setup", process_time()-start)
    print("u raw size X powers random sieve extraP extraR primes planted")
    for u in (20, 28, 36, 48):
        start = process_time()
        numbers, raw = survivors(u, first_product)
        screened = process_time()
        deeper = {n for n in numbers if gcd(n, second_product) > 1}
        deeper_time = process_time()
        prime = {n for n in numbers if pow(3, (n-1)//2, n) == n-1}
        assert all(29*(FIRST+6*raw)**2 < 2**(2*u+1) and n % 12 == 5 for n in numbers)
        proof_time = process_time()
        data = []
        for n in numbers:
            bits = n.bit_length()-1
            x = 1 << ((bits-9)//6)
            centers = [pow(2, 3*bits//5+i, n) for i in range(8)]
            controls = [rng.randrange(n) for _ in range(8)]
            data.append((n, x, centers, controls))
        generation = process_time()
        results = {}
        powers = set()
        uniform = set()
        for target, group in [(powers, 2), (uniform, 3)]:
            for row in data:
                n, x = row[:2]
                for center in row[group]:
                    hits = window(n, center, x)
                    results[n, center] = hits
                    if hits:
                        target.add(n)
        lattice = process_time()
        assert not prime.intersection(powers | uniform | deeper)
        planted = 0
        for n, x, _, _ in data:
            if n not in deeper:
                continue
            p = next(p for p in small if n % p == 0)
            q = n//p
            while q % p == 0:
                q //= p
            p = n//q
            root = (1-2*q*pow(q, -1, p)) % n
            assert root not in (1, n-1) and root*root % n == 1
            for shift in (1-x, x-1, planted_rng.randint(1-x, x-1)):
                center = root+shift
                hits = window(n, center, x)
                assert any(root+sign-center in hits for sign in (-1, 1))
                planted += 1
        after_planting = process_time()
        scans = []
        if u in (20, 28):
            scans = [(n, x, c) for n, x, cs, rs in data[:8] for c in cs+rs]
        for n, x, c in scans:
            assert results[n, c] == brute(n, c, x)
        after_scanning = process_time()
        for n, x, c in scans:
            assert results[n, c] == window(n, c, x)
        after_batch = process_time()
        print(u, raw, sorted({n.bit_length() for n in numbers}),
              sorted({row[1] for row in data}), len(powers), len(uniform), len(deeper),
              len(powers-deeper), len(uniform-deeper), len(prime), planted)
        times = [start, screened, deeper_time, proof_time, generation, lattice,
                 after_planting, after_scanning, after_batch]
        print("ms screen sieve proof generate lattice plant brute matched",
              [round(1000*(b-a), 4) for a, b in zip(times, times[1:])])
        print("explicit offsets", sum(2*x+1 for _, x, _ in scans))


def structured(n, ell, alpha, radius):
    """All distinct mixed pairs near alpha*ell when the two clipping bounds apply."""
    assert (n-1) % ell == 0 and alpha > 0
    complement = (n-1)//ell
    center = alpha*ell
    if (center+radius)**2 < n or (alpha+complement*radius)**2 < n:
        return []
    if (center+radius)**2+n*radius**2 >= n*ell:
        return None
    if gcd(ell, complement) > 2*alpha*radius:
        return []
    if 4*alpha*radius >= complement:
        return None
    carry = (2*alpha*center+complement)//(2*complement)
    total = carry*complement-alpha*center
    if carry == 0 or total % alpha:
        return []
    total //= alpha
    roots = sorted(set(quadratic_roots(1, -total, carry)))
    if len(roots) != 2 or max(map(abs, roots)) > radius:
        return []
    e, f = roots
    if (center+e) % n == 0 or (center+f) % n == 0:
        return []
    assert (center+e)*(center+f) == carry*n
    return [(e, f)]


def clipping_checks():
    # A nonempty window when the common-power-of-two condition fails.
    assert structured(65, 16, 1, 3) is None
    assert (16-3)*(16-1) == 65*3
    tests = positive = 0
    for n in range(31, 4000, 2):
        for ell in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512):
            if (n-1) % ell:
                continue
            for alpha in (1, 2, 3, 5):
                for radius in range(1, 5):
                    pairs = structured(n, ell, alpha, radius)
                    if pairs is None:
                        continue
                    tests += 1
                    center = alpha*ell
                    actual = []
                    for e in range(-radius, radius):
                        for f in range(e+1, radius+1):
                            a, b = center+e, center+f
                            if a*b % n == 0 and a % n and b % n:
                                actual.append((e, f))
                    assert actual == pairs
                    positive += bool(actual)
    for ell in (16, 64, 256, 1024):
        # e=1, f=2 and k=2.  Choose the complementary divisor to make k exact.
        alpha = 2
        n = (alpha*ell+1)*(alpha*ell+2)//2
        assert structured(n, ell, alpha, 2) == [(1, 2)]
    print("structured boxes, positive, planted", tests, positive, 4)


def single_checks():
    """Test the one-endpoint bound at all shifts on a small grid."""
    tests = 0
    nontrivial = 0
    for m in range(5, 22, 2):
        for s in (1, 7, 13):
            a = 29*s*s
            n = 1+(a << m)
            for t in range(m+1):
                for alpha in (1, 2, 3, 5, 11):
                    for offset in range(-13, 14):
                        g = gcd(n, (alpha << t)+offset)
                        square = alpha**2*(1 << max(0, 2*t-m))
                        square += a*offset**2*(1 << max(0, m-2*t))
                        assert square > 0 and square % g == 0
                        assert (a*(1 << (m-t))*offset-alpha) % g == 0
                        if 2*max(alpha**2, a*offset**2) < g < n:
                            assert g**3 <= 8*a*(n-1)*alpha**2*offset**2
                        nontrivial += 1 < g < n
                        tests += 1
    print("single offsets, proper hits", tests, nontrivial)


def target():
    m = 2*U+1
    assert 2**28 < 29*FIRST**2 < 29*(FIRST+6*(SIZE-1))**2 < 2**63
    z = (m+28)//2
    assert z == 166_096_417
    x = 55_365_470
    assert 6*x+8 < m+28
    max_factors = (m+63)//24
    print("uniform exponent", z-max_factors-x-2)
    # Bound alpha and the radius, with ell = 2^t and t <= m.
    for h, r in [(64, 83_048_140), (0, 83_048_170)]:
        assert 2*r+h+63+3 < z
        assert 3*h+r+4 < z
        assert 2*r+h+2 < z
    for h, r in [(64, 83_048_110), (0, 83_048_170)]:
        assert 3+63+2*h+2*r < z
    assert 3+126+m+128+2*x < 3*147_641_335
    assert 1+63+2*x < 147_641_335
    clipping_checks()
    single_checks()


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    run()
    controls()
    target()
    print("internal CPU seconds", round(process_time()-start, 6))
