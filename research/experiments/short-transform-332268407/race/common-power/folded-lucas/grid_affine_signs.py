"""Compute primitive two-square parity on a progression with squared spacing."""
from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt, prod
from random import Random
from statistics import median
from time import process_time

from flint import ctx, fmpz

from grid_affine_parity import locate, moments
from grid_circle_certified import verify
from grid_parallel_sqjointgoldhyper import between
from grid_parallel_sqjointgoldskip import reduce_pair
from grid_strip_holdout import small_primes


def local_lifts(prime, first):
    """One lift to p² of each antipodal pair of points modulo p."""
    p = prime
    assert p > 2 and first % p
    for x in range(p//2+1):
        rhs = (first-x*x) % p
        if rhs and pow(rhs, (p-1)//2, p) != 1:
            continue
        root = int(fmpz(rhs).sqrtmod(p))
        for y in sorted({root, (-root) % p}):
            if x == 0 and y > p//2:
                continue
            delta = (first-x*x-y*y)//p
            if x:
                yield x+p*(delta*pow(2*x, -1, p) % p), y
            else:
                yield x, y+p*(delta*pow(2*y, -1, p) % p)


def normals(x, y, modulus):
    """Reduced rows of determinant R parallel to (x,y) modulo R."""
    g = gcd(x, modulus)
    period = modulus//g
    slope = y*pow(x//g, -1, period) % period
    a, b, t, k = reduce_pair(g, slope, 0, period)
    u, v = a*g, a*slope+b*period
    w, z = -k*g, t*period-k*slope
    assert u*z-v*w == modulus
    assert 2*abs(u*w+v*z) <= u*u+v*v <= w*w+z*z
    assert (u*y-v*x) % modulus == (w*y-z*x) % modulus == 0
    return u, v, w, z


def halves(terms, modulus):
    """Build one list of projected signed sums with residues in [0, modulus)."""
    sums = [(0, 0)]
    for u, v in terms:
        sums = [((x+dx) % modulus, (y+dy) % modulus)
                for dx, dy in ((u, v), (-u, -v)) for x, y in sums]
    return sums


def cells(a, limit, modulus):
    """Cells intersecting [-limit-a,limit-a] on a periodic coordinate."""
    size = 2*limit+1
    if size >= modulus:
        return (0,)
    start = (-limit-a) % modulus
    end = start+size-1
    if end < modulus:
        return range(start//size, end//size+1)
    return {start//size, (modulus-1)//size, 0}


def wraps(residue, limit, modulus):
    return range((residue+limit) % modulus-limit, limit+1, modulus)


def projected(terms, modulus, bounds, stats):
    """Two-dimensional periodic join, returning matching coordinate ranges."""
    limit_x, limit_y = bounds
    pivot = len(terms)//2
    left = halves(terms[:pivot], modulus)
    right = halves(terms[pivot:], modulus)
    stats["entries"] += len(left)+len(right)
    bins = defaultdict(list)
    for x, y in left:
        bins[x//(2*limit_x+1), y//(2*limit_y+1)].append((x, y))
    for x, y in right:
        for key in product(cells(x, limit_x, modulus), cells(y, limit_y, modulus)):
            for a, b in bins.get(key, ()):
                stats["inspected"] += 1
                tx = wraps(x+a, limit_x, modulus)
                ty = wraps(y+b, limit_y, modulus)
                # Check both intervals before expanding a possibly long one.
                if tx.start >= tx.stop or ty.start >= ty.stop:
                    continue
                nx = 1+(tx.stop-1-tx.start)//modulus
                ny = 1+(ty.stop-1-ty.start)//modulus
                stats["wraps"] += nx*ny
                yield tx, ty


def annulus(tx, ty, basis, r, first, last):
    """Clip the second projection to the exact squared-radius interval."""
    u, v, w, z = basis
    dx, dy = -v*r, u*r
    quadratic = dx*dx+dy*dy
    stop = (ty.stop-1-ty.start)//ty.step
    for value in tx:
        x, rx = divmod(z*value-v*ty.start, r)
        y, ry = divmod(u*ty.start-w*value, r)
        assert rx == ry == 0
        constant = x*x+y*y-first
        if stop == 0:
            if 0 <= constant <= last-first:
                yield x, y
            continue
        linear = 2*(x*dx+y*dy)
        for t in between(quadratic, linear, constant, last-first, stop):
            yield x+dx*t, y+dy*t


def points(first, step, width, primes, stats, check_join=False):
    """Return all primitive ordered positive pairs (x odd, y even) by index."""
    assert len(set(primes)) == len(primes) and all(fmpz(p).is_prime() for p in primes)
    r = prod(primes)
    square = r*r
    last = first+step*(width-1)
    assert width > 0 and step > 0 and first > 0
    assert first % 8 == 5 and step % 8 == step % square == 0
    assert gcd(first, r) == 1
    choices = []
    for p in primes:
        other = square//(p*p)
        projector = other*pow(other, -1, p*p)
        pairs = [(u*projector % square, v*projector % square)
                 for u, v in local_lifts(p, first)]
        assert len(pairs) == (p-(-1)**(p % 4//2))//2
        choices.append(pairs)

    for components in product(*choices):
        stats["classes"] += 1
        x0 = sum(x for x, _ in components) % r
        y0 = sum(y for _, y in components) % r
        u, v, w, z = normals(x0, y0, r)
        terms = [((x*u+y*v) % square, (x*w+y*z) % square) for x, y in components]
        bounds = isqrt(last*(u*u+v*v)), isqrt(last*(w*w+z*z))
        found = projected(terms, square, bounds, stats)
        if check_join:
            found = list(found)
            direct = [(tx, ty) for a, b in halves(terms, square)
                      for tx in wraps(a, bounds[0], square)
                      for ty in wraps(b, bounds[1], square)]
            assert sorted((a, b) for tx, ty in found for a in tx for b in ty) == sorted(direct)
        for tx, ty in found:
            for x, y in annulus(tx, ty, (u, v, w, z), r, first, last):
                stats["annulus"] += 1
                value = x*x+y*y
                assert (value-first) % square == 0 and first <= value <= last
                if x <= 0 or y <= 0 or x % 2 == 0:
                    continue
                i, rem = divmod(value-first, step)
                if rem == 0 and gcd(x, y) == 1:
                    yield i, x, y


def read(first, step, width, primes, stats, check_join=False):
    parity = bytearray(width)
    for i, _, _ in points(first, step, width, primes, stats, check_join):
        parity[i] ^= 1
    return [i for i, bit in enumerate(parity) if bit]


def brute(first, step, width):
    for i in range(width):
        value = first+step*i
        for x in range(1, isqrt(value)+1, 2):
            y = isqrt(value-x*x)
            if y > 0 and y*y+x*x == value and gcd(x, y) == 1:
                yield i, x, y


def controls():
    """Check every reported coordinate, including small and very skew rectangles."""
    rng = Random(2310)
    stats = Counter()
    for primes in [(3,), (5,), (3, 7), (5, 7), (3, 5, 7), (3, 5, 11), (3, 5, 7, 11)]:
        r = prod(primes)
        for _ in range(10):
            first = 5+8*rng.randrange(1, max(r*r*8, 2))
            while gcd(first, r) > 1:
                first += 8
            width = rng.randrange(1, 14)
            step = 8*r*r*rng.randrange(1, 4)
            actual = sorted(points(first, step, width, primes, stats, check_join=True))
            assert actual == list(brute(first, step, width))
            stats["positions"] += width
            stats["pairs"] += len(actual)
    # Check the circular intervals independently at cell and wrap boundaries.
    for modulus in (9, 25, 49, 121):
        for limit in range(1, 2*modulus):
            size = 2*limit+1
            for a in range(modulus):
                keys = set(cells(a, limit, modulus))
                assert keys == {t % modulus//size for t in range(-limit-a, limit+1-a)}
    print("Exhaustive coordinate and full-sign checks", dict(stats))


def trial(primes, q_factors, first, width):
    q = prod(q_factors)
    r = prod(primes)
    step = 8*q*r*r//gcd(q, r)
    assert (first-1) % q == 0 and first+step*(width-1) < q**3
    stats = Counter()
    start = process_time()
    saved = read(first, step, width, primes, stats)
    elapsed = process_time()-start
    start = process_time()
    labels = [first+step*i for i in range(width)]
    direct = [i for i, n in enumerate(labels) if fmpz(n).is_prime()]
    baseline = process_time()-start
    # Independently check the exceptional odd powers with exact integer roots.
    extra = set()
    for n_bits in range(3, labels[-1].bit_length()+1, 2):
        for i, n in enumerate(labels):
            base = fmpz(n).root(n_bits)
            if base**n_bits == n and base.is_prime():
                extra.add(i)
    assert saved == sorted(direct+list(extra))
    decoded = locate(moments(saved), width)
    if len(saved) <= 3:
        assert saved == decoded
        for index in decoded:
            n = labels[index]
            if index not in extra:
                assert any(verify(n, q_factors, base) for base in range(2, 100))
    print("R, bits, labels, primes, classes, half entries, inspected, wraps, clipped, read/direct ms",
          r, labels[-1].bit_length(), width, len(direct), stats["classes"], stats["entries"],
          stats["inspected"], stats["wraps"], stats["annulus"],
          round(1000*elapsed, 3), round(1000*baseline, 4))
    if 1 <= len(saved) <= 3:
        print("Decoded and certified", [labels[i] for i in decoded if i not in extra])


def cartesian(terms, modulus, bounds):
    """Compare every pair of half sums, expanding only the admissible wraps."""
    left = halves(terms[:len(terms)//2], modulus)
    right = halves(terms[len(terms)//2:], modulus)
    hx, hy = bounds
    for x, y in left:
        for a, b in right:
            first = (x+a+hx) % modulus-hx
            if first > hx:
                continue
            second = (y+b+hy) % modulus-hy
            if second > hy:
                continue
            for u in range(first, hx+1, modulus):
                for v in range(second, hy+1, modulus):
                    yield u, v


def sign_control(count):
    """Plant one physical point and check every sign in its projective class."""
    primes = list(small_primes(100))[1:count+1]
    r = prod(primes)
    square = r*r
    radius = isqrt(r**3 >> (count//2))
    rng = Random(count)
    while True:
        a = rng.randrange(r)
        if gcd(a*a+1, r) == 1:
            break
    inv = pow(a*a+1, -1, r)
    x = (1-a*a)*inv % r
    y = 2*a*inv % r
    x += (3*radius//5)//r*r
    y += (4*radius//5)//r*r
    x += (1-x % 2)*r
    y += ((2-y)*pow(r, -1, 4) % 4)*r
    while gcd(x, y) != 1:
        x += 2*r
    n = x*x+y*y
    assert n % r == 1 and n % 8 == 5 and n < r**3
    u, v, w, z = normals(x % r, y % r, r)
    target = (u*x+v*y, w*x+z*y)
    bounds = (isqrt(n*(u*u+v*v)), isqrt(n*(w*w+z*z)))
    terms = []
    for p in primes:
        other = square//(p*p)
        lift = other*pow(other, -1, p*p)
        terms.append((lift*target[0] % square, lift*target[1] % square))
    grouped, direct = [], []
    for _ in range(3):
        stats = Counter()
        started = process_time()
        points = [(a, b) for tx, ty in projected(terms, square, bounds, stats)
                  for a in tx for b in ty]
        grouped.append(process_time()-started)
        started = process_time()
        reference = list(cartesian(terms, square, bounds))
        direct.append(process_time()-started)
        assert target in points and sorted(points) == sorted(reference)
    print("One class: k, label bits, entries, inspected, wraps, grouped/direct ms, ratio",
          count, n.bit_length(), stats["entries"], stats["inspected"], len(points),
          round(1000*median(grouped), 3), round(1000*median(direct), 3),
          round(median(direct)/median(grouped), 3))


def benchmarks():
    for primes, width in [((3, 5, 7, 11), 8), ((3, 5, 7, 11, 13), 64),
                          ((3, 5, 7, 11, 13, 17), 1024)]:
        r = prod(primes)
        first = 1+4*r*(1+2*(r*r//128))
        trial(primes, primes, first, width)
    # Include a wheel prime outside q and a proof factor outside R.
    primes = (3, 5, 7, 11, 13)
    factors = (3, 5, 7, 11, 211)
    q = prod(factors)
    first = 1+4*q*(1+2*(q*q//128))
    while first % 13 == 0:
        first += 8*q
    trial(primes, factors, first, 12)
    for count in (8, 12, 16, 20):
        sign_control(count)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    controls()
    benchmarks()
