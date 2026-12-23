"""Exact small-factor detection from the support of a six-coordinate difference."""

from itertools import product
from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx

from proth_diffusion_fareygrid import grid
from proth_diffusion_fareypool import FIRST
from proth_eta_strassen import interval
from proth_shared import root_product


def plan(x, h):
    """Try both orientations of each split around the continuous width optimum."""
    choices = []
    for k in range(6):
        a = (2*h-1)**k
        b = (2*h-1)**(5-k)
        middle = isqrt((2*x+1)*a//b)//2
        for j in (0, x, middle-1, middle, middle+1):
            if not 0 <= j <= x:
                continue
            w = (x+j)//(2*j+1)
            if w < x <= 2*w:
                continue
            blocks = (x+w)//(2*w+1)
            u = a*(2*w+1)//2
            v = b*(2*blocks+1)//2
            if u and v:
                choices.append((u+v, abs(u-v), k, w))
    _, _, k, w = min(choices)
    return k, w


def shifts(x, w):
    """Symmetric low-coordinate blocks. Overlap the last pair if necessary."""
    offsets = [0]
    step = 2*w+1
    for start in range(0, x-w, step):
        a = min(start+step, x-w)
        assert a > w
        offsets.extend((a, -a))
    return offsets


def diffuse(initial, positions, y, h):
    """Successive convolution of signed supports, keeping one final sign."""
    values = list(initial)
    for j in positions:
        power = y**j
        values = [v+q*power for q in range(1-h, h) for v in values]
    return [v for v in values if v > 0]


def lists(y, x, h):
    assert x >= 1 and h >= 2 and y > 2*max(x, h-1)
    k, w = plan(x, h)
    left = diffuse(range(-w, w+1), range(1, k+1), y, h)
    right = diffuse(shifts(x, w), range(k+1, 6), y, h)
    if len(left) > len(right):
        left, right = right, left
    return left, right


def detector(n, y, x, h):
    """Return the product gcd and one proper divisor whenever that gcd exceeds one."""
    assert x+(h-1)*sum(y**j for j in range(1, 6)) < n
    left, right = lists(y, x, h)
    ring = fmpz_mod_poly_ctx(n)
    poly = root_product(ring, [v*v % n for v in left])
    values = poly.multipoint_evaluate([v*v % n for v in right])
    value = int(poly[0])
    for v, term in zip(right, values, strict=True):
        value = value*v*int(term) % n
    g = gcd(n, value)
    if g < n:
        return g, g
    # A saturated product may have collected distinct factors in different blocks.
    for z in left:
        d = gcd(z, n)
        if d > 1:
            return g, d
    for v, term in zip(right, values, strict=True):
        d = gcd(v*int(term), n)
        if 1 < d < n:
            return g, d
        if d == n:
            for z in [0, *left]:
                for endpoint in (v-z, v+z):
                    if gcd(endpoint, n) > 1:
                        return g, gcd(endpoint, n)
    raise AssertionError("inconsistent saturated result")


def controls():
    rows = terms = saturated = checks = 0
    for y, x, h in ((5, 2, 2), (8, 1, 3), (10, 4, 4), (128, 53, 2), (1024, 399, 2)):
        left, right = lists(y, x, h)
        literal = {abs(e+sum(c*y**j for j, c in enumerate(cs, start=1)))
                   for cs in product(range(1-h, h), repeat=5) for e in range(-x, x+1)}
        literal.remove(0)
        expected = ((2*x+1)*(2*h-1)**5-1)//2
        assert len(literal) == expected
        actual = set(left+right)
        for v in right:
            for z in left:
                actual.update((v+z, abs(v-z)))
        assert actual == literal
        rows += 1
        terms += expected
        numbers = [1+928*s*s*y**6 for s in (1, 7, 13)]
        if y == 5:
            numbers.append(79*83)
        for n in numbers:
            g, divisor = detector(n, y, x, h)
            assert (g > 1) == any(gcd(v, n) > 1 for v in literal)
            assert divisor < n and n % divisor == 0 and (divisor == 1) == (g == 1)
            saturated += g == n
            checks += 1
    print("Exact supports, nonzero absolute values, input checks, saturations",
          rows, terms, checks, saturated)


def sample(radix, sieve, count):
    ns = []
    index = 0
    while len(ns) < count:
        s = FIRST+6*index
        n = 1+928*s*s*radix**6
        if gcd(n, sieve) == 1:
            ns.append(n)
        index += 1
    return ns, index


def witness(n, divisor, y, x, h):
    """Check an extra prime with a direct signed high-coordinate enumeration."""
    p = int(fmpz(divisor).factor()[0][0])
    assert p > (x+1)*h**5-1 and n % p == 0 and fmpz(p).is_prime()
    for cs in product(range(1-h, h), repeat=5):
        v = sum(c*y**j for j, c in enumerate(cs, start=1))
        e = (-v+p//2) % p-p//2
        if v and abs(e) <= x:
            assert (v+e) % p == 0 and 0 < abs(v+e) < n
            return p, e, cs
    raise AssertionError("extra prime has no collision")


def compare(radix_bits, x, h, sieve, count):
    y = 1 << radix_bits
    cutoff = (x+1)*h**5-1
    support = ((2*x+1)*(2*h-1)**5-1)//2
    start = process_time()
    labels, raw = sample(y, sieve, count)
    prepared = process_time()
    fact = [gcd(interval(0, cutoff, n)[0], n) for n in labels]
    first = process_time()
    norms = [gcd(grid(n, cutoff), n) for n in labels]
    second = process_time()
    hits = [detector(n, y, x, h) for n in labels]
    third = process_time()
    longer = [gcd(interval(0, support, n)[0], n) for n in labels]
    fourth = process_time()
    prime = [pow(3, (n-1)//2, n) == n-1 for n in labels]
    final = process_time()
    assert 29*(FIRST+6*raw)**2 < 1 << (6*radix_bits+5)
    rows = [fact, norms, [v for v, _ in hits], longer]
    sets = [{i for i, v in enumerate(row) if v > 1} for row in rows]
    assert all(sets[0] <= seen for seen in sets)
    assert not any(prime[i] for i in set.union(*sets))
    assert all(d < n and n%d == 0 and (d == 1) == (g == 1)
               for n, (g, d) in zip(labels, hits, strict=True))
    times = [start, prepared, first, second, third, fourth, final]
    baseline, _, boxset, extraset = sets
    extra = [(i, witness(labels[i], hits[i][1], y, x, h))
             for i in sorted(boxset-baseline)]
    left, right = lists(y, x, h)
    print("Run", radix_bits, x, h, raw, cutoff, support, len(left), len(right))
    print("Hits, primes, beyond cutoff, missed by longer factorial, missed by box",
          [len(seen) for seen in sets], sum(prime), extra,
          len(boxset-extraset), len(extraset-boxset))
    print("Sieve, factorial, grid, box, long factorial, Proth ms",
          [round((b-a)*1000, 4) for a, b in zip(times, times[1:])])


def target():
    # A budget in explicit roots and evaluation points, including the origin.
    assert 928*(FIRST+6*(2**26-1))**2 < 2**68
    assert 340+6*203 == 1558
    bits = 1558
    y = arb(bits)*arb(2).log()
    L = 2*arb.pi()/arb(232).sqrt()
    tilt = arb(1).exp()*(2*y+8)*(L+16/((2*y+7)*arb(1).exp()))
    gain = (arb(4)/2**17).exp()*tilt/arb("8.6586269641")
    gain /= arb("1.4008726")
    print("Local gain and twelve-try cap", gain.str(12),
          (12*gain*arb("2.2")/13_894_041).str(12))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    controls()
    small = prod(p for p in range(2, 513) if fmpz(p).is_prime())
    for case in ((13, 1023, 2), (17, 4095, 2), (21, 16383, 2)):
        compare(*case, small, 16)
    target()
    print("Total CPU", process_time()-start)
