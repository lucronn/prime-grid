"""Cubic Mersenne certificates and a simultaneous small-order bound in degrees 1–4."""
from functools import lru_cache
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx

from grid_strip_holdout import small_primes


FIRST = 332_192_807
LAST = 1_000_000_000
WHEEL = tuple(small_primes(13))
PRIMES = tuple(small_primes(53))
SCALE = 1 << 32


def multiply(x, y, a, b, n):
    """Reduce in the monic cubic X^3 - a X^2 + b X - 1."""
    coeff = [0]*5
    for i, u in enumerate(x):
        for j, v in enumerate(y):
            coeff[i+j] += u*v
    for i in (4, 3):
        coeff[i-3] += coeff[i]
        coeff[i-2] -= b*coeff[i]
        coeff[i-1] += a*coeff[i]
    return tuple(c % n for c in coeff[:3])


def power(x, exponent, a, b, n):
    y = (1, 0, 0)
    for digit in bin(exponent)[2:]:
        y = multiply(y, y, a, b, n)
        if digit == "1":
            y = multiply(y, x, a, b, n)
    return y


def simultaneous(x, z, u, v, shape):
    """Shared squarings for x^u z^v with positive u and v."""
    table = [(1, 0, 0), x, z, multiply(x, z, *shape)]
    width = max(u, v).bit_length()
    digits = [((u >> i) & 1)+2*((v >> i) & 1) for i in reversed(range(width))]
    y = table[digits[0]]
    products = 1
    for digit in digits[1:]:
        y = multiply(y, y, *shape)
        products += 1
        if digit:
            y = multiply(y, table[digit], *shape)
            products += 1
    return y, products


def certificate(p, ell, t, c, d):
    n = (1 << p)-1
    assert fmpz(p).is_prime() and fmpz(ell).is_prime()
    assert c*c-c*d+d*d == ell and (c+d*n) % ell == 0
    size = n*n+n+1
    u = (n*(c-d)-d)//ell
    v = (-n*d-c)//ell
    assert min(u, v) > 0 and ell*(u+v*n) == -d*size
    assert ell*(u*u-u*v+v*v) == size
    shape = t, -t-3, n
    x = (0, 1, 0)
    z = (n-2, n-t-1, 1)
    y, products = simultaneous(x, z, u, v, shape)

    def trace(value):
        return (3*value[0]+t*value[1]+(t*t+2*t+6)*value[2]) % n

    a = trace(y)
    b = (a*a-trace(multiply(y, y, *shape)))*pow(2, -1, n) % n
    assert b == trace(power(y, ell-1, *shape))
    assert gcd(b-a, n) == 1
    assert power(x, ell, a, b, n) == (1, 0, 0)
    # Independent polynomial arithmetic, including the producer.
    ring = fmpz_mod_poly_ctx(n)
    w = ring.gen()
    seed = w**3-t*w**2-(t+3)*w-1
    assert pow(w, n, seed) == ring(list(z))
    assert pow(w, u+v*n, seed) == ring(list(y))
    assert pow(w, ell, w**3-a*w**2+b*w-1) == 1
    if p <= 19:
        possible = [r for r in range(2, isqrt(n)+1) if pow(r, 3, ell) == 1]
        assert possible and all(r % (2*p) != 1 for r in possible)
        print("Proved n, y, a, b, cubic classes through sqrt(n)", n, y, a, b, possible)
    else:
        assert (1+2*p*ell)**2 < n
        print("Congruence-only control at p", p, "admissible integer", 1+2*p*ell)
    assert fmpz(n).is_prime()
    print("p, ell, ordinary and joint exponent widths, joint products",
          p, ell, (size//ell).bit_length(), max(u, v).bit_length(), products)


def producer_controls():
    """Direct counts for uniform seeds in two small norm-one groups."""
    checked = 0
    for n, ell in ((7, 19), (31, 331)):
        size = n*n+n+1
        for u in range(-8, 9):
            for v in range(-8, 9):
                norm = u*u-u*v+v*v
                if not norm:
                    continue
                values = [(u+v*n)*j % size for j in range(size)]
                kernel = values.count(0)
                successes = sum(r != 0 and ell*r % size == 0 for r in values)
                assert kernel == gcd(u+v*n, size) and norm % kernel == 0
                assert successes <= (ell-1)*norm
                checked += 1
    # Use N > (3/4) 2^p and t <= p-41 to bound success below 1/2.
    assert 2*(4*2**78+2**33)*16 < 2**82*9
    print("Norm-one producer count checks", checked)


@lru_cache(None)
def max_divisors(limit, start, max_power):
    """Max divisor count for an integer <= limit with no primes before start."""
    prime = PRIMES[start]
    best = 1
    for e in range(1, max_power+1):
        limit //= prime
        if not limit:
            break
        best = max(best, (1+e)*max_divisors(limit, start+1, e))
    return best


def wheel_parts(limit, index, c=1, mask=0, values=(1,)):
    """For each smooth c, enumerate phi(u) with multiplicity over u dividing c."""
    if index == len(WHEEL):
        yield c, mask, values
        return
    prime = WHEEL[index]
    power = 1
    extended = []
    while c*power <= limit:
        phi = power-power//prime
        extended.extend(v*phi for v in values)
        yield from wheel_parts(limit, index+1, c*power, mask, tuple(extended))
        mask |= 1 << index
        power *= prime


def peak(values):
    """Bound max_s sum_u min(phi(u)/s,s/phi(u)) in upward-rounded scale units."""
    tail = sum((SCALE+v-1)//v for v in values)
    prefix = best = 0
    for v in sorted(values):
        prefix += v
        tail -= (SCALE+v-1)//v
        best = max(best, (SCALE*prefix+v-1)//v + v*tail)
    return best


def by_support(limit, odd):
    """Keep the largest possible contribution for each small-prime support."""
    maxima = {}
    visited = 0
    for c, mask, values in wheel_parts(limit, int(odd)):
        if not odd and c % 2:
            continue
        visited += 1
        copies = max_divisors(limit//c, len(WHEEL), 31)
        current = maxima.get(mask, 0)
        # Each term in the true peak is at most 1.
        if copies*len(values)*SCALE > current:
            maxima[mask] = max(current, copies*peak(values))
    print("Limit, odd, smooth parts, distinct supports", limit, odd, visited, len(maxima))
    return maxima


def common_bound():
    assert prod(PRIMES[len(WHEEL):-1]) > 2*LAST
    assert max_divisors(LAST, 0, 31) == 1344
    assert max_divisors(2*LAST, 1, 31) == 576
    first = by_support(LAST, False)
    fourth = by_support(2*LAST, True)
    largest = max((a+b, i, j) for i, a in first.items()
                  for j, b in fourth.items() if not i & j)
    print("Largest joint numerator, denominator, supports", largest[0], SCALE, largest[1:])
    assert largest[0] < 435*SCALE
    assert 1001*prod(r-1 for r in WHEEL) == 192*prod(WHEEL)
    assert 2**33 < 30*FIRST+1 and 2**32 < 18*FIRST+1
    assert 6*FIRST+1 > 2**30
    limits = {28: 16, 29: 12, 30: 8, 31: 6, 32: 4, 33: 3}
    for h, root in limits.items():
        ceiling = 1+isqrt((h*2**h*192)//1001)
        total = 435*ceiling+(64*h+2)*(1344+576)+62+8*h
        assert root*total < FIRST-1
        print("Prime-power bit cutoff, ceiling, combined bits below, root",
              h, ceiling, total, root)


def controls():
    """Small checks by enumeration, independently of the large inequalities."""
    tests = 0
    ell_list = list(small_primes(20_000))
    for p in small_primes(127):
        if p <= 3:
            continue
        n = (1 << p)-1
        cubic = n*n+n+1
        fourth = n*n+1
        assert cubic % 3 == 0 and cubic % 9
        for ell in ell_list:
            if ell <= 3:
                continue
            if cubic % ell and fourth % ell:
                continue
            # Walk powers directly to the first return.
            d, residue = 1, 2
            while residue != 1:
                d += 1
                residue = 2*residue % ell
            if cubic % ell == 0:
                assert d == 6*p
                k = (ell-1)//d
                assert k % 4 != 2
                if k % 2:
                    assert (k*p) % 4 == 3
            if fourth % ell == 0:
                assert d % 4 == 0 and (2*p-1) % (d//4) == 0
                assert pow(2, 2*p-1, ell) == n % ell
            tests += 1
    for odd in (False, True):
        record = 0
        for n in range(1, 301):
            if not odd or n % 2:
                record = max(record, sum(n % j == 0 for j in range(1, n+1)))
            assert max_divisors(n, int(odd), 31) == record
    checked = 0
    for c, mask, values in wheel_parts(400, 0):
        divs = [d for d in range(1, c+1) if c % d == 0]
        phi = [sum(gcd(j, d) == 1 for j in range(1, d+1)) for d in divs]
        assert sorted(values) == sorted(phi)
        assert mask == sum(1 << i for i, r in enumerate(WHEEL) if c % r == 0)
        # Compare every breakpoint to the linear-time prefix/suffix calculation.
        for t in phi:
            upper = sum((SCALE*min(t, v)+max(t, v)-1)//max(t, v) for v in phi)
            assert upper-len(phi) < peak(values)
        checked += 1
    print("Cubic/quartic returns, divisor maxima, smooth profiles", tests, 600, checked)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    certificate(17, 307, 0, -17, -18)
    certificate(19, 571, 1, -21, -26)
    certificate(607, 3643, 1, -26, -69)
    producer_controls()
    controls()
    common_bound()
    print("CPU seconds", round(process_time()-start, 3))
