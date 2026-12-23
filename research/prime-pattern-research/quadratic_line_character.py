"""A ray character modulo 7 and 193707721 for the ternary prime indicator."""

from collections import Counter
from itertools import product
from math import comb, factorial, gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from quadratic_line_ideal import interval_count
from quadratic_line_power import Line
from quadratic_line_start import K_BITS, data
from quadratic_real_companion import conj, mul
from structure import primes_through


P = 193_707_721
ROOT = 133_589_736
EPSILON = (1, 1)
ANCHOR = 184_683_593_729


def ratio(x, p, root):
    a, b = x
    return (a+b*root)*pow(a-b*root, -1, p) % p


def local(x, p, root):
    """Cubic logarithm normalized by the ratio of the images of 1+sqrt(2)."""
    exponent = (p-1)//3
    base = pow(ratio(EPSILON, p, root), exponent, p)
    image = pow(ratio(x, p, root), exponent, p)
    return (1, base, base*base % p).index(image)


def weight(x):
    return (local(x, 7, 3)-local(x, P, ROOT)) % 3


def projection(c):
    return int(c % 7 != 0)+int(c % 7 in (3, 4))


def local_controls():
    assert all(P % i for i in range(2, isqrt(P)+1))
    assert (2*K_BITS+1) % 67 == 0 and pow(2, 67, P) == 1
    assert ROOT == pow(2, 34, P) and P % 16 == 9
    assert weight(EPSILON) == weight((-1, 0)) == 0
    for p, root in ((7, 3), (P, ROOT)):
        assert p % 3 == 1 and root*root % p == 2
        base = ratio(EPSILON, p, root)
        omega = pow(base, (p-1)//3, p)
        assert omega != 1 and pow(omega, 3, p) == 1
        reps = [pow(base, i, p) for i in range(3)]
        images = list(product(reps, repeat=2))
        if p == 7:
            images = list(product(range(1, 7), repeat=2))
        elements = [((x+y)*pow(2, -1, p) % p, (x-y)*pow(2*root, -1, p) % p)
                    for x, y in images]
        for x in elements:
            assert local(x, p, root) == local(x, p, -root)
            assert local(x, p, root) != local(mul(x, EPSILON), p, root)
            for y in elements:
                assert local(mul(x, y), p, root) == (local(x, p, root)+local(y, p, root)) % 3
        print("Prime, root, unit image, local products", p, root, omega, len(elements)**2)

    a, _, radius = data(pow(2, K_BITS, P))
    assert a % P == 0 and pow(radius, (P-1)//2, P) == P-1
    assert local((0, 1), P, ROOT) == 0
    a, _, radius = data(pow(2, K_BITS, 63))
    for c in range(63):
        d = radius-c*c
        n = a*a-2*d*d
        assert n % 3 == 2
        assert ((n*n-1)//3 % 3 == 0) == (c % 9 in (2, 7))
        if c % 7:
            assert local((a, d), 7, 3) == projection(c)
        else:
            assert n % 49 == projection(c) == 0
    print("Signed weights", [projection(c) for c in range(7)])


def norm(x):
    return x[0]**2-2*x[1]**2


def generator(p, root):
    """Euclidean gcd of p and t-root in Z[t], with t^2=2."""
    x, y = (p, 0), (-root, 1)
    while y != (0, 0):
        den = norm(y)
        quotient = tuple((2*u+den)//(2*den) for u in mul(x, conj(y)))
        a, b = mul(y, quotient)
        x, y = y, (x[0]-a, x[1]-b)
    assert abs(norm(x)) == p and (x[0]+root*x[1]) % p == 0
    return x


def orientation_controls():
    counts = Counter()
    samples = []
    for p in primes_through(4096):
        if p == 7 or p % 8 not in (1, 7):
            continue
        root = int(fmpz(2).sqrtmod(p))
        x = generator(p, root)
        trit = weight(x)
        assert weight(generator(p, -root)) == -trit % 3
        assert weight(mul(x, EPSILON)) == trit
        counts["split primes"] += 1
        counts["nonzero orientations"] += 2*bool(trit)
        if p % 16 in (1, 15):
            counts["fully split"] += 1
            counts["fully split nonzero"] += bool(trit)
            if trit and len(samples) < 3:
                samples.append(x)
    assert len(samples) == 3
    print("Small orientations", dict(counts), samples)
    for r in range(9):
        for s in range(r+1):
            signed = Counter(sum(v[:s]) % 3 for v in product((-1, 1), repeat=r))
            assert signed[1] == signed[2] == (2**s-(-1)**s)*2**(r-s)//3
    return samples


def ideal_sum(generators):
    """Literal sum over all squarefree ideal divisors, including the unit."""
    rows = [((1, 0), 1)]
    for x in generators:
        rows += [(mul(y, x), -sign) for y, sign in rows]
    return -sum(sign*weight(y) for y, sign in rows) % 3


def compare(x, stats):
    """Compare an ideal sum with grouping the rows at each rational prime."""
    a, b = x
    factors = fmpz(abs(norm(x))).factor()
    ideals = []
    grouped = [(0, 1)]
    for prime, e in factors:
        p = int(prime)
        assert p % 8 in (1, 7) and p not in (7, P)
        stats["repeated factors"] += e > 1
        if a % p == b % p == 0:
            root = int(fmpz(2).sqrtmod(p))
            ideals.extend([generator(p, root), generator(p, -root)])
            trit = 0
            stats["both orientations"] += 1
        else:
            root = -a*pow(b, -1, p) % p
            y = generator(p, root)
            ideals.append(y)
            trit = weight(y)
        grouped += [(v+trit, -sign) for v, sign in grouped]
    value = ideal_sum(ideals)
    assert value == -sum(sign*v for v, sign in grouped) % 3
    assert value == (weight(ideals[0]) if len(ideals) == 1 else 0)
    stats["ideal rows"] += 2**len(ideals)
    stats["grouped rows"] += len(grouped)
    return value


def signed_controls(samples):
    stats = Counter()
    factors = [*samples, conj(samples[0])]
    for exponents in product(range(4), repeat=4):
        x = (1, 0)
        active = []
        for factor, e in zip(factors, exponents):
            if e:
                active.append(factor)
            for _ in range(e):
                x = mul(x, factor)
        result = compare(x, stats)
        assert result == (weight(active[0]) if len(active) == 1 else 0)
    print("Synthetic cases", 4**4, dict(stats))

    stats = Counter()
    for sign, m in product((-1, 1), range(17, 32, 2)):
        n, a, b, d, den = Line(33, 7, m, sign).candidate()
        c = b-2**33
        assert a % P == 0 and n % P
        expected = int(fmpz(n).is_prime())
        stats["prime labels"] += expected
        stats["labels"] += 1
        stats["gcd failures"] += gcd(a, d) != 1 or gcd(den, c) != 1
        if c % 7 == 0:
            assert n % 49 == expected == projection(c) == 0
            stats["excluded by 7"] += 1
            continue
        assert weight((a, d)) == projection(c)
        assert (weight((a, d))+weight((a, -d))) % 3 == 0
        assert projection(c)*compare((a, d), stats) % 3 == expected
    print("Complete k=33, j=7 controls", dict(stats))


def progression_controls():
    period = 16
    checks = 0
    for sign in (-1, 1):
        initial = sign-2**33-33*2**25
        step = -2**26
        for q, residue in ((1, 0), (5, 1), (11, 4)):
            rows = [(q, residue, 1)]
            for target in (0, 3, 4):
                offset = (target-initial-step*residue)*pow(step*q, -1, 7) % 7
                rows.append((7*q, residue+offset*q, -1 if not target else 1))
            for start, stride in product(range(period), range(1, period, 2)):
                expected = 0
                for length in range(period+1):
                    value = sum(s*interval_count(period, start, stride, length, mod, r, 0, period)
                                for mod, r, s in rows)
                    assert value == expected
                    index = (start+stride*length) % period
                    if index % q == residue:
                        expected += projection(initial+step*index)
                    checks += 1
    print("Wrapped signed progression checks", checks)


def support():
    q = ANCHOR
    a, den, _ = data(pow(2, K_BITS, q))
    assert q == 43*2**32+1 and pow(3, (q-1)//2, q) == q-1
    assert a*den % q and q % 16 == 1
    x = (432_239, 32_764)
    assert norm(x) == q and weight(x) == 1
    assert weight(conj(x)) == 2
    width_bits = 2*K_BITS-41_519_000
    assert width_bits+q.bit_length() < 2*K_BITS
    assert 4*width_bits > 3*(2*K_BITS+1)
    assert (2_622_000+37_727+287_920)*q+4_000_000 < 3_000_000*q
    assert 4*(2**36+4*K_BITS+6) < 2**39
    assert sum(comb(2**39, j) for j in range(64)) < 2**2464
    assert 3*K_BITS//2+76+2464+100 < width_bits
    assert 3**64*2**160 < factorial(64)
    print("Anchor, opposite trits, distinct weighted norm exponent",
          q, (weight(x), weight(conj(x))), width_bits-10-2*99)


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    local_controls()
    signed_controls(orientation_controls())
    progression_controls()
    support()
    print("CPU excluding imports", process_time()-begin)
