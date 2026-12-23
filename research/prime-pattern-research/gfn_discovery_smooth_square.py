"""Mixed-prime transform reference, exact coefficients, carries and physical checks."""

from functools import cache
from itertools import count
from math import prod
from random import Random

from gfn_discovery_odd_fifteen import mul, power
from gfn_discovery_odd_twist import carry, root
from gfn_discovery_smooth_grid import K, LEFT, RIGHT, WIDTH, selected
from gfn_discovery_smooth_twist import D_RAD, FACTORS, LOW, ODD, bank, required


R = 255_255
S = 3
FIELDS = bank(R, S)
ONE = (1, 0)


def bases():
    left, right = selected()
    for j in (0, WIDTH//2, WIDTH-1):
        x, a = left[j]
        y, b = right[j]
        exponents = dict(zip(LEFT, a, strict=True))
        for p, e in zip(RIGHT, b, strict=True):
            exponents[p] = exponents.get(p, 0)+e
        assert set(exponents) == set(FACTORS) and prod(p**e for p, e in exponents.items()) == x*y
        yield x*y, tuple(exponents[p] for p in FACTORS)


@cache
def generator(r, p):
    """Use theta² = -3, Frobenius is conjugation, z has order r."""
    assert p % r == r-1 and p % 3 == 2 and pow(-3, (p-1)//2, p) == p-1
    divisors = [q for q in ODD if r % q == 0]
    assert prod(divisors) == r
    for a in count(1):
        z = power((a, 1), (p*p-1)//r, p)
        if all(power(z, r//q, p) != ONE for q in divisors):
            assert power(z, r, p) == ONE and mul(z, (z[0], -z[1]), p) == ONE
            return z


def errors(r, exponents, gap, i):
    return tuple((-(e << gap)*i) % r for e in exponents)


def twist(row, r, p):
    v = prod(pow(q, t, p) for q, t in zip(FACTORS, row, strict=True)) % p
    return pow(v, pow(r, -1, p-1), p)


def multiplier(a, b, r):
    return prod(q for q, u, v in zip(FACTORS, a, b, strict=True) if u+v >= r)


@cache
def matrices(r, h, p):
    """Half of the odd frequencies with both conjugates recovered on inversion."""
    m = h*r
    z = generator(r, p)
    omega = root(2*h, p)
    forward = []
    inverse = [[] for _ in range(m)]
    for a in range(h):
        y = pow(omega, 2*a+1, p)
        for k in range((r+1)//2):
            w = mul((y, 0), power(z, k, p), p)
            back = power(w, 2*m-1, p)
            assert power(w, m, p) == (p-1, 0) and mul(w, back, p) == ONE
            u = v = ONE
            row = []
            for i in range(m):
                row.append(u)
                # Real part of (a+b theta)(c+d theta), with factor two off DC.
                inverse[i].append(((2 if k else 1)*v[0], -6*v[1]))
                u = mul(u, w, p)
                v = mul(v, back, p)
            forward.append(tuple(zip(*row)))
    return forward, inverse


def field_square(digits, weights, r, h, p):
    forward, inverse = matrices(r, h, p)
    scaled = [x*t % p for x, t in zip(digits, weights, strict=True)]
    spectrum = []
    for real, imag in forward:
        a = sum(x*w for x, w in zip(scaled, real, strict=True)) % p
        b = sum(x*w for x, w in zip(scaled, imag, strict=True)) % p
        cross = a*b
        square = ((a+b)*(a-3*b)+2*cross) % p, (2*cross) % p
        assert square == mul((a, b), (a, b), p)
        spectrum.append(square)
    result = []
    for row, t in zip(inverse, weights, strict=True):
        num = sum(a*c+b*d for (a, b), (c, d) in zip(spectrum, row, strict=True))
        result.append(num*pow(t*h*r, -1, p) % p)
    return result


def direct(digits, factors, wrap=-1):
    m = len(digits)
    result = [0]*m
    parity = [0]*m
    for i, x in enumerate(digits):
        parity[2*i % m] ^= (x*factors[i][i]) & 1
        for j, y in enumerate(digits):
            result[(i+j) % m] += (wrap if i+j >= m else 1)*x*y*factors[i][j]
    assert parity == [x & 1 for x in result]
    return result, parity


def lifted(residues, parity):
    q = prod(p for p, _ in residues)
    cofactors = [(q//p)*pow(q//p, -1, p) for p, _ in residues]
    words = []
    for i, bit in enumerate(parity):
        x = sum(k*row[i] for k, (_, row) in zip(cofactors, residues, strict=True)) % q
        words.append(x if x % 2 == bit else x-q)
    return words


def fixture(base, powers, r, s, gap, rng):
    h = 1 << s
    m = h*r
    b = [e << gap for e in powers]
    weights = [prod(q**(-(-i*e//r)) for q, e in zip(FACTORS, b, strict=True)) for i in range(m+1)]
    assert weights[-1] == base**(h << gap)
    modulus = weights[-1]+1
    radices = [v//u for u, v in zip(weights, weights[1:])]
    assert prod(radices) == modulus-1 and min(radices) >= 16*(m*D_RAD+2)
    residues = [errors(r, powers, gap, i) for i in range(m)]
    factors = [[multiplier(a, b, r) for b in residues] for a in residues]
    for i in range(m):
        for j in {0, m-1, i, m//2}:
            assert weights[i]*weights[j] == (weights[(i+j) % m]*factors[i][j]
                                               * weights[-1]**((i+j)//m))

    def value(row):
        return sum(u*x for u, x in zip(weights[:-1], row, strict=True)) % modulus

    # The exact power comparison avoids logarithms on a near-threshold fixture.
    f = 13
    while (100*81*m*D_RAD**2)**r * base**(2 << gap) >= (99*256*prod(FIELDS[:f]))**r:
        f += 1
        assert f <= len(FIELDS)
    scales = {p: [twist(e, r, p) for e in residues] for p in FIELDS[:f]}
    for p, row in scales.items():
        t = pow(base, (1 << gap)*pow(r, -1, p-1), p)
        assert all(w % p == z*pow(t, i, p) % p for i, (w, z) in enumerate(zip(weights, row)))
    trials = [[v//2 for v in radices], [(-1)**i*(v//2) for i, v in enumerate(radices)],
              [rng.randint(-(v//2), v//2) for v in radices]]
    aliases = damaged = words = 0
    for digits in trials:
        for scalar in (1, 3):
            before = value(digits)
            truth, parity = direct(digits, factors)
            assert value(truth) == before**2 % modulus
            images = [(p, field_square(digits, row, r, h, p)) for p, row in scales.items()]
            for p, field in images:
                assert field == [x % p for x in truth]
                words += m
            aliases += lifted(images[:13], parity) != truth
            exact = lifted(images, parity)
            assert exact == truth and max(map(abs, exact)) < prod(FIELDS[:f])
            corrupted = [parity[0]^1, *parity[1:]]
            assert lifted(images, corrupted) != truth
            p, first = images[0]
            assert field_square(digits, [1]*m, r, h, p) != first
            # Changing y^h=-1 to +1 gives the opposite sign for the full wrap.
            cyclic, _ = direct(digits, factors, wrap=1)
            assert cyclic[m-2] % p != first[m-2]
            damaged += 3
            digits = carry([scalar*x for x in exact], radices, fused=True)
            assert value(digits) == scalar*before**2 % modulus
            assert all(16*abs(x) <= 9*v for x, v in zip(digits, radices, strict=True))
    return f, aliases, damaged, words


def physical(base, powers, rng, r, s, primes):
    h, m = 1 << s, r << s
    assert prod(primes[:-1]) < required(m) <= prod(primes)
    assert (1 << (LOW//m)) > 16*D_RAD*(m*D_RAD+2)
    probes = [(0, 0), (1, m-1), (m-1, m-1), (h-1, h), (r, r-1)]
    probes += [(rng.randrange(m), rng.randrange(m)) for _ in range(40)]
    for p in primes:
        z = generator(r, p)
        omega = root(2*h, p)
        t = pow(base, (1 << (K-s))*pow(r, -1, p-1), p)
        for i, j in probes:
            a, b = rng.randrange(h), rng.randrange(r)
            w = mul((pow(omega, 2*a+1, p), 0), power(z, b, p), p)
            ii = (i+j) % m
            x, y, out = [errors(r, powers, K-s, v) for v in (i, j, ii)]
            sx, sy, so = [twist(row, r, p) for row in (x, y, out)]
            actual = mul(power(w, i, p), power(w, j, p), p)
            expected = mul(power(w, ii, p), ((-1 if i+j >= m else 1)*multiplier(x, y, r)*so, 0), p)
            assert mul(actual, (sx*sy, 0), p) == expected
            direct_weight = prod(pow(q, -(-(i*(e << (K-s)))//r), p)
                                 for q, e in zip(FACTORS, powers, strict=True))
            assert direct_weight % p == sx*pow(t, i, p) % p
    return len(probes)*len(primes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the signed square and mutation checks")
    rng = Random(20261221982)
    totals = {}
    probes = 0
    for base, powers in bases():
        probes += physical(base, powers, rng, R, S, FIELDS[:13])
        for r, gaps in ((15, (1, 2)), (105, (4, 5))):
            for s in (0, 1):
                for gap in gaps:
                    f, aliases, damaged, words = fixture(base, powers, r, s, gap, rng)
                    row = totals.setdefault((r, s, gap, f), [0]*4)
                    for j, n in enumerate((6, aliases, damaged, words)):
                        row[j] += n
    for key, result in totals.items():
        print("r,s,gap,fields", *key, "squares, aliases at 13, damage, field words", *result)
    print("Full-length index checks", probes)
