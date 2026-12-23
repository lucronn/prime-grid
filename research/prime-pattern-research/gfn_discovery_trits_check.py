"""Independent integer replay of the scaled ternary carry at physical field sizes."""

from fractions import Fraction
from itertools import product
from math import exp, gcd, isqrt, prod
from random import Random

from gfn_aligned_supply import HIGH, LOW
from gfn_discovery_parity_grid import PRIMES


N = 1 << 20
UNIT = 1 << 48
DRAW = 1 << 13
EXTRA = 1_093_926_913


def height_limit():
    """Round up after each square root, reading fractional exponent bits low first."""
    exponent = 332_825_253
    scale = root = 1 << 384
    for _ in range(20):
        radicand = root * scale * (1 + exponent % 2)
        root = isqrt(radicand - 1) + 1
        exponent //= 2
    return -(-(root << exponent) // scale)


def limits(s, t, projection, tagged):
    if tagged:
        b = height_limit()
        cube = N**2 // 2 * Fraction(16385, 32768)**3
        # All digits B/2 attain the cubic extremum. A plain lift must alias here.
        near = (isqrt(b) - 2)**2
        assert N**2 * near**3 > 16 * (s*t + 11*s*(near+1))
    else:
        b = HIGH**2
        cube = (1 + Fraction(1, LOW**2))**3 * Fraction(4480*255*N, 980)
        risk = (N+683) * (16*N*exp(-4*4352**2/N)
                          + exp(-2*N*(.005 - DRAW**-2)**2))
        assert risk < 1.86e-17
        print("Fourier span failure ceiling", risk)
    raw = cube * b**3 / (s*t)
    ratio = raw + Fraction(11*(b+1), t)
    lift_error = Fraction(sum(q//2 for q in projection), 2*UNIT)
    error = lift_error + Fraction(6, 2*UNIT)
    assert ratio + lift_error < Fraction(3 if tagged else 1, 2)
    assert ratio + Fraction(11, 2) < 7
    tail = 9*ratio*t / (LOW**2 * (LOW**2-1))
    assert error + tail < Fraction(1, 1 << 14)
    if tagged:
        assert error + (9*ratio*t/LOW**2 + 1)/LOW**2 < Fraction(1, 1 << 15)
    print("Raw/Q, d/T, slope error, inverse tail",
          *map(float, (raw, ratio, error, tail)))


def multiply(x, y):
    n = len(x)
    z = [0] * n
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            z[(i+j) % n] += a*b if i+j < n else -a*b
    return z


def signed_bound():
    for n in (2, 4):
        rows = tuple(product((-1, 1), repeat=n))
        for x, y, z in product(rows, repeat=3):
            assert max(map(abs, multiply(multiply(x, y), z))) <= n*n//2
    for n in (2, 4, 8, 16, 32):
        row = [1]*n
        assert multiply(multiply(row, row), row)[n//2-1] == -n*n//2
        for i, j, k in product(range(n//2), range(n//2), range(n)):
            m = k-i-j
            assert (m//n + 2*((m-n//2)//n) + (m-n)//n) % 2 == 1


def evaluate(x, b, modulus):
    result = 0
    for digit in reversed(x):
        result = (result*b + digit) % modulus
    return result


def apply_h(x, b):
    return [b*x[0]+x[-1]] + [b*v-u for u, v in zip(x, x[1:])]


def auxiliary(c, b, p, fields, s):
    """Solve backwards from u_last = c(B) / ((B^n+1) S_i) per field."""
    k = [0]*len(c)
    for q in fields:
        cofactor = s//q
        inv = pow(cofactor, -1, q)
        last = evaluate(c, b, q) * inv * pow(p, -1, q) % q
        digit = last
        for i in reversed(range(len(c))):
            k[i] += ((digit+q//2) % q - q//2) * cofactor
            digit = (b*digit - c[i]*inv) % q
        assert (digit + last) % q == 0
    return k


def nearest(num, den):
    return (2*num + den) // (2*den)


def project(numerator, tag, fields, s, t, b, a, draw, tagged):
    y = row = partial = 0
    for q in fields:
        cofactor = t//q
        v = (numerator * pow(s*cofactor, -1, q) + q//2) % q - q//2
        partial += v*cofactor
        y += v*nearest(UNIT, q)
        row += v*nearest(a*cofactor*UNIT, b)
    modulus = 3 if tagged else 1
    offset = (tag-s*partial) * pow(s*t, -1, 3) % modulus
    lift = offset + modulus*nearest(-y-offset*UNIT, modulus*UNIT)
    d = partial + lift*t
    assert abs(lift) <= 6 and s*d == numerator
    row += lift*nearest(a*t*UNIT, b)
    error = abs(row*b - a*d*UNIT)
    assert 2*error <= b*(sum(q//2 for q in fields)+6)
    h = (row + draw) // UNIT
    assert abs(h*b*UNIT - a*d*UNIT - draw*b) <= UNIT*b + error
    if tagged:
        wrong = (offset+1) % 3
        damaged = wrong + 3*nearest(-y-wrong*UNIT, 3*UNIT)
        assert s*(partial+damaged*t) != numerator
    return d, h


def step(x, draws, b, p, a, reduction, projection, s, t, tagged):
    n = len(x)
    c = multiply(multiply(x, x), x)
    correction = apply_h(auxiliary(c, b, p, reduction, s), b)
    tags = [0]*n
    for i, v in enumerate(x):
        tags[3*i % n] = (-v if 3*i//n % 2 else v) % 3
    assert tags == [v % 3 for v in c]
    results = [project(v-r, tag-r, projection, s, t, b, a, draw, tagged)
               for v, r, tag, draw in zip(c, correction, tags, draws)]
    d, h = zip(*results)
    out = [a*v-r for v, r in zip(d, apply_h(h, b))]
    if tagged:
        assert 32768*max(map(abs, out)) <= 16385*b
    else:
        assert max(map(abs, out)) < b
    expected = a*pow(evaluate(x, b, p), 3, p) % p
    residue = evaluate(out, b, p)
    assert residue*s % p == expected
    if h[-1]:
        assert (residue+2*h[-1])*s % p != expected
    return out, int(h[-1] != 0)


def replay(tagged, sorted_t=False):
    rng = Random(20261222612)
    primes = sorted(PRIMES, reverse=True)
    if tagged:
        assert all(EXTRA % i for i in range(3, isqrt(EXTRA)+1, 2))
        primes = primes[:32]+[EXTRA]
        if sorted_t:
            primes.sort(reverse=True)
    chosen = primes[:33]
    assert len(set(chosen)) == 33
    assert all((q-1) % (N//2) == 0 for q in chosen if q != EXTRA)
    assert (EXTRA-1) % (N//2) == N//4
    projection, reduction = chosen[:11], chosen[11:]
    t, s = prod(projection), prod(reduction)
    print("Tagged, sorted T" if sorted_t else "Tagged, original T" if tagged else "Midpoint")
    limits(s, t, projection, tagged)
    upper = (isqrt(height_limit()) - 2) // 2 * 2 if tagged else HIGH
    steps = cells = wraps = scales = 0
    for radix, n in product((LOW, upper), (2, 4, 8, 16, 32)):
        b = radix**2
        p = b**n+1
        assert gcd(p, s*t) == 1
        blocks = ((0, 1, 2, 2), (1, 0, 0, 2), (2, 1))
        resets = {m: pow(s, (3**m-1)//2, p) for m in {len(z) for z in blocks}}
        draws = [UNIT//2 if tagged else (2*rng.randrange(DRAW)+1)*UNIT//(2*DRAW)
                 for _ in range(n)]
        for x in ([b//2]*n, [-b//2, b//2]*(n//2),
                  [rng.randint(-b//2, b//2) for _ in range(n)]):
            start = evaluate(x, b, p)
            exponent = length = 0
            for block in blocks:
                for trit in block:
                    x, damaged = step(x, draws, b, p, 3**trit,
                                      reduction, projection, s, t, tagged)
                    exponent = 3*exponent + trit
                    length += 1
                    steps += 1
                    cells += n
                    wraps += damaged
                residue = evaluate(x, b, p)
                restored = residue*resets[len(block)] % p
                assert restored == pow(start, 3**length, p)*pow(3, exponent, p) % p
                assert restored != residue
                scales += 1
                x = []
                for _ in range(n):
                    digit = (restored+b//2) % b-b//2
                    x.append(digit)
                    restored = (restored-digit)//b
                x[0] -= restored
    print("Steps, coefficients, damaged wraps, omitted resets", steps, cells, wraps, scales)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable independent arithmetic checks")
    signed_bound()
    replay(False)
    replay(True)
    replay(True, sorted_t=True)
