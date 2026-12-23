"""Exact host check of the 3 by 5 odd terminal with two Frobenius actions."""

from itertools import combinations, count
from math import gcd, log2, prod
from random import Random

from structure import progression_primes, strong_prime_check
from gfn_discovery_odd_price import CAPS, REFERENCE, cost


def fields():
    primes = progression_primes(1 << 18, CAPS[0])
    bank = [p for p in primes if p % 3 == 2 and p % 5 in (1, 4)
            and pow(2, (p-1)//gcd(5, p-1), p) == 1]
    assert len(bank) == 60 and all(strong_prime_check(p) for p in bank)
    return bank[-12:]


def twist(p):
    """Recover a fifth root through the short 5-primary subgroup, then a cube root."""
    order = p-1
    while order % 5 == 0:
        order //= 5
    fifth = pow(2, pow(5, -1, order), p)
    if pow(fifth, 5, p) != 2:
        seed = next(z for z in count(2) if pow(z, (p-1)//5, p) != 1)
        step = pow(seed, order, p)
        fifth = next(fifth*pow(step, i, p) % p for i in range((p-1)//order)
                     if pow(fifth*pow(step, i, p), 5, p) == 2)
    result = pow(fifth, pow(3, -1, p-1), p)
    assert pow(result, 15, p) == 2
    return result


def mul(x, y, p):
    a, b = x
    c, d = y
    return (a*c-3*b*d) % p, (a*d+b*c) % p


def power(z, n, p):
    result = (1, 0)
    while n:
        if n & 1:
            result = mul(result, z, p)
        z = mul(z, z, p)
        n //= 2
    return result


def fifth_root(p):
    for j in count(1):
        eta = power((j, 1), (p*p-1)//5, p)
        if eta != (1, 0):
            assert power(eta, 5, p) == (1, 0)
            assert (eta[1] == 0) == (p % 5 == 1)
            return eta


def constants(eta, p):
    a, b, c, d = [power(eta, i, p) for i in range(1, 5)]
    part = int(p % 5 == 4)
    root = (a[0]+d[0]-b[0]-c[0]) % p
    assert root**2 % p == 5
    return root, (a[part]-d[part]) % p, (b[part]-c[part]) % p


def five(row, coeff):
    """Return the even part and the two odd coefficients of four times a DFT."""
    root, c, d = coeff
    x, a, b, f, g = row
    s, u = a+g, a-g
    t, v = b+f, b-f
    real = 4*x-(s+t)
    diff = root*(s-t)
    mix = c*(u+v)
    return [4*(x+s+t), real+diff, real-diff], [2*(mix+(d-c)*v), 2*((c+d)*u-mix)]


def pair_five(real, imag, coeff, imaginary, inverse=False):
    """Complex input, both fifth-root cases. The pair basis satisfies theta² = -3."""
    a, b = five(real, coeff)
    c, d = five(imag, coeff)
    out = [(a[0], c[0])]+[None]*4
    for j in (1, 2):
        dr, di = b[j-1], d[j-1]
        if imaginary:
            dr, di = -3*di, dr
        if inverse:
            dr, di = -dr, -di
        out[j] = (a[j]+dr, c[j]+di)
        out[5-j] = (a[j]-dr, c[j]-di)
    return out


def scalar_five(row, coeff, imaginary):
    even, odd = five(row, coeff)
    if imaginary:
        return [(even[0], 0), (even[1], odd[0]), (even[2], odd[1])]
    return [(even[0], 0), (even[1]+odd[0], 0), (even[2]+odd[1], 0),
            (even[2]-odd[1], 0), (even[1]-odd[0], 0)]


def scalar_inverse(row, coeff, imaginary, reverse_sign=False):
    if imaginary:
        (x, zero), (a, u), (b, v) = row
        assert zero == 0
        # The even part depends only on the sums, the odd part on the differences.
        even, odd = five([x, a+u, b+v, b-v, a-u], coeff)
        scale = 3
    else:
        even, odd = five([v for v, _ in row], coeff)
        scale = -1
    if reverse_sign:
        scale = -scale
    y, z = (scale*v for v in odd)
    return [even[0], even[1]+y, even[2]+z, even[2]-z, even[1]-y]


def forward(values, coeff, imaginary):
    dc, real, imag = [], [], []
    for j in range(5):
        a, b, c = (values[(10*i+6*j) % 15] for i in range(3))
        dc.append(2*(a+b+c))
        real.append(2*a-b-c)
        imag.append(b-c)
    return scalar_five(dc, coeff, imaginary), pair_five(real, imag, coeff, imaginary)


def inverse(scalar, pairs, coeff, imaginary, bad_cube=False, bad_fifth=False):
    dc = scalar_inverse(scalar, coeff, imaginary, bad_fifth)
    real, imag = zip(*pairs)
    components = pair_five(real, imag, coeff, imaginary, inverse=True)
    out = [0]*15
    for j, (u, v) in enumerate(components):
        delta = -3*v if bad_cube else 3*v
        for i, a in enumerate((dc[j]+2*u, dc[j]-u+delta, dc[j]-u-delta)):
            out[(10*i+6*j) % 15] = a
    return out


def evaluate(values, omega, eta, p):
    """Independent direct Fourier sums over the quadratic extension."""
    grid = {}
    for i in (0, 1):
        for j in range(5):
            z = mul(power(omega, i, p), power(eta, j, p), p)
            a, b = 0, 0
            for x in reversed(values):
                a, b = mul((a, b), z, p)
                a += x
            grid[i, j] = (8*a % p, 8*b % p)
    return grid


def square_terms(row, p, singletons):
    out = []
    for i, (a, b) in enumerate(row):
        u, v = a % p, b % p
        if i < singletons:
            assert v == 0
            out.append((u*u % p, 0))
        else:
            uv = u*v
            out.append((((u+v)*(u-3*v)+2*uv) % p, 2*uv % p))
    return out


def fixtures(p, rng):
    for i in range(15):
        yield [int(j == i) for j in range(15)]
    for pair in combinations(range(15), 2):
        yield [int(j in pair) for j in range(15)]
    end = p//2
    for sign in (1, -1):
        yield [sign*end]*15
    x = [end, -end, end-1, -1, -end+1]*2+[0, end, 1, -end, 3]
    for i in range(15):
        yield x[i:]+x[:i]
    for _ in range(32):
        yield [rng.randint(-end, end) for _ in range(15)]


def replay(p, rng):
    t = twist(p)
    eta = fifth_root(p)
    omega = (p//2, p//2+1)
    assert power(omega, 3, p) == (1, 0) and omega != (1, 0)
    imaginary = p % 5 == 4
    coeff = constants(eta, p)
    weights = [pow(t, i, p) for i in range(15)]
    restore = [pow(3840*x, -1, p) for x in weights]
    failures = [0, 0, 0]
    total = 0
    for inputs in fixtures(p, rng):
        values = [(x*y) % p for x, y in zip(inputs, weights)]
        scalar, pairs = forward(values, coeff, imaginary)
        grid = evaluate(values, omega, eta, p)
        for i, row in enumerate((scalar, pairs)):
            for j, (a, b) in enumerate(row):
                assert (a % p, b % p) == grid[i, j]
        recovered = inverse(scalar, pairs, coeff, imaginary)
        assert [x % p for x in recovered] == [480*x % p for x in values]
        first = square_terms(scalar, p, 1 if imaginary else 5)
        other = square_terms(pairs, p, 0)
        oracle = [0]*15
        for i, x in enumerate(inputs):
            for j, y in enumerate(inputs):
                oracle[(i+j) % 15] += x*y*(2 if i+j >= 15 else 1)
        target = [x % p for x in oracle]
        plain = inverse(first, other, coeff, imaginary)
        assert [x*y % p for x, y in zip(plain, restore)] == target
        failures[0] += [x*pow(3840, -1, p) % p for x in plain] != target
        for i in (1, 2):
            bad = inverse(first, other, coeff, imaginary, i == 1, i == 2)
            failures[i] += [x*y % p for x, y in zip(bad, restore)] != target
        total += 1
    assert total == 169 and min(failures) > 0
    return total, failures


def tariffs():
    words = 15*12*2**17
    for wide, reference in REFERENCE.items():
        free = cost(15, 17, 12, wide, "split")
        maps = 24*3*12*2**17
        assert maps*5 == 24*words
        for name, extra in (("standalone", 28*3*12*2**17), ("inverse-folded", 14*3*12*2**17),
                            ("fused", wide*15*2**17)):
            total = free+maps+extra
            print("Wide, twists, products, saving %, speedup, margin per word", wide, name, total,
                  round(100*(1-total/reference), 7), round(reference/total, 7), (reference-total)/words)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    rng = Random(202612220419)
    bank = fields()
    print("Inventory, log2 Q", bank, log2(prod(bank)))
    for p in bank:
        print("Field, mod 15, fixtures, mutations", p, p % 15, *replay(p, rng))
    tariffs()
