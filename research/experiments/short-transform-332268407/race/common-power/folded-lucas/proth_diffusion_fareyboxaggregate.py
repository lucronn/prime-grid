"""Complete a signed box under the two nonreal cube-root rotations."""

from collections import Counter
from itertools import product
from math import gcd, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz, fmpz_poly


Y = 1 << 31
E = 4
L = 2
K = (E+1)*L**5
FIRST = 3073


def quadratic_square(pair):
    """Square a+bw where w^2+w+1=0."""
    a, b = pair
    return a*a-b*b, 2*a*b-b*b


def norm(pair):
    a, b = pair
    return a*a-a*b+b*b


def terms(extended):
    """One representative per sign in the even and odd digit blocks."""
    small = range(1-L, L)
    even = [(i, j, k) for i, j, k in product(range(-E, E+1), small, small)
            if (k, j, i) > (0, 0, 0)]
    odd = [v for v in product(small, repeat=3) if v[::-1] > (0, 0, 0)]
    if not extended:
        left = [i+j*Y**2+k*Y**4 for i, j, k in even]
        right = [i*Y+j*Y**3+k*Y**5 for i, j, k in odd]
        yield from left
        yield from right
        for u, v in product((a*a for a in left), (a*a for a in right)):
            yield abs(u-v)
        return
    left = [(i-j*Y**2, k*Y**4-j*Y**2) for i, j, k in even]
    right = [(j*Y**3-k*Y**5, i*Y-k*Y**5) for i, j, k in odd]
    yield from map(norm, left)
    yield from map(norm, right)
    for u, v in product(map(quadratic_square, left), map(quadratic_square, right)):
        yield norm((u[0]-v[0], u[1]-v[1]))


def batch(inputs, extended):
    """Share all integer factors across labels with this radix."""
    modulus = prod(n for _, _, n in inputs)
    values = list(map(fmpz, terms(extended)))
    length = len(values)
    while len(values) > 1:
        if len(values) % 2:
            values.append(fmpz(1))
        values = [a*b % modulus for a, b in zip(values[::2], values[1::2])]
    common = values[0].gcd(modulus)
    return length, values[0], [int(n.gcd(common)) for i, d, n in inputs]


def sample():
    wheel = fmpz.primorial_ui(K-1)
    result = []
    i = 0
    while len(result) < 128:
        d = 928*(FIRST+6*i)**2
        n = fmpz(1+d*Y**6)
        if n.gcd(wheel) == 1:
            assert d**5*(6*E)**6 < n
            result.append((i, d, n))
        i += 1
    return result


def expanded():
    """All distinct positive differences, without pairing even and odd blocks."""
    for c in product(range(-E, E+1), *([range(1-L, L)]*5)):
        value = sum(t*Y**j for j, t in enumerate(c))
        if value > 0:
            multiplicity = (E+1-abs(c[0]))*prod(L-abs(t) for t in c[1:])
            yield fmpz_poly(list(c)), value, multiplicity


def universal_control(rows):
    """Create paired CRT labels giving identical symbols and opposite decisions."""
    a = 928*Y**6
    diff = prod(fmpz(v) for _, v, _ in rows)
    q = fmpz(1)
    for _, value, _ in rows:
        u = value//(value & -value)
        while u % 3 == 0:
            u //= 3
        q *= u
    base = q if q % 6 == 1 else 5*q
    assert base % 6 == 1 and (a*base*base+1).gcd(diff) == 1
    x = fmpz_poly([0, 1])
    probes = [1+x, 3*x**0, 3*x*x+2*x-7, x**3+7*x*x-3, 12*(x+1)]
    modulus = 6
    bits = 0
    for probe in probes:
        result = int((1+a*x**2).resultant(probe))
        reduced = (a**(probe.degree()//2)*probe) % (1+a*x**2)
        u, v = int(reduced[0]), int(reduced[1])
        assert a*u*u+v*v == result*(a if probe.degree() % 2 == 0 else 1)
        modulus *= result
        w = abs(u+v*int(base))//gcd(u, v)
        bits = max(bits, (w & -w).bit_length()+2)
    modulus <<= bits

    def signs(s):
        return [int(probe(s).jacobi(1+a*s*s)) for probe in probes]

    initial = signs(base)
    checked = 0
    for p in range(5, K, 2):
        if not fmpz(p).is_prime() or pow(-58, (p-1)//2, p) != 1 or modulus % p == 0:
            continue
        t = int(fmpz(-pow(a, -1, p) % p).sqrtmod(p))
        s = base+modulus*((t-int(base % p))*pow(modulus, -1, p) % p)
        n = 1+a*s*s
        assert s % 6 == 1 and n % p == 0 and diff % p == 0 and signs(s) == initial
        checked += 1
    print("Same-sign CRT pairs and transcript", checked, initial)


def verify(inputs, scalar, extension, direct, rotated):
    rows = list(expanded())
    assert len(rows) == ((2*E+1)*(2*L-1)**5-1)//2
    x = fmpz_poly([0, 1])
    for k in (3, 4):
        assert any(z(k) == 0 for z, _, _ in rows)
        assert all(z % (x*x+k*x+k*k) for z, _, _ in rows)
    odd = [v for _, v, w in rows if w % 2]
    parity = prod(fmpz(v) for v in odd)
    counts = Counter()
    dropped = 0
    witnesses = []
    selected = set(range(8))
    exponent = sum(z.degree() for z, v, w in rows)
    for j, ((i, d, n), g, h) in enumerate(zip(inputs, direct, rotated)):
        counts[g > 1, h > 1] += 1
        if g > 1 and parity.gcd(n) == 1:
            dropped += 1
        if h > 1 and g == 1:
            assert fmpz(h).is_prime() and h % 3 == 1
            omega = (int(fmpz(h-3).sqrtmod(h))-1)*pow(2, -1, h) % h
            coeff = next(z for z, value, w in rows if
                         z(Y*omega % h) % h == 0 or z(Y*omega**2 % h) % h == 0)
            witnesses.append((i, h, str(coeff)))
            selected.add(j)
    for j in sorted(selected):
        i, d, n = inputs[j]
        f = 1+d*x**6
        result = fmpz(1)
        direct_product = fmpz(1)
        for z, value, multiplicity in rows:
            r = f.resultant(z)
            assert 0 < r < n
            result = result*r % n
            direct_product = direct_product*value % n
        assert direct_product.gcd(n) == direct[j]
        assert (direct_product**2-(scalar % n)**2) % n == 0
        sign = (-1)**(((2*L-1)**3-1)//2)
        assert (result-sign*pow(d, exponent, int(n))*(scalar*extension % n)**2) % n == 0
        assert result.jacobi(n) == int(direct[j] == rotated[j] == 1)
    print("Support, odd triangular multiplicity, misses after parity", len(rows), len(odd), dropped)
    print("Ordinary/extra counts, extra witnesses", counts, witnesses)
    print("Independent sextic resultants", len(selected)*len(rows))
    universal_control(rows)


def timed(function):
    timings = []
    for _ in range(7):
        start = process_time()
        result = function()
        timings.append(process_time()-start)
    return result, round(1000*median(timings), 4)


def trial(inputs):
    cutoff = ((2*E+1)*(2*L-1)**5-1)//2
    wheel = fmpz.primorial_ui(cutoff)
    return [n.gcd(wheel) != 1 for i, d, n in inputs]


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    inputs, setup_time = timed(sample)
    (length, scalar, direct), direct_time = timed(lambda: batch(inputs, False))
    (length2, extension, rotated), rotation_time = timed(lambda: batch(inputs, True))
    shallow, trial_time = timed(lambda: trial(inputs))
    proven, proof_time = timed(lambda: [pow(fmpz(3), (n-1)//2, n) == n-1 for i, d, n in inputs])
    assert all(not flag or g == h == 1 for flag, g, h in zip(proven, direct, rotated))
    print("Last raw index, ordinary/rotated lengths", inputs[-1][0], length, length2)
    print("Trial hits through support size, completed hits beyond trial",
          sum(shallow), sum(not z and (g > 1 or h > 1) for z, g, h in zip(shallow, direct, rotated)))
    print("Proth primes and CPU milliseconds setup, ordinary, extra, trial, Proth",
          sum(proven), setup_time, direct_time, rotation_time, trial_time, proof_time)
    verify(inputs, scalar, extension, direct, rotated)
    print("Total CPU seconds", round(process_time()-start, 6))
