"""Exact Gaussian-radix square for the powered norm, with reduced end-to-end checks."""
from math import prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from grid_affine_word_twist_proof import gaussian_power, target
from grid_gaussian_orbit import center, multiply, norm
from grid_parallel_sqactual import gaussian
from grid_parallel_switch import transform


PARAMETERS = ((24, 43), (32, 7), (34, 5))
PRIMES = tuple((1 << 64)-(1 << c)+1 for c, _ in PARAMETERS)
Q0, Q1, Q2 = PRIMES
Q01 = Q0*Q1
INV0 = pow(Q0, -1, Q1)
INV01 = pow(Q01, -1, Q2)
K = 54
M = 1 << 21
FIRST = (38_570_069, 38_615_149)
LAST = (38_615_141, 38_659_981)


def roots(m):
    """lambda^m is a square root of -1 in each field."""
    assert 2 <= m <= M and m & (m-1) == 0
    for p, (_, g) in zip(PRIMES, PARAMETERS, strict=True):
        assert (p-1) % (4*m) == 0
        root = pow(g, (p-1)//(4*m), p)
        i = pow(root, m, p)
        assert i*i % p == p-1
        yield p, root, i


def channel(digits, p, root, i, *, stride=4):
    """Run both embeddings as scalar transforms using the same real twiddles."""
    m = len(digits)
    oscillator = pow(root, stride, p)
    weights = [(pow(root, j, p), pow(root, -j, p)) for j in range(m)]
    data = []
    for (a, b), (u, v) in zip(digits, weights, strict=True):
        rotated = i*(b % p) % p
        data.append(((a+rotated) % p*u % p, (a-rotated) % p*v % p))
    spectrum = transform(data, (oscillator, 0), p)
    squared = [(x*x % p, y*y % p) for x, y in spectrum]
    back = transform(squared, (pow(oscillator, -1, p), 0), p)
    scale = pow(2*m, -1, p)
    output = []
    for (x, y), (u, v) in zip(back, weights, strict=True):
        plus, minus = x*v % p, y*u % p
        output.append(((plus+minus) % p*scale % p, (minus-plus) % p*i % p*scale % p))
    return output


def conjugate_check(left, right):
    """Pack independent states for w and its conjugate into one length-2m polynomial."""
    m = len(left)
    low, high = [], []
    for (a, b), (c, d) in zip(left, right, strict=True):
        low.append((a+c, b-d))
        high.append((b+d, c-a))
    for p, root, i in roots(m):
        packed = channel(low+high, p, root, i, stride=2)
        first, second = [], []
        quarter = pow(4, -1, p)
        for (a, b), (c, d) in zip(packed[:m], packed[m:], strict=True):
            first.append(((a-d) % p*quarter % p, (b+c) % p*quarter % p))
            second.append(((a+d) % p*quarter % p, (c-b) % p*quarter % p))
        assert first == channel(left, p, root, i)
        assert second == channel(right, p, root, i)


def recover(residues, k, multiplier):
    """Mixed-radix CRT, directly split at bit k before applying the multiplier."""
    x, y, z = residues
    u = x+Q0*(((y-x) % Q1)*INV0 % Q1)
    v = ((z-u % Q2) % Q2)*INV01 % Q2
    if v > Q2//2:
        v -= Q2
    assert 0 <= u < 1 << 128 and abs(v) < 1 << 51
    power = 1 << k
    upper, lower = divmod(Q01, power)
    high, low = divmod(u, power)
    spill, low = divmod(multiplier*(low+lower*v), power)
    high = multiplier*(high+upper*v)+spill
    assert abs(high) < 1 << 127
    return high, low


def carry(parts, z, k):
    """Round the exact quotient by 2^k z using only small divisions."""
    size = norm(z)
    assert size % 2 == 1
    power = 1 << k
    conjugate = z[0], -z[1]
    (x, e), (y, f) = parts
    a, b = divmod(x, size)
    c, d = divmod(y, size)
    first = multiply((a, c), conjugate)
    t = multiply((b, d), conjugate)
    side = multiply((e, f), conjugate)
    correction = tuple(center(s+center(r, power), size)
                       for s, r in zip(t, side, strict=True))
    quotient = first[0]+correction[0], first[1]+correction[1]
    j, l = multiply(correction, z)
    remainder = ((b-j) << k)+e, ((d-l) << k)+f
    return quotient, remainder


def normalize(blocks, z, k):
    """Three simultaneous passes. A carry past the last digit is multiplied by i."""
    for iteration in range(3):
        quotients, residues = zip(*(carry(pair, z, k) for pair in blocks), strict=True)
        u, v = quotients[-1]
        incoming = ((-v, u),)+quotients[:-1]
        digits = [(a+c, b+d) for (a, b), (c, d) in zip(residues, incoming, strict=True)]
        if iteration < 2:
            blocks = [(divmod(x, 1 << k), divmod(y, 1 << k)) for x, y in digits]
    assert 16*max(map(norm, digits)) <= 9*(norm(z) << (2*k))
    return digits


def update(digits, z, k, multiplier, *, compare=False):
    """Return multiplier times the square modulo 1+i w^m for w=2^k z."""
    assert multiplier in (1, 3)
    size = norm(z) << (2*k)
    assert norm(z) % 2 and 8 <= k <= K and (4*len(digits))**2 <= size
    assert 16*max(map(norm, digits)) <= 9*size
    assert 9*size*len(digits)//16 < Q01*(1 << 51)
    fields = [channel(digits, *data) for data in roots(len(digits))]
    blocks = []
    for triples in zip(*fields, strict=True):
        real, imag = zip(*triples, strict=True)
        blocks.append((recover(real, k, multiplier), recover(imag, k, multiplier)))
    if compare:
        exact = [(0, 0)]*len(digits)
        for j, x in enumerate(digits):
            for l, y in enumerate(digits):
                a, b = multiply(x, y)
                index = j+l
                if index >= len(digits):
                    index -= len(digits)
                    a, b = -b, a
                c, d = exact[index]
                exact[index] = (c+a, d+b)
        assert [(multiplier*x, multiplier*y) for x, y in exact] == [
            tuple((high << k)+low for high, low in pair) for pair in blocks]
    return normalize(blocks, z, k)


def evaluate(digits, w):
    a, b = 0, 0
    for x, y in reversed(digits):
        a, b = multiply((a, b), w)
        a += x
        b += y
    return a, b


def divisible(delta, alpha):
    a, b = multiply(delta, (alpha[0], -alpha[1]))
    n = norm(alpha)
    return a % n == b % n == 0


def dense_controls():
    rng = Random(2310)
    a, b = map(gaussian, FIRST)
    total = 0
    for left in (a, (a[0], -a[1])):
        for right in (b, (b[0], -b[1])):
            z = multiply(left, right)
            w = z[0] << K, z[1] << K
            for m in (8, 32, 128):
                x, y = gaussian_power(*w, m)
                alpha = 1-y, x
                digits = [(rng.randrange(-(1 << 78), 1 << 78),
                           rng.randrange(-(1 << 78), 1 << 78)) for _ in range(m)]
                assert 16*max(map(norm, digits)) <= 9*norm(w)
                conjugate_check(digits, digits[::-1])
                for multiplier in (3, 1):
                    state = evaluate(digits, w)
                    s, t = multiply(state, state)
                    digits = update(digits, z, K, multiplier, compare=True)
                    u, v = evaluate(digits, w)
                    assert divisible((u-multiplier*s, v-multiplier*t), alpha)
                    total += 1
    print("Full-width reduced-length dense updates, paired checks", total, total//2)


def powers():
    cases = ((5, -8, 8, 16), (15, 4, 8, 16), (1, 4, 9, 32),
             (17, 4, 9, 16), (9, 2, 8, 16), (9, 16, 9, 16))
    count = 0
    for a, b, k, m in cases:
        z, w = (a, b), (a << k, b << k)
        x, y = gaussian_power(*w, m)
        alpha = 1-y, x
        n = norm(alpha)
        exponent = (n-1)//(4*m)
        digits = [(3, 0)]+[(0, 0)]*(m-1)
        for bit in bin(exponent)[3:]:
            digits = update(digits, z, k, 3 if bit == "1" else 1)
            count += 1
        u, v = evaluate(digits, w)
        assert divisible((u-pow(3, exponent, n), v), alpha)
        index, unit = target(a, b, k, m)
        expected = [(0, 0)]*m
        expected[index] = unit
        assert (digits == expected) == bool(fmpz(n).is_prime())
        print("Bits, target, accepted", n.bit_length(), (index, unit), digits == expected)
    print("End-to-end updates", count)


def production():
    assert all(fmpz(p).is_prime() for p in PRIMES)
    assert prod(PRIMES) > 1 << 191
    print("Field, primitive 4m-th root, image of i", list(roots(M)))
    z = multiply(*map(gaussian, LAST))
    w = z[0] << K, z[1] << K
    limit = 9*M*norm(w)//16
    assert limit < 1 << 179 and limit//Q01+1 < 1 << 51
    assert 3*limit < 1 << (127+K)
    # The final unwrapped coefficient of a repeated digit is m times its square.
    d = 3*w[0]//4, 3*w[1]//4
    extremal = multiply(d, d)
    for value in (-limit, -1, 0, 1, limit, *(M*u for u in extremal)):
        for multiplier in (1, 3):
            high, low = recover([value % p for p in PRIMES], K, multiplier)
            assert (high << K)+low == multiplier*value
    rng = Random(54)
    for _ in range(4096):
        x, y = [rng.randrange(-3*limit, 3*limit+1) for _ in range(2)]
        parts = divmod(x, 1 << K), divmod(y, 1 << K)
        q, r = carry(parts, z, K)
        numerator = multiply((x, y), (w[0], -w[1]))
        assert q == tuple(center(t, norm(w)) for t in numerator)
        a, b = multiply(q, w)
        assert r == (x-a, y-b) and 2*norm(r) <= norm(w)
    print("Bound bits, high-part bits, nearest-quotient comparisons",
          limit.bit_length(), (3*limit >> K).bit_length(), 4096)
    for ends in (FIRST, LAST):
        base = arb(prod(ends) << (2*K))
        bits = M*base.log()/arb(2).log()
        assert (bits-arb("1e-12")).floor() == (bits+arb("1e-12")).floor()
        steps = int(bits.floor().unique_fmpz())-23
        time = steps*32*6*M/320e9
        print("Prime pair, squarings, reference days, tests/year", ends, steps,
              time/86400, int(365.25*86400/time))
    print("Transform entries per direction, radix-two butterflies per square", 6*M, 6*M*21)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    production()
    dense_controls()
    powers()
    print("CPU seconds", round(process_time()-started, 3))
