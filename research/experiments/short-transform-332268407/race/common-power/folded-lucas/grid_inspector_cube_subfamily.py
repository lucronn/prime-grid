"""A Mersenne order test on ordinary two-square points and a six-hit batch word."""

import resource
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz, fq_default_poly_ctx

from grid_inspector_prune import prime_list
from grid_inspector_union import ARCHIVE, VARIABLE, P
from grid_parallel_pelldiskmiddenserectpack import SMALL, binary_field, element, integer

ADDRESS = binary_field((27, 5, 2, 1, 0))
OUTPUT = binary_field((177, 8, 0))
POLY = fq_default_poly_ctx(ADDRESS)
WIDTH = 27
CAPACITY = 6
SIZE = 6_125_494


def order_bin(x, prime):
    """Only the signed horizontal coordinate enters this mask."""
    real = x % prime
    for j in range(prime.bit_length() + 1):
        if real == 1:
            return j
        real = (2 * real * real - 1) % prime
    return 0  # No norm-one point exists with this coordinate.


def check_bin(x, y, prime):
    # Independently square the two Gaussian coordinates.
    a, b = x % prime, y % prime
    j = 0
    while (a, b) != (1, 0):
        assert j < prime.bit_length()
        a, b = (a * a - b * b) % prime, 2 * a * b % prime
        j += 1
    assert j == order_bin(x, prime)
    return j


def points(height):
    label = 1 + height * height
    for x in range(1 - 8 * (height // 8), height + 1, 8):
        y = isqrt(label - x * x)
        if x * x + y * y == label:
            yield x, y


def check(prime, height, pairs):
    label = 1 + height**2
    assert len(set(pairs)) == len(pairs)
    bins = 0
    for x, y in pairs:
        assert y > 0 and x % 8 == 1 and y % 4 == 0 and x * x + y * y == label
        bins ^= 1 << check_bin(x, y, prime)
    if height < prime**3:
        assert (len(pairs) % 2 == 1 and bins < 4) == bool(fmpz(label).is_prime())
        if len(pairs) % 2 == 1:
            # The central pair is the scaled representation of the odd prime.
            x, y = max(pairs, key=lambda z: gcd(*z))
            assert fmpz(label // gcd(x, y) ** 2).is_prime()
            assert bins.bit_length() - 1 == order_bin(x, prime)
    return bins


def controls():
    total = primes = extras = 0
    highest = set()
    for p in (3, 7, 31, 127):
        for t in range(1, min(p * p // 4, 256) + 1):
            y = 4 * p * t
            pairs = list(points(y))
            bins = check(p, y, pairs)
            total += 1
            primes += len(pairs) == 1
            if len(pairs) > 1 and len(pairs) % 2:
                extras += 1
                highest.add(bins.bit_length() - 1)
    print(
        "Direct circles, primes, parity impostors, highest bins",
        total,
        primes,
        extras,
        sorted(highest),
    )


def rotate(height, a, b, e):
    """Enumerate all conjugate pairs for N=(a²+b²)^e times a distinct prime."""
    q = a * a + b * b
    p, rem = divmod(1 + height**2, q**e)
    assert not rem and p != q and fmpz(q).is_prime() and fmpz(p).is_prime()
    if (a + b * height) % q:
        b = -b
    c, d = a * a - b * b, 2 * a * b
    x, y = 1, height
    pairs = [(x, y)]
    for _ in range(e):
        old_x = x
        x, nx = divmod(c * x + d * y, q)
        y, ny = divmod(c * y - d * old_x, q)
        assert nx == ny == 0
        pairs.append((x, abs(y)))
    return pairs


def power_controls():
    for s, t, a, b, e in (
        (17, 138, 1, 4, 2),
        (19, 674, 1, 4, 2),
        (127, 8 * 49_514_499_517, 5, 4, 6),
    ):
        prime = (1 << s) - 1
        height = (prime * t) ** 2
        assert height < prime**3 and fmpz(prime).is_prime()
        pairs = rotate(height, a, b, e)
        bins = check(prime, height, pairs)
        assert bins >= 4
        print(
            "Square case",
            s,
            (1 + height**2).bit_length(),
            len(pairs),
            [j for j in range(s + 1) if bins >> j & 1],
        )
    y = 131_941_241_480
    pairs = rotate(y, 1, 124, 2)
    assert y % 31 == 0 and y > 31**3
    assert check(31, y, pairs) == 1 and len(pairs) == 3
    print("Outside size hypothesis", y, pairs)


def tag(address):
    a = element(ADDRESS, address)
    word = 1
    for k in range(CAPACITY):
        word |= integer(a ** (2 * k + 1)) << (1 + k * WIDTH)
    return word


def encode(addresses):
    word = 0
    for address in addresses:
        word ^= tag(address)
    return word


def coefficients(moments, r):
    """Solve the leading Hankel system for a monic locator."""
    matrix = [moments[i : i + r + 1] for i in range(r)]
    for col in range(r):
        pivot = next((i for i in range(col, r) if matrix[i][col] != 0), None)
        if pivot is None:
            return None
        matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
        scale = matrix[col][col].inverse()
        matrix[col] = [x * scale for x in matrix[col]]
        for i in range(r):
            if i != col:
                a = matrix[i][col]
                matrix[i] = [
                    x - a * y for x, y in zip(matrix[i], matrix[col], strict=True)
                ]
    return [row[-1] for row in matrix] + [ADDRESS.one()]


def decode(word):
    if not word:
        return []
    moments = [ADDRESS(word & 1)]
    for j in range(1, 2 * CAPACITY):
        if j % 2:
            bits = word >> (1 + WIDTH * (j // 2))
            moments.append(element(ADDRESS, bits & ((1 << WIDTH) - 1)))
        else:
            moments.append(moments[j // 2] ** 2)
    for r in range(CAPACITY, 0, -1):
        coeff = coefficients(moments, r)
        if coeff is None:
            continue
        roots = sorted(integer(x) for x, _ in POLY(coeff).roots())
        if len(roots) == r and encode(roots) == word:
            return roots
        return None
    return None


def weighted_series(p, k, seed, field):
    left = {}
    bound = isqrt(k)
    for u in range(-bound, bound + 1):
        index = u + 4 * u * u
        if index <= k:
            j = order_bin(1 + 8 * u, p)
            left[index] = field.one() + (seed ** (j - 1) if j >= 2 else field.zero())
    return left, [v * v for v in range(1, bound + 1)]


def tiny_product():
    # Multiply two complete sparse polynomial blocks. Read the third by convolution.
    radii = (3, 6)
    k = 36
    radix = 128
    stride = 1 + radix + radix**2
    checks = errors = 0
    for seed_bits in range(8):
        seed = element(SMALL, seed_bits)
        left, right = weighted_series(3, k, seed, SMALL)
        f = {j: SMALL.one() for j in range(k + 1)}
        for degree, weight in left.items():
            for square in right:
                f[degree + square] = f.get(degree + square, SMALL.zero()) + weight
        binary = {
            i + radix * j: a * b**radix for i, a in f.items() for j, b in f.items()
        }
        flags = []
        for n in radii:
            shift = (radix - 1 - n * n) * stride
            target = radix**3 - 1 - shift
            got = SMALL.one()
            for j, a in f.items():
                got += binary.get(target - radix**2 * j, SMALL.zero()) * a ** (radix**2)
            bins = check(3, 4 * n, list(points(4 * n)))
            expected = SMALL((bins.bit_count() + 1) % 2)
            if bins & 4:
                expected += seed
            assert got == int(expected == 0)
            assert not fmpz(1 + 16 * n * n).is_prime() or got == 1
            errors += int(got == 1 and not fmpz(1 + 16 * n * n).is_prime())
            flags.append(got)
        for mask in (1, 2, 3):
            answer = SMALL.zero()
            reference = 0
            for i, flag in enumerate(flags):
                if mask >> i & 1:
                    answer += flag * element(SMALL, i + 1)
                    if i == 1 or seed_bits == 1:
                        reference ^= i + 1
            assert integer(answer) == reference
            checks += 1
    assert errors == 1
    print("Tiny masked products, composite passes", checks, errors)


def readout():
    seed = element(OUTPUT, Random(17).getrandbits(177))
    total = 0
    marked = []
    for p, count in ((7, 12), (31, 38)):
        left, right = weighted_series(p, (count * p) ** 2, seed, OUTPUT)
        batch = OUTPUT.zero()
        truth = []
        for i in range(1, count + 1):
            n = p * i
            coefficient = OUTPUT.one()
            for square in right:
                if n * n - square in left:
                    coefficient += left[n * n - square]
            indicator = 1 + coefficient ** (2**177 - 1)
            a = (i * 6519173 + p) % (1 << WIDTH)
            batch += element(OUTPUT, tag(a)) * indicator
            if fmpz(1 + 16 * n * n).is_prime():
                truth.append(a)
            total += 1
        assert integer(batch) == encode(truth)
        assert decode(integer(batch)) == sorted(truth)
        marked.append(len(truth))
    print("Full-width reduced labels, prime counts", total, marked)


def decode_controls():
    rng = Random(1024)
    for i in range(70):
        hits = rng.sample(range(1 << WIDTH), i % 7)
        if i % 7 and i < 7:
            hits[0] = 0
        word = encode(hits)
        # Independent evaluation of the packed bits by field-valued addition.
        reference = len(hits) % 2
        for k in range(CAPACITY):
            total = ADDRESS.zero()
            for h in hits:
                total += element(ADDRESS, h) ** (2 * k + 1)
            reference += integer(total) << (1 + WIDTH * k)
        assert reference == word and decode(word) == sorted(hits)
    assert encode(range(16)) == 0
    assert decode(encode(range(6, 16))) == list(range(6))
    print("Six-hit controls", 70, "checked cancellation and alias")


def estimate():
    assert 12 + 4 * (sum(ARCHIVE) + prod(VARIABLE).bit_length()) == 332_436_920
    assert P == 82_589_933 and 166_218_460 < 3 * (P - 1)
    assert WIDTH * CAPACITY + 1 == 163 <= OUTPUT.degree() == 177
    assert gcd(332436917, 177) == 1 and 332436917 * 177 == 58_841_334_309
    assert SIZE * (P - 1) < 2**49
    r = prod(arb(p) / (p - 1) for p in prime_list(2_279_161)) / (
        332_436_920 * arb(2).log()
    )
    for n in (SIZE - 1, SIZE):
        mass = (1 - r) ** n
        success = arb(0)
        for h in range(1, 7):
            mass *= r * (n + 1 - h) / ((1 - r) * h)
            success += mass
        if n == SIZE:
            assert success - arb(2) ** (-128) > arb(1) / 2
        else:
            assert success < arb(1) / 2
        print("Modeled 1-6 mark probability", n, success.str(16))


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    ctx.threads = 1
    ctx.prec = 120
    start = process_time()
    controls()
    power_controls()
    tiny_product()
    readout()
    decode_controls()
    estimate()
    print("CPU seconds", process_time() - start)
