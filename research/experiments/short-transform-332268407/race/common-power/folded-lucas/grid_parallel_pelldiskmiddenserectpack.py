"""Bounded replay of a single weighted Euler/theta coefficient for the smooth grid."""

from itertools import combinations
from math import isqrt
from random import Random

from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx

ctx.threads = 1
ctx.prec = 128
SIDE = 8192
COUNT = SIDE**2
LOW_BITS = 97
CHECK_BITS = 256 - LOW_BITS


def binary_field(taps):
    modulus = fmpz_mod_poly_ctx(2)([int(i in taps) for i in range(taps[0] + 1)])
    assert modulus.is_irreducible()
    return fq_default_ctx(modulus=modulus, fq_type="FQ_NMOD")


SMALL = binary_field((3, 1, 0))
ADDRESS = binary_field((32, 7, 3, 2, 0))
WEIGHT = binary_field((256, 10, 5, 2, 0))
POLY = fq_default_poly_ctx(ADDRESS)
X = POLY.gen()


def element(field, bits):
    assert 0 <= bits < field.order()
    return field([(bits >> i) & 1 for i in range(field.degree())])


def integer(value):
    return sum(int(bit) << i for i, bit in enumerate(value.to_list()))


def bounds():
    a = 166096406 + 4 * (SIDE - 1)
    b = 104795165 + 4 * (SIDE - 1)
    log_k = a - 2 + (b - 1) * arb(3).log() / arb(2).log()
    log_n_minus_one = log_k + arb(12).log() / arb(2).log()
    e = 332277505
    assert e % 256 == 1 and e - 3 < log_k < e - 2
    assert 332277506 < log_n_minus_one < 332277506.5
    digits = (166138754 + 79) // 80
    assert COUNT * digits * (2**80 - 1) < 2 ** (256 - 129)
    assert COUNT * 2**LOW_BITS == 2 ** (256 - 133)
    print("log2(K)", log_k, "log2(12K)", log_n_minus_one)
    print(
        "index bits",
        e * 256,
        "weight digits",
        digits,
        "seed bytes incl. checksum",
        (digits + 1) * 32,
    )


def digit_weight(x, seeds, width):
    result = seeds[0] ** 0
    mask = (1 << width) - 1
    for seed in seeds:
        result *= seed ** (x & mask)
        x >>= width
    assert x == 0
    return result


def extra_pairs(u):
    """Check the norm equation directly, independently of the unary series."""
    n = 12 * u**2 + 1
    for x in range(2, isqrt(n) + 1):
        square, rem = divmod(n - x**2, 3)
        if not rem and square > 0 and isqrt(square) ** 2 == square:
            yield x


def toy_series(k_max, seeds):
    left = {}
    for m in range(-isqrt(k_max), isqrt(k_max) + 1):
        exponent = m * (3 * m - 1)
        if 0 < exponent <= k_max:
            left[exponent] = digit_weight(abs(6 * m - 1), seeds, 2)
    product = {}
    for exponent, weight in left.items():
        for v in range(1, isqrt(k_max) + 1):
            degree = exponent + v**2
            product[degree] = product.get(degree, SMALL.zero()) + weight
    return {k: value for k, value in product.items() if value != 0}


def toy_convolution(rng):
    # Multiply the first two blocks, then read the third block by ordinary
    # coefficient convolution at each shifted target. No norm shortcut here.
    us = [1, 4, 6, 9, 16]
    radix = 2**10
    w = 1 + radix + radix**2
    target = radix**3 - 1
    tags = [element(SMALL, index + 1) for index in range(len(us))]
    checks = false_zeros = 0
    for _ in range(16):
        seeds = [element(SMALL, rng.getrandbits(3)) for _ in range(3)]
        series = toy_series(max(us) ** 2, seeds)
        first_two = {}
        for a, va in series.items():
            for b, vb in series.items():
                degree = a + radix * b
                first_two[degree] = first_two.get(degree, SMALL.zero()) + va * vb**radix
        values = []
        expected = []
        for u in us:
            shift = (radix - 1 - u**2) * w
            degree = target - shift
            value = SMALL(int(degree >= 0 and degree % w == 0))
            for c, vc in series.items():
                value += first_two.get(degree - radix**2 * c, SMALL.zero()) * vc ** (
                    radix**2
                )
            norm_sum = SMALL.zero()
            for x in extra_pairs(u):
                norm_sum += digit_weight(x, seeds, 2)
            assert value == 1 + norm_sum**7
            prime = bool(fmpz(12 * u**2 + 1).is_prime())
            assert not prime or value == 1
            false_zeros += int(not prime and value == 1)
            values.append(value)
            expected.append(SMALL(int(norm_sum == 0)))
        for mask in range(1, 1 << len(us)):
            direct = SMALL.zero()
            reference = SMALL.zero()
            for i, tag in enumerate(tags):
                if mask & (1 << i):
                    direct += tag * values[i]
                    reference += tag * expected[i]
            assert direct == reference
            checks += 1
    print(
        "GF(8) masked coefficients",
        checks,
        "composite zeros among 32 controls",
        false_zeros,
    )


def tag(address, rho):
    x = element(ADDRESS, address)
    checksum = integer(rho**address) & ((1 << CHECK_BITS) - 1)
    return (
        1
        | (address << 1)
        | (integer(x**3) << 33)
        | (integer(x**5) << 65)
        | (checksum << LOW_BITS)
    )


def packed(addresses, rho):
    word = 0
    for address in addresses:
        word ^= tag(address, rho)
    return word


def roots(locator):
    """Separate at most three addresses by binary trace coordinates."""
    active = [POLY.one()]
    for i in range(32):
        term = X * (ADDRESS.gen() ** i)
        trace = term
        for _ in range(31):
            term = term.pow_mod(2, locator)
            trace += term
        parts = []
        for residue in active:
            branch = residue * trace % locator
            parts.extend(f for f in (branch, residue + branch) if f != 0)
        if len(parts) > locator.degree():
            return None
        active = parts
        if len(active) == locator.degree():
            addresses = []
            for residue in active:
                shifted = X * residue % locator
                j = residue.degree()
                root = shifted[j] / residue[j]
                if shifted != residue * root:
                    return None
                addresses.append(integer(root))
            return sorted(addresses)
    return None


def decode(word, rho):
    s, p3, p5 = [
        element(ADDRESS, (word >> shift) & 0xFFFFFFFF) for shift in (1, 33, 65)
    ]
    delta = p3 + s**3
    if word & 1:
        if delta == 0:
            result = [integer(s)]
        else:
            e2 = (p5 + p3 * s**2) / delta
            result = roots(X**3 + X**2 * s + X * e2 + (delta + s * e2))
    elif s == 0:
        result = []
    else:
        result = roots(X**2 + X * s + delta / s)
    if (
        result is None
        or len(result) != len(set(result))
        or any(a >= COUNT for a in result)
    ):
        return None
    return result if packed(result, rho) == word else None


def synthetic(rho):
    addresses = [0, 1, 8191, 8192, COUNT // 2, COUNT - 1]
    checks = 0
    for count in range(4):
        for selected in combinations(addresses, count):
            assert decode(packed(selected, rho), rho) == list(selected)
            checks += 1
    collision = packed(range(8), rho)
    assert collision % 2**LOW_BITS == 0
    assert collision and decode(collision, rho) is None
    print("small sets decoded", checks, "eight-hit low-payload collision caught")


def panels(rng, rho):
    seeds = [element(WEIGHT, rng.getrandbits(256)) for _ in range(8)]
    totals = hits = orders = masks = 0
    for start, width, height in [(1, 4, 4), (6, 5, 3), (36, 5, 3)]:
        records = []
        for j in range(height):
            for i in range(width):
                address = i + SIDE * j
                u = start * 4**i * 9**j
                n = 1 + 12 * u**2
                assert n % 5 == 3
                prime = bool(fmpz(n).is_prime())
                if u % 6 == 0:
                    z = pow(5, (n - 1) // 6, n)
                    assert prime == ((z**2 - z + 1) % n == 0)
                    orders += 1
                xs = list(extra_pairs(u))
                assert prime == (not xs)
                coefficient = WEIGHT.zero()
                for x in xs:
                    coefficient += digit_weight(x, seeds, 3)
                hit = 1 + coefficient ** (2**256 - 1)
                assert hit == int(prime)
                if u == 11664:
                    assert n == 7**2 * 33318097 and len(xs) == 2 and hit == 0
                records.append(
                    (address, prime, element(WEIGHT, tag(address, rho)) * hit)
                )
                totals += 1
                hits += int(prime)
        for mask in [2 ** len(records) - 1] + [
            rng.getrandbits(len(records)) for _ in range(32)
        ]:
            selected = [record for i, record in enumerate(records) if mask & (1 << i)]
            expected = [a for a, prime, _ in selected if prime]
            word = sum((value for _, _, value in selected), WEIGHT.zero())
            assert integer(word) == packed(expected, rho)
            assert decode(integer(word), rho) == (
                expected if len(expected) <= 3 else None
            )
            masks += 1
    print(
        "GF(2^256) labels",
        totals,
        "primes",
        hits,
        "order checks",
        orders,
        "masks",
        masks,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    replay = Random(332277505)
    bounds()
    toy_convolution(replay)
    reference_rho = element(WEIGHT, replay.getrandbits(256))
    synthetic(reference_rho)
    panels(replay, reference_rho)
