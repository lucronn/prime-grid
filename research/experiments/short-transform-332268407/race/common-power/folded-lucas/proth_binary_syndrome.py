"""Replay two parity lookups, the candidate decoder, and the period bound."""

from fractions import Fraction
from math import comb, gcd, isqrt, lcm
from random import Random

from flint import fmpz, nmod_poly

from proth_binary_aligned import odd_lcm
from proth_binary_phase import first_odd_x

BITS = 23
MASK = (1 << BITS) - 1
REDUCTION = (1 << BITS) | (1 << 5) | 1


def multiply(a, b):
    product = 0
    while b:
        if b & 1:
            product ^= a
        a <<= 1
        if a > MASK:
            a ^= REDUCTION
        b >>= 1
    return product


def cube(x):
    return multiply(x, multiply(x, x))


def tag(i):
    assert 1 <= i <= MASK
    return i | (cube(i) << BITS)


def inverse(x):
    assert x
    value = x
    for _ in range(BITS-2):
        value = multiply(multiply(value, value), x)
    result = multiply(value, value)
    assert multiply(result, x) == 1
    return result


def decode(word):
    if not word:
        return ()
    total = word & MASK
    if not total:
        return None
    third = word >> BITS
    if third == cube(total):
        return (total,)
    # z^2+z = (x^3+y^3)/(x+y)^3 + 1 with z = x/(x+y).
    rhs = multiply(third, inverse(cube(total))) ^ 1
    z = rhs
    for _ in range((BITS-1)//2):
        z = multiply(z, z)
        z = multiply(z, z) ^ rhs
    if multiply(z, z) ^ z != rhs:
        return None
    first = multiply(z, total)
    return tuple(sorted((first, first ^ total)))


def check_decoder():
    poly = nmod_poly([1, 0, 0, 0, 0, 1] + [0]*17 + [1], 2)
    assert poly.factor() == (1, [(poly, 1)])
    random = Random(20261218)
    pairs = [(a, b) for a in range(1, 65) for b in range(a+1, 66)]
    pairs += [tuple(sorted(random.sample(range(1, MASK+1), 2))) for _ in range(256)]
    assert decode(0) == () and decode(tag(MASK)) == (MASK,)
    synthetic = tag(6_000_000) ^ tag(MASK)
    assert synthetic == 21_949_885_739_647
    assert decode(synthetic) == (6_000_000, MASK)
    for a, b in pairs:
        assert decode(tag(a)) == (a,)
        assert decode(tag(a) ^ tag(b)) == (a, b)
        x = nmod_poly([(a >> j) & 1 for j in range(BITS)], 2)
        cubed = (x**3) % poly
        assert cube(a) == sum(int(t) << j for j, t in enumerate(cubed.coeffs()))
    print("Decoder pairs and FLINT cube checks:", len(pairs))


def split_lcm(limit):
    """Product tree for the maximum powers of split primes through limit."""
    flags = bytearray(b"\1") * (limit+1)
    for p in range(2, isqrt(limit)+1):
        if flags[p]:
            flags[p*p::p] = bytes((limit-p*p)//p+1)
    powers = []
    for p in range(5, limit+1, 4):
        if flags[p]:
            power = p
            while power*p <= limit:
                power *= p
            powers.append(fmpz(power))
    count = len(powers)
    while len(powers) > 1:
        if len(powers) % 2:
            powers.append(fmpz(1))
        powers = [a*b for a, b in zip(powers[::2], powers[1::2])]
    return count, powers[0]


def full_size():
    m, k, limit = 125_000_000, 41_096_440, 10_000_000
    height = 2*(m+k-1)
    scale = 332_192_946
    width = 32
    assert (height, scale-height) == (332_192_878, 68)
    assert (64090*odd_lcm(limit)**2).bit_length() == 28_849_657
    gap = k-28_849_657
    assert gap == 12_246_783
    assert (2*200_000_000)**2 < 2**58
    assert height//2 > gap+2 and height-58 > gap
    count, multiplier = split_lcm(limit)
    assert count == 332_180 and multiplier.bit_length() == 7_210_244
    # Bound error from replacing each d_s by 2^height.
    assert gap-3-multiplier.bit_length()-68 > 5_000_000
    assert height-multiplier.bit_length() > 5_000_000
    q = (175 << 88) + 1
    u = 31_415_926_535_897_932_384_626_433_832
    assert q > 2**95 and pow(3, (q-1)//2, q) == q-1
    assert multiplier % q == 1_760_525_903_945_040_216_210_553_630
    residue = (int(multiplier % q)*u << (scale-height)) % q
    assert residue == 41_765_647_329_390_379_185_493_668_142
    offset, tail = divmod(residue << width, q)
    assert offset == 3_312_084_521 and q < 8*tail < 7*q
    print("Split primes, multiplier bits, offset, target word:",
          count, multiplier.bit_length(), offset, 2**width-1-offset)


def bounds():
    # The compact Fourier estimate applies with any fixed unit numerator.
    low = 1 << 95
    high = 2*low
    assert (Fraction(high, 96) - Fraction(125506*low, 100000*95)) > 4*10**26*Fraction(694, 1000)
    divisors = (332_192_946+96)//95
    bias = 70*(Fraction(70*divisors, 4*10**26) + Fraction(1, 1 << 65)) + Fraction(2, low-1)
    delta = Fraction(1, 1 << 32)
    padding = delta/128
    depth = 1 << 46
    loss = 1/(2*depth*padding)
    error = 2*(delta + padding)*(1 + 2*depth*bias)/(1 - loss)
    assert error < Fraction(4742, 10**13)
    guard = Fraction(3, 4)-Fraction(2, low-1)
    false = MASK*error/guard

    count, rate, limit = MASK, Fraction(12, 10**8), 10**7
    lower = Fraction()
    for j in range(1, 8):
        pairs = comb(j, 2)
        sign = (-1)**(j-1)*(j-pairs)
        lo = 1-Fraction(5*pairs, limit)
        hi = Fraction(limit, limit-2)**(2*pairs)
        lower += sign*comb(count, j)*rate**j*(lo if sign > 0 else hi)
    assert lower-false > Fraction(5472, 10000)
    print("Modeled one or two, false hit bound, adjusted:")
    print(*(float(v) for v in (lower, false, lower-false)))
    for h in range(64):
        estimate = sum((-1)**(j-1)*(j-comb(j, 2))*comb(h, j) for j in range(1, 8))
        assert estimate <= int(h in (1, 2))
        if h > 7:
            assert estimate == h*comb(h-2, 6) - comb(h, 2)*comb(h-3, 5)


def parity_word(numerator, denominators):
    word = 0
    for i, d in enumerate(denominators, 1):
        if (numerator // d) & 1:
            word ^= tag(i)
    return word


def interval_word(value, spacing, offset, denominators):
    return (parity_word(value+offset*spacing, denominators)
            ^ parity_word(value+(offset+1)*spacing, denominators))


def odd_part(value):
    return value // (value & -value)


def control(m, x, slopes, width, scale, multiplier, base, certify_period=False):
    w = 1 + (x << (m-2))
    e = w*(w-1)
    d = [(2*w-1)**2 + 4*s*s for s in slopes]
    a = [1+4*s*s for s in slopes]
    n = [v//u for v, u in zip(d, a)]
    assert all(w % u == multiplier % u == 0 and x*x+u < 1 << (m-1) for u in a)
    assert all(gcd(v, multiplier) == 1 for v in n)
    truth = tuple(i for i, v in enumerate(n, 1) if fmpz(v).is_prime())
    truth_word = 0
    for i in truth:
        truth_word ^= tag(i)
    modulus = 2*lcm(*d)
    shared = pow(2, e, modulus)
    independent = [pow(2, e, v) for v in d]
    for i, v in enumerate(n, 1):
        assert gcd(independent[i-1]+1, v) == (v if i in truth else 1)
    if certify_period:
        # Only the tiny controls here use the known prime factors.
        factors = [fmpz(v).factor() for v in n]
        periods = [(int(p)-1)*int(p)**(power-1) for row in factors for p, power in row]
        shift = lcm(*(odd_part(r) for r in periods)) << (m-2)
        reflected = pow(2, e+shift, modulus)
        for i, v in enumerate(n, 1):
            assert pow(2, shift, v) == (v-1 if i in truth else 1)
            assert pow(2, 2*shift, v) == 1
    spacing = base >> width
    bins = 1 << width
    draws = false = exact = literal = 0
    for q in (101, 103, 107, 109):
        for u in range(1, q):
            t = (u << scale)//q
            angle = Fraction((u*multiplier) << scale, q*base)
            offset, frac = divmod((angle % 1)*bins, 1)
            if not Fraction(1, 8) < frac < Fraction(7, 8):
                continue
            for v in d:
                assert abs(Fraction(t*multiplier, v)-angle) < Fraction(1, 32*bins)
                assert abs(Fraction((offset+1)*spacing, v)-Fraction(offset+1, bins)) < Fraction(1, 32*bins)
            val = (t*multiplier*shared) % modulus
            word = interval_word(val, spacing, offset, d)
            # Read each circular interval using only its remainder.
            hits = []
            for i, v in enumerate(d, 1):
                r = t*multiplier*independent[i-1] % v
                if (r+offset*spacing) % v >= v-spacing:
                    hits.append(i)
                if i in truth:
                    assert (bins*r)//v == bins-1-offset
                if i in hits:
                    actual = t*(multiplier//a[i-1])*(independent[i-1]+1) % n[i-1]
                    assert min(actual, n[i-1]-actual)*bins < n[i-1]
            assert set(truth).issubset(hits)
            expected = 0
            for i in hits:
                expected ^= tag(i)
            assert word == expected
            if len(hits) <= 2:
                assert decode(word) == tuple(hits)
            if len(hits) == len(truth):
                exact += 1
                assert decode(word) == truth
            false += len(hits)-len(truth)
            if certify_period:
                opposite = interval_word(t*multiplier*reflected % modulus, spacing, offset, d)
                assert opposite ^ word == truth_word
            if m == 9 and literal < 12:
                assert word == interval_word((t*multiplier) << e, spacing, offset, d)
                literal += 1
            draws += 1
    assert exact > 0
    print("Control m, x low byte, prime IDs, draws, exact, extra, literal:",
          m, x % 256, truth, draws, exact, false, literal)
    return draws, exact, false


def controls():
    results = []
    for m, x, slopes, width, scale in (
            (9, 13, [1, 3], 4, 23),
            (22, 509, [1, 3], 12, 63),
            (26, 389, [1, 9, 11], 12, 71)):
        multiplier = lcm(*(1+4*s*s for s in slopes))
        base = (1+(x << (m-1)))**2
        results.append(control(m, x, slopes, width, scale, multiplier, base, True))
    # Same power-of-two normalization as at prize size.
    m, k = 390, 176
    modulus = 32045*int(odd_lcm(37))**2
    x0 = first_odd_x(m, modulus, 1 << k)
    height = 2*(m+k-1)
    _, multiplier = split_lcm(37)
    for j in (0, 47, 243, 281):
        results.append(control(m, x0+2*modulus*j, [1, 3, 9], 12, height+5,
                               int(multiplier), 1 << height))
    print("Draws, exact sets, extra hits:", *(sum(row) for row in zip(*results)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    check_decoder()
    bounds()
    full_size()
    controls()
