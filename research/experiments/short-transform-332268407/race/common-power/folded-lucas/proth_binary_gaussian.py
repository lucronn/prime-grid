"""Two shared numerators for the signed power, with exact scaled checks."""

from fractions import Fraction
from math import gcd, lcm, log2
from random import Random

from flint import fmpz

from proth_binary_aligned import odd_lcm
from proth_binary_phase import first_odd_x
from proth_binary_signed import signed
from proth_binary_syndrome import MASK, decode, tag

D = 166_096_439
LONG = 1 << 50
SUPPORT = 5_242_880
FREQUENCIES = 1 << 46


def bias_bound(bits, shift, population, harmonic, slack):
    qmax = 1 << bits
    # Rosser-Schoenfeld with ln(2) < 0.694.
    lower = (Fraction(qmax, bits) - Fraction(125506, 100000)
             * Fraction(qmax // 2, bits - 1)) / Fraction(694, 1000)
    assert lower > population and harmonic > 3 + bits * Fraction(694, 1000)
    divisors = (shift + bits) // (bits - 1)
    eta = harmonic * (Fraction(1, 1 << slack) + Fraction(harmonic * divisors, population))
    eta += Fraction(2, qmax // 2 - 1)
    delta = Fraction(1, 1 << 32)
    padding = delta / 128
    tail = 1 / (2 * FREQUENCIES * padding)
    hit = 2 * (delta + padding) * (1 + 2 * FREQUENCIES * eta) / (1 - tail)
    print(bits, "bias, false match, batch bound", float(eta), float(hit), float(MASK * hit))
    assert MASK * hit < Fraction(396412, 100000000)
    return eta


def full_size_bounds():
    bias_bound(96, D + 128, 4 * 10**26, 70, 128)
    eta = bias_bound(224, LONG, 5 * 10**64, 160, 160)
    assert 58 * (SUPPORT - 1) + 92 < 2 * D - 58
    assert D * SUPPORT + 160 < LONG
    assert eta < Fraction(1, 1 << 150)
    # Integer moments for signed slopes, then general bounded integer features.
    block = SUPPORT // 10
    assert block == 2048 * 256 == 64 * 8192
    assert 1 + 3 * block < 1 << 22
    assert 22 + 14 * (256 - 1) < 2 * 2048
    assert 96 + 22 < 2 * 64
    rounding = Fraction(8192 * 2**40, 2**97)
    residual = 3 * block * (Fraction(1, 2**36) + rounding)
    length = 1 << 14
    assert 3 * (length - 1) < FREQUENCIES
    assert Fraction(22, 7) * length * residual < Fraction(6, 5)
    choices = MASK**2 * (256 + 2 * 8192)
    union = choices * Fraction(25, 19)**20 * (Fraction(1, length**10) + Fraction(1, 2**150))
    print("Support bits, kernel argument / pi, union log2", D * SUPPORT,
          float(length * residual), log2(union))
    assert union < Fraction(1, 2**72)


def seed(rng, bits):
    while True:
        q = rng.randrange(2**(bits - 1) + 1, 2**bits, 2)
        if fmpz(q).is_prime():
            return q, rng.randrange(1, q), rng.randrange(1, q)


def multipliers(draw, shift, modulus):
    q, u, v = draw
    scale = pow(2, shift, q * modulus)
    return tuple((w * scale % (q * modulus)) // q for w in (u, v))


def cases():
    yield 9, 13, (1, 3)
    yield 22, 509, (1, 3)
    for m, k, bound, slopes, indices in (
        (390, 176, 37, (1, 3, 9), (0, 47, 243, 281)),
        (400, 187, 61, (1, 3, 9, 15, 25, 121), (0,)),
    ):
        modulus = 32045 * int(odd_lcm(bound))**2
        start = first_odd_x(m, modulus, 1 << k)
        for index in indices:
            yield m, start + 2 * index * modulus, slopes
    slopes = tuple(range(1, 32, 2))
    step = lcm(int(odd_lcm(31)), *(1 + 4*s*s for s in slopes))
    k = step.bit_length() + 80
    m = 2*k + 30
    yield m, first_odd_x(m, step, 1 << k), slopes


def check(rng, m, x, slopes):
    w = 1 + (x << (m - 2))
    radix = 2*w - 1
    exponent = w * (w - 1) // 2
    divisors = [radix**2 + 4*s*s for s in slopes]
    modulus = 2 * lcm(*divisors)
    power = pow(2, exponent, modulus)
    if m == 9:
        assert power == (1 << exponent) % modulus
    local = []
    truth = set()
    for index, (s, d) in enumerate(zip(slopes, divisors), 1):
        z = signed(s)
        norm = 1 + 4*s*s
        assert w % norm == 0 and gcd(2*z, radix) == 1
        n = d // norm
        c, f = 2*w//norm - 1, -2*z*(2*w//norm)
        assert c*c + f*f == n and c - 2*z*f == radix and f + 2*z*c == -2*z
        residue = pow(2, exponent, n)
        assert residue == power % n
        prime = bool(fmpz(n).is_prime())
        assert gcd(2*z*residue - radix, n) == (n if prime else 1)
        assert (pow(2, (n-1)//4, n) == n-1) == prime
        if prime:
            truth.add(index)
        local.append((z, c, f, n, residue))

    half_bits = radix.bit_length() - 1
    spacing = radix**2 // 16 if m == 9 else 1 << (2*half_bits - 33)
    extras = checks = relations = 0
    for bits, shift in ((96, half_bits + 128), (224, LONG)):
        for _ in range(12):
            draw = seed(rng, bits)
            t1, t2 = multipliers(draw, shift, modulus)
            if shift != LONG:
                q, u, v = draw
                assert (t1, t2) == ((u << shift)//q % modulus, (v << shift)//q % modulus)
            a = 2*w * (t1*power + t2) % modulus
            b = 2*w * (t2*power - t1) % modulus
            minus = plus = expected = 0
            hits = set()
            phases = []
            for index, ((z, c, f, n, residue), d) in enumerate(zip(local, divisors), 1):
                numerator = a*radix - 2*z*b
                left = ((numerator - spacing)//d) & 1
                right = ((numerator + spacing)//d) & 1
                if left:
                    minus ^= tag(index)
                if right:
                    plus ^= tag(index)
                # Independently use the quotient by the Gaussian integer c + fi.
                u, v = multipliers(draw, shift, n)
                real = ((u*residue + v)*c + (v*residue - u)*f) % n
                scaled = real * (d//n)
                assert numerator % d == scaled
                assert index not in truth or real == 0
                hit = scaled < spacing or scaled >= d - spacing
                assert (left != right) == hit
                if hit:
                    hits.add(index)
                    expected ^= tag(index)
                phases.append((z, Fraction(real, n)))
                checks += 1
            assert minus ^ plus == expected and truth <= hits
            if len(hits) <= 2:
                assert set(decode(expected)) == hits
            extras += len(hits - truth)
            if len(slopes) == 16 and shift == LONG:
                assert not truth
                phases.sort()
                for start in range(0, 16, 4):
                    block = phases[start:start+4]
                    assert block[-1][0] - block[0][0] == 12
                    p, q, r, s = [phase for _, phase in block]
                    error = (p - 3*q + 3*r - s) % 1
                    assert min(error, 1 - error) > Fraction(8, 2**36)
                    relations += 1
    print(m, "prime slopes", [slopes[i-1] for i in sorted(truth)],
          "checks, extra, quadratic exclusions", checks, extras, relations)
    return checks, extras, relations


if __name__ == "__main__":
    full_size_bounds()
    rng = Random(20261218)
    results = [check(rng, *case) for case in cases()]
    totals = [sum(column) for column in zip(*results)]
    assert totals == [912, 1, 48]
    print("Totals", totals)
