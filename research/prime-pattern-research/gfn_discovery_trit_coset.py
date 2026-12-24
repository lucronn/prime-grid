"""Five-field output and congruence-assisted reconstruction for a cubing step."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, prod
from random import Random

from flint import arb, ctx, fmpz

from gfn_aligned_carry import paired
from gfn_discovery_direct_gain import mont
from gfn_discovery_parity_check import LOW, N, R, RATIO
from gfn_discovery_parity_grid import VARIABLE
from gfn_discovery_trit_guard import DRAW
from gfn_discovery_trit_narrow import FIXED, SMALL
from gfn_discovery_trits import HEIGHT, convolve, encode, first, second
from gfn_discovery_trits_check import apply_h, auxiliary, evaluate, height_limit, multiply
from gfn_dither import center, dot, nearest, square


RIGHT = SMALL[:5]
EXTRA = FIXED + SMALL[5:]
T = prod(RIGHT)
PARTS = tuple(T // q for q in RIGHT)
LIMIT = 1 << 31
MAX_LEVEL = 82_150


def bounds(raw_words):
    with ctx.workprec(320):
        upper = int((arb(2)**(arb(HEIGHT) / N)).ceil().unique_fmpz())
    assert upper == isqrt(height_limit() - 1) + 1
    assert T % 9 == 1 and 66_629 * T < LOW <= upper < 82_121 * T
    assert len(set(VARIABLE + EXTRA + RIGHT)) == len(VARIABLE) + 12
    assert all(fmpz(q).is_prime() and (q - 1) % (N // 4) == 0
               for q in VARIABLE + EXTRA + RIGHT)
    raw = F(15 * N * upper, 2 * RATIO * prod(SMALL))
    unit = 1 << (55 if raw_words else 56)
    mass = sum(q if raw_words else q // 2 for q in EXTRA + VARIABLE[:5])
    rounding = F(mass, 2 * unit)
    inverse = rounding + raw * 9 * T / (LOW - 1)
    draw_edge = F(1, 2 * DRAW)
    assert inverse < draw_edge
    assert (draw_edge - rounding) * LOW > 9 * raw * T + 1
    print("T, B/T bounds, cube/Q, projection, inverse",
          T, float(LOW / T), float(upper / T), float(raw), float(rounding), float(inverse))

    # Signed projection, paired inputs and fixed-point correction.
    h_max = 108 if raw_words else 54
    assert h_max * unit + mass // 2 < 2**63
    largest = max(FIXED)
    u_max = largest if raw_words else largest // 2
    assert u_max + nearest(9 * unit, min(EXTRA + VARIABLE)) < LIMIT
    assert u_max + largest // 2 < LIMIT
    assert nearest(upper << 14, T) < LIMIT
    r_max = 5 * h_max
    assert (82_121 + r_max + 4) * 4096 < LIMIT
    capacities = []
    for q in RIGHT:
        p_dot = (mass + h_max) * (q // 2)
        p_max = (p_dot + LIMIT * q) // R
        numerator = (q // 2) * p_max + p_max + q
        assert max(p_dot, numerator) < 2**63 and p_max < LIMIT
        assert p_max + q < LIMIT
        word = (numerator + LIMIT * q) // R
        assert word < q
        capacities.append(word if raw_words else q // 2)
    assert 82_121 + 9 * sum(F(v, q) for v, q in zip(capacities, RIGHT)) < MAX_LEVEL
    bits = 21 if raw_words else 22
    first_mass = sum(capacities[:2])
    second_mass = sum(capacities[2:])
    grouped = (first_mass >> (28 - bits)) + 37 * (second_mass >> (34 - bits)) + 38
    assert max(first_mass, second_mass, grouped + (r_max << bits)) < LIMIT
    assert first_mass + second_mass + MAX_LEVEL < R
    assert (first_mass + second_mass + MAX_LEVEL) * (largest // 2) < 2**63

    weights = (64, 64, 37, 37, 37)
    reciprocal = sum(v * abs(F(w, 1 << 34) - F(1, q))
                     for v, q, w in zip(capacities, RIGHT, weights, strict=True))
    slope = F(upper, T) * (rounding + F(1, 2**30)) + F(1, 2**15)
    # Floors on both grouped sums, the class coefficient and two high words.
    truncated = F(38 + r_max // 2, 1 << bits) + F(2, 4096)
    error = raw + F(12, T) + reciprocal + slope + truncated
    assert error < F(1, 2)
    print("Reciprocal, slope, truncation, total lift error, margin",
          *map(float, (reciprocal, slope, truncated, error, F(1, 2) - error)))
    return upper


def project(u, fields, a, draw, raw_words):
    """Return h and the signed 30-bit fraction of the projected input minus h."""
    bits = 55 if raw_words else 56
    weights = [nearest(-a << bits, q) for q in fields]
    value = paired(u, weights)
    assert abs(value) < 2**63
    h = ((value >> 32) + (draw << (bits - 46))) >> (bits - 32)
    assert h == (value + (draw << (bits - 14))) >> bits
    assert abs(h) <= (108 if raw_words else 54)
    delta = (value >> (bits - 30)) - (h << 30)
    residual = center(delta, R)
    assert residual == delta and abs(residual) <= 1 << 30
    return h, residual


def recover_level(words, base, a, h, previous, residual, raw_words):
    """Round within the residue class fixed by the two neighboring carries."""
    r = previous - center(base, 9) * h
    first = words[0] + words[1]
    second = words[2] + words[3] + words[4]
    bits = 21 if raw_words else 22
    grouped = (first >> (28 - bits)) + 37 * (second >> (34 - bits))
    offset = grouped + nearest(1 << bits, a) * r
    slope = nearest(base << 14, a * T)
    high = (slope * residual) >> 32
    which = (high - (offset >> (bits - 12)) + 2048) >> 12
    level = r + a * which
    assert max(abs(first), abs(second), abs(offset), slope, abs(high)) < LIMIT
    assert abs(level) <= MAX_LEVEL
    return level


def representative(value, q, raw_words):
    word = center(value, q)
    if raw_words:
        return word - q if word > 0 else word + q
    return word


def carry(cube, base, fields, a, draws, counts, raw_words):
    s = prod(fields)
    modulus = base**len(cube) + 1
    assert gcd(modulus, s * T) == 1
    assert max(map(abs, cube)) <= 15 * N * base**3 // 2
    canonical = auxiliary(cube, base, modulus, fields, s)
    k = []
    h_values, residuals, rows = [], [], []
    for value, draw in zip(canonical, draws, strict=True):
        u = [representative(value * pow(s // q, -1, q), q, raw_words) for q in fields]
        k.append(dot(u, [s // q for q in fields]))
        assert (k[-1] - value) % s == 0
        h, residual = project(u, fields, a, draw, raw_words)
        h_values.append(h)
        residuals.append(residual)
        row = []
        for q, part in zip(RIGHT, PARTS, strict=True):
            weights = [center(R**2 * pow(r * part, -1, q), q) for r in fields]
            numerator = paired(u, weights) + h * center(R**2 * pow(a * part, -1, q), q)
            row.append(mont(numerator, q))
        rows.append(row)

    hk = apply_h(k, base)
    out = []
    for i, row in enumerate(rows):
        sign = 1 if i else -1
        h = h_values[i]
        previous = sign * h_values[i - 1]
        d, remainder = divmod(cube[i] - hk[i], s)
        assert remainder == 0
        digit = a * d - base * h + previous
        assert abs(digit) <= base
        words = []
        for j, (q, part) in enumerate(zip(RIGHT, PARTS, strict=True)):
            raw = representative(R * cube[i] * pow(s * part, -1, q), q, raw_words)
            incoming = sign * rows[i - 1][j]
            numerator = raw - center(base, q) * row[j] + incoming
            image = mont(numerator, q)
            word = image if raw_words else center(image, q)
            assert (a * part * word - digit) % q == 0
            if i == 0 and incoming % q:
                assert (mont(numerator - 2 * incoming, q) - word) % q != 0
                counts["seam faults"] += 1
            words.append(word)

        level = recover_level(words, base, a, h, previous, residuals[i], raw_words)
        partial = dot(words, PARTS)
        assert digit == a * partial + level * T
        assert (level + base * h - previous) % a == 0
        if a > 1:
            wrong_class = (level + 1 + base * h - previous) % a
            assert wrong_class != 0 and digit != a * partial + (level + 1) * T
            counts["class faults"] += 1
        # Give unrestricted rounding an exact k/S and exact reciprocal sum.
        naive = nearest(-base * (a * k[i] + h * s) - a * s * partial, s * T)
        counts["ordinary rounding misses"] += naive != level
        counts["nonzero class"] += level % a != 0
        counts["large level"] += abs(level) > 32767
        for q in fields:
            weights = [center(R * a * part, q) for part in PARTS] + [center(R * T, q)]
            image = mont(paired(words + [level], weights), q)
            assert abs(image) < q and (image - digit) % q == 0
            assert (digit + T - image) % q != 0
            counts["S outputs"] += 1
        out.append(digit)
        counts["coefficients"] += 1
    assert s * evaluate(out, base, modulus) % modulus == a * evaluate(cube, base, modulus) % modulus
    return out


def edges(base, fields, counts, raw_words):
    s = prod(fields)
    cap = 15 * N * base**3 // 2
    extremes = (1, 2 * DRAW - 1)
    for signs in product((-1, 1), repeat=2):
        for mode in (0, 1):
            k = [sign * sum((-1)**(mode * i) * (1 if raw_words else q // 2) * (s // q)
                           for i, q in enumerate(fields)) for sign in signs]
            hk = apply_h(k, base)
            for direction in (-1, 1):
                # Force both selected CRT words and the desired envelope edge.
                cube = [direction * (cap - (cap - direction * v) % s) for v in hk]
                assert auxiliary(cube, base, base**2 + 1, fields, s) == k
                assert all(cap - s < abs(c) <= cap for c in cube)
                for a, draw in product((1, 3, 9), extremes):
                    carry(cube, base, fields, a, [draw, 2 * DRAW - draw], counts, raw_words)
                    counts["edge rows"] += 1


def replay(raw_words):
    print("Raw representatives", raw_words)
    upper = bounds(raw_words)
    rng = Random(20261223211)
    counts, manufactured = Counter(), Counter()
    for plan in (first(), second()):
        base = plan.radix
        rotations = tuple(q for q in VARIABLE if base % q == 0)
        fields = rotations + EXTRA
        s = prod(fields)
        assert len(fields) == 12 and LOW <= base <= upper
        assert s * T >= RATIO * prod(SMALL) * base**2
        assert all(pow(base, N, q) != q - 1 for q in fields + RIGHT)
        edges(base, fields, manufactured, raw_words)
        for n in (2, 8, 16, 32):
            modulus = base**n + 1
            reset = pow(s, 13, modulus)
            for trits in product(range(3), repeat=3):
                reference = rng.randrange(1, modulus)
                x = encode(reference, base, n)
                for trit in trits:
                    cube = convolve(square(x), x)
                    assert cube == multiply(multiply(x, x), x)
                    draws = [2 * rng.randrange(DRAW) + 1 for _ in x]
                    x = carry(cube, base, fields, 3**trit, draws, counts, raw_words)
                    reference = pow(reference, 3, modulus) * 3**trit % modulus
                    counts["steps"] += 1
                value = evaluate(x, base, modulus)
                assert value * reset % modulus == reference
                assert value * (reset + 1) % modulus != reference
                counts["reset faults"] += 1
    assert counts["large level"] and counts["seam faults"] and counts["nonzero class"]
    assert manufactured["ordinary rounding misses"]
    print("Connected", dict(counts))
    print("Manufactured", dict(manufactured))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    replay(False)
    replay(True)
