"""Read all prime indicators on a Proth interval from one integer polynomial norm."""

from fractions import Fraction
from time import process_time

from flint import arb, arb_poly, ctx, fmpz, fmpz_poly
from gmpy2 import jacobi

from grid_sphere_liftmarks import lucas_pair
from proth_cm58wrapkernel import M
from proth_cm58wraplognorm import modulus, relative_norm

WIDTH = 1 << 28
UNIT = 1 << 62
TERMS = 48


def triangle(n):
    """Quarter-period triangular weights in powers-of-three order."""
    f = 8 * n
    power = 1
    coeff = []
    for _ in range(n):
        coeff.append(2 * n - min(power, f - power))
        power = power * 3 % f
    assert power == 1 + f // 2
    return fmpz_poly(coeff)


def lift(m, a):
    """Inverse of (3**(2**(m-2))-1)/2**m in the output index ring."""
    u = 1
    for j in range(3, min(m, (2 * a).bit_length() + 1)):
        u = (u + (1 << (j - 1)) * u * u) % (2 * a)
    return pow(u, -1, 2 * a)


def twist(poly, a, k):
    """Substitute Y**k using Y**a = -1 for an odd k."""
    out = [0] * a
    for i, b in enumerate(poly.coeffs()):
        s = (k * i) % (2 * a)
        out[s % a] += b * (1 if s < a else -1)
    return fmpz_poly(out)


def remove_phase(poly, a):
    """Eliminate the normalized Gauss product by its cubic Galois relation."""
    f = modulus(a)
    cube = (poly * poly % f) * poly % f
    return (-(cube * twist(poly, a, -3)).left_shift(3)) % f


def words(m, a, w):
    """Round Q W_i/W_0 to a signed fixed-point word, omitting the constant."""
    assert w[0] > 0
    multiplier = UNIT << m
    return [0] + [int((multiplier * w[i] + w[0] // 2) // w[0]) for i in range(1, a)]


def read(values, t, r):
    """Invert 3I + substitution by Y**(-3) at one nonconstant index."""
    a = len(values)
    offset = -t * r % (2 * a)
    mult = pow(-3, -1, 2 * a)
    accum = 0
    for _ in range(TERMS):
        value = values[offset % a]
        accum = -3 * accum + (value if offset < a else -value)
        offset = offset * mult % (2 * a)
    return Fraction(-4 * r * r * accum, UNIT * 3**TERMS)


def positions(a):
    """Choose the longer side when the nearest folded neighbor is a multiple of three."""
    for r in range(1, 3 * a // 4 + 1):
        if r % 3 == 2 or (r % 3 == 0 and 3 * r < a):
            yield r
        if r % 3 == 0 or (r % 3 == 1 and 3 * r < a):
            yield -r


def certified(q, r):
    """Try short Proth or Lucas witnesses on either side of a multiple of Q."""
    n = abs(1 + q * r)
    for g in range(1, 128):
        if r > 0:
            if jacobi(g, n) == -1:
                return pow(g, (n - 1) // 2, n) == n - 1
        elif jacobi(g * g + 4, n) == -1:
            return lucas_pair(g, -1, (n + 1) // 2, n)[1] == 0
    return None  # No suitable seed in the search range.


def kernel_check(m, a, w):
    """Independent reconstruction using the periodized inverse-square kernel."""
    q = 1 << m
    n = q * a // 4
    f = 8 * n
    p = 1
    vals = []
    step = (arb.pi() / f) ** 2
    for _ in range(n):
        z = arb(p) / f
        vals.append(step * (1 / z.sin_pi() ** 2 - 1 / z.cos_pi() ** 2))
        p = (p * 3) % f
    poly = arb_poly(vals)
    while n > a:
        c = poly.coeffs()
        n //= 2
        even, odd = arb_poly(c[::2]), arb_poly(c[1::2])
        full = even * even - (odd * odd).left_shift(1)
        poly = full.truncate(n) - full.right_shift(n)
    power = poly * poly * poly
    z3 = power.truncate(a) - power.right_shift(a).truncate(a) + power.right_shift(2 * a)
    flip = arb_poly([z3[0]] + [-z3[a - i] for i in range(1, a)])
    twist = [arb(0)] * a
    for i in range(a):
        twist[3 * i % a] = (-1) ** (3 * i // a) * poly[i]
    full = flip * arb_poly(twist)
    check = full.truncate(a) - full.right_shift(a)
    scale = (arb(f) ** 3 / (4 * arb.pi() ** 4)) ** (q // 2)
    errors = [abs(check[i] - w[i] / scale) for i in range(a)]
    assert all(e.contains(0) and e < arb(2) ** -80 for e in errors)


def bounds():
    """Certify the normalized word bounds and both sides of the alias interval."""
    assert M == 332_192_807 and M % 2 and WIDTH == 2**28
    assert pow(2, M, 3) == 2 and WIDTH % 3 == 1
    assert M > 200 and 2 * WIDTH < 2**200
    assert 2**198 > 1025 * WIDTH + 1
    pos = neg = Fraction(0)
    for i in range(-64, 65):
        if not i or i % 3 == 2:
            continue
        weight = Fraction(9, (4 * i + 3) ** 2)
        if i % 2:
            neg += weight
        else:
            pos += weight
    tail = Fraction(9, 16) * (Fraction(4, 253) + Fraction(4, 259))
    short = sum(Fraction(1, (3 * i + 1) ** 2) for i in range(-64, 65) if i)
    short += Fraction(1, 3) * (Fraction(1, 191) + Fraction(1, 193))
    assert short < Fraction(463, 1000)
    # With Q > 2**200 these bounds also cover the +/-1 denominators.
    small = Fraction(1, 2**200)
    inverse = Fraction(4 * WIDTH**2, 3**TERMS)
    rounding = Fraction(9 * WIDTH**2, 16 * UNIT)
    nonlinear = 40 * WIDTH**2 * small
    upper = (pos + tail) / (1 - small) ** 2 + inverse + rounding + nonlinear
    lower = (max(neg + tail, short) + 3 * small) / (1 - small) ** 2 + inverse + rounding + nonlinear
    upper += 3 * small
    assert max(upper, lower) < Fraction(49, 100)
    print("Alias error before arithmetic", float(pos + tail), float(neg + tail))
    print("Complete upper and lower errors", float(upper), float(lower))
    assert lift(M, WIDTH) == 146_812_181
    cutoff = (WIDTH - 1) // 3
    count = WIDTH // 2 + cutoff // 3 + (cutoff + 2) // 3
    assert count == 193_870_051
    assert M * arb(2).log() / arb(10).log() > 99_999_999 + arb(1) / 10
    print("Shift inverse, signed positions, words", lift(M, WIDTH), count, WIDTH)
    assert 6 * (M + 29) - 20 > 2**30
    print("Input length as power of two", M - 2 + 28)


def controls():
    tests = hits = total_words = 0
    distinct = {}
    norm_time = proof_time = 0
    worst = Fraction(0)
    for m in (5, 7, 9, 11):
        q = 1 << m
        for b in range(4, min(8, m - 1) + 1, 2):
            a = 1 << b
            n = q * a // 4
            t = lift(m, a)
            assert pow(3, t * (q // 4), 2 * a * q) == q + 1
            start = process_time()
            v = relative_norm(triangle(n), n, q // 4)
            w = remove_phase(v, a)
            packed = words(m, a, w)
            assert all(abs(x) < 2**63 for x in packed)
            chosen = list(positions(a))
            assert len({r % a for r in chosen}) == len(chosen)
            predictions = [read(packed, t, r) for r in chosen]
            norm_time += process_time() - start
            start = process_time()
            direct = [certified(q, r) for r in chosen]
            proof_time += process_time() - start
            exact = [int(fmpz(abs(r * q + 1)).is_prime()) for r in chosen]
            assert direct == exact == [round(x) for x in predictions]
            for r, prime in zip(chosen, exact, strict=True):
                distinct[abs(r * q + 1)] = prime
            worst = max(worst, max(abs(x - y) for x, y in zip(predictions, exact, strict=True)))
            tests += len(exact)
            hits += sum(exact)
            kernel_check(m, a, w)
            total_words += a
            print(
                "Exponent, width, labels, hits, constant bits",
                m,
                a,
                len(exact),
                sum(exact),
                w[0].bit_length(),
            )
    assert (tests, hits, total_words) == (552, 155, 768)
    assert (len(distinct), sum(distinct.values())) == (367, 109)
    print("Distinct integers and primes", len(distinct), sum(distinct.values()))
    print("Tested, hits, kernel entries, worst error", tests, hits, total_words, float(worst))
    print("Norm and direct power CPU seconds", norm_time, proof_time)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.prec = 180
    ctx.threads = 1
    bounds()
    controls()
