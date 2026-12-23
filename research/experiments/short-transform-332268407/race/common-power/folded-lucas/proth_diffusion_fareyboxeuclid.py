"""Elementary period calculation by unimodular reduction of polynomial values."""

from itertools import product
from random import Random
from time import process_time

from flint import ctx, fmpz, fmpz_poly

from proth_diffusion_fareypool import FIRST, SIZE, U

R = (U-2)//3


def trim(a):
    while a and not a[-1]:
        a.pop()
    return a


def line(a, c, b, d):
    assert len(a) == len(b)
    return trim([c*x+d*y for x, y in zip(a, b)])


def leading_pair(a, b):
    """Return rows of the normalized integer Euclidean algorithm on the leads."""
    f, g = a[-1], b[-1]
    u, v = (1 if f > 0 else -1), 0
    w, z = 0, (1 if g > 0 else -1)
    f, g = abs(f), abs(g)
    while g:
        q, r = divmod(f, g)
        f, g = g, r
        u, w = w, u-q*w
        v, z = z, v-q*z
    assert abs(u*z-v*w) == 1
    return line(a, u, b, v), line(a, w, b, z)


def descent(d, coefficients, exponent=R):
    """Return period, a sufficient radix floor, and the number of degree drops."""
    a, b, scale = [1, 0, 0, 0, 0, 0, d], trim(list(coefficients)), 1
    assert b and len(b) <= 6
    height = max(d, *map(abs, b))
    peak = height
    steps = 0
    while min(len(a), len(b)) > 1:
        steps += 1
        before = len(a)+len(b)
        if len(a) < len(b):
            a, b = b, a
        if len(a) == len(b):
            # This also bounds every intermediate row in ordinary Euclidean division.
            peak = max(peak, 2*height**2)
            a, b = leading_pair(a, b)
        else:
            shift = len(a)-len(b)
            f, g = a[-1], b[-1]
            lead = abs(g)
            f = f if g > 0 else -f
            residue = f*pow(2, exponent*shift, lead) % lead
            a = line(a, lead, [0]*shift+b, -f)
            a += [0]*(len(b)-len(a))
            for i, b_i in enumerate(b):
                a[i] += residue*b_i
            a = trim(a)
            b = [lead*x for x in b]
            scale *= lead
        assert a and b and len(a)+len(b) < before
        prior = height
        height = max(scale, *map(abs, a+b))
        assert height <= 3*prior**2
        peak = max(peak, height)
    c = a[0] if len(a) == 1 else b[0]
    assert c % scale == 0 and steps <= 10
    return 8*abs(c), peak+2, steps


def substitute(d, coefficients, exponent=R):
    period, floor, steps = descent(d, coefficients, exponent)
    if exponent < floor.bit_length():
        z = 1 << exponent
    else:
        z = floor+(pow(2, exponent, period)-floor) % period
    value = fmpz_poly(coefficients)(z)
    return int(value.jacobi(1+d*z**6)), z.bit_length(), period.bit_length(), steps


def controls():
    checked = shrunk = zeros = 0
    for s in (1, FIRST, FIRST+6*(SIZE-1)):
        d = 928*s*s
        for terms in product((-1, 0, 1), repeat=6):
            if not any(terms):
                continue
            for exponent in (11, 1703):
                y = 1 << exponent
                ref = fmpz_poly(list(terms))(y).jacobi(1+d*y**6)
                ans, bits, _, _ = substitute(d, list(terms), exponent)
                assert ans == int(ref)
                checked += 1
                shrunk += bits < exponent+1
                zeros += ans == 0
    print("Direct comparisons, reduced radices, zeros", checked, shrunk, zeros)


def probe():
    # Cross-check a separate Hilbert-reciprocity reduction at the true exponent.
    from proth_diffusion_fareyboxperiod import projected

    rng = Random(2026121824)
    for bits in (3, 32, 93, 256):
        cases = [(928*(FIRST+6*rng.randrange(SIZE))**2,
                  [rng.randrange(1-(1 << bits), 1 << bits) for _ in range(6)])
                 for _ in range(64)]
        start = process_time()
        data = [substitute(d, coefficients) for d, coefficients in cases]
        middle = process_time()
        reference = [projected(d, coefficients) for d, coefficients in cases]
        end = process_time()
        answers, lengths, periods, steps = zip(*data)
        assert list(answers) == reference and max(lengths) < R
        print("Input bits, max radix and period bits, steps, signs, CPU",
              bits, max(lengths), max(periods), max(steps),
              [answers.count(i) for i in (-1, 0, 1)], middle-start, end-middle)
    # Three old denominator factors intentionally force a zero.
    for index, h, p in ((22909, 68485, 99791389), (6681758, 68241, 4656834139),
                        (66997237, 67160, 28547251)):
        s = FIRST+6*index
        assert (h*h+58) % p == 0
        assert (1+928*s*s*pow(2, R*6, p)) % p == 0
        sign = next(t for t in (-1, 1) if (h+t*232*s*pow(2, R*3, p)) % p == 0)
        coeffs = [h, 0, 0, sign*232*s]
        assert substitute(928*s*s, coeffs)[0] == projected(928*s*s, coeffs) == 0
        print("Zero witness", index, h, p)


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    controls()
    probe()
    print("CPU seconds", process_time()-begin)
