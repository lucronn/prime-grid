"""Outward bounds for quadratic_rootdensity.md and finite residue checks."""

from collections import Counter
from fractions import Fraction
from math import ceil, isqrt

from polynomial import tail


HEIGHT = 166_096_500
B = 1 << 61
U = 1 << 124
DELTA = Fraction(2, 15)


def constants():
    # log(2) = 2 atanh(1/3). Bound the remainder by a geometric sum.
    lower = 2 * sum(Fraction(1, j * 3**j) for j in range(1, 20, 2))
    upper = lower + Fraction(9, 4 * 21 * 3**21)
    log_low = 61 * lower
    log_high = 61 * upper
    start = log_low - DELTA
    log_disc = (HEIGHT + 2) * upper
    root = isqrt(B)
    # exp(delta/2) and exp(2 delta) rounded up by 1/(1-x).
    inflate = 1 / (1 - DELTA / 2)
    zeros = 2 * (log_disc + 4) * inflate / (root * start)
    trivial = 1 / ((1 - 2 * DELTA) * B**2 * start)
    ramp = DELTA / (2 * start)
    psi_error = inflate * ((log_high + DELTA)**2 / 24 + 2) / (root * log_low)
    powers = Fraction(2, root)
    series = Fraction(2, B - 2)
    exceptions = HEIGHT * upper / (B * log_low)
    affine = 2 * HEIGHT * upper / ((B - 2) * log_low)
    uniform = zeros + trivial + ramp + psi_error + powers + series + 2 * exceptions + affine
    assert 0 < uniform < 1
    multiplier = 1 / (1 - uniform)
    assert multiplier < Fraction(10056, 10000)

    # y -> 2^(n/2)y permutes odd residues. Apply the field bound to D y² + 1.
    far = tail(124, 2, log_disc, 2 * log_disc)
    remainder = far + series + exceptions + affine
    threshold = Fraction(999_999, 10**12) - remainder
    assert threshold > 0
    moment = Fraction(10395, (B - 1)**6) + Fraction(U**12, 1 << 2048)
    one_draw = moment / threshold**12
    batch = (1 << 60) * one_draw
    assert one_draw < Fraction(7, 10**35) and batch < Fraction(81, 10**18)
    for name, value, digits in (
        ("Nontrivial zeros", zeros, 10),
        ("Ramp integral", ramp, 10),
        ("Other uniform charges", uniform - zeros - ramp, 14),
        ("Uniform log", uniform, 10),
        ("Uniform multiplier", multiplier, 10),
        ("Far log", far, 15),
        ("Moment remainder", remainder, 15),
        ("One draw", one_draw, 38),
        ("Batch probability", batch, 20),
    ):
        print(name, "at most", f"{ceil(value * 10**digits)}e-{digits}")


def symbol(value, prime):
    residue = pow(value, (prime - 1) // 2, prime)
    return -1 if residue == prime - 1 else residue


def check_residues():
    checks = Counter()
    for p in (3, 5, 7, 11, 13, 17, 19):
        for d in range(1, 401, 2):
            for n in (4, 8):
                scale = d << n
                for a, b in ((0, 1), (2, 6), (1, p), (3, 2*p)):
                    actual = sum((1 + scale * (a + b*z)**2) % p == 0 for z in range(p))
                    if b % p == 0:
                        expected = p if (1 + scale * a*a) % p == 0 else 0
                        checks["fixed" if expected else "avoided"] += 1
                    elif d % p == 0:
                        expected = 0
                        checks["coefficient"] += 1
                    else:
                        expected = 1 + symbol(-d, p)
                        checks["ordinary"] += 1
                    assert expected == actual
    # Twelve ordered draws of the primes 3 and 5 give just 13 multiplicity types.
    for length in (15, 37):
        for k in range(13):
            total = sum(symbol(-d, 3)**k * symbol(-d, 5)**(12-k)
                        for d in range(13, 13 + 2*length, 2))
            if k % 2:
                assert abs(total) < 15 and (length != 15 or total == 0)
            checks["moment types"] += 1
    print("Finite controls", dict(checks))


if __name__ == "__main__":
    constants()
    check_residues()
