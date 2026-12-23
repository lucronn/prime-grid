"""Check the smooth radius shift and three distinct coprimality conventions."""

from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from proth_eta import COUNT, EXPONENT


def circle_counts(value, z):
    """Positive x odd and y even. Return filtered, pair-primitive, shell-primitive."""
    raw = pair = shell = 0
    for y in range(2, isqrt(value)+1, 2):
        x = isqrt(value-y*y)
        if x*x + y*y != value:
            continue
        common = gcd(x, y)
        raw += (x*y*z) % 3 != 0
        pair += common == 1
        shell += gcd(common, z) == 1
    return raw, pair, shell


def local_counts(value, z):
    """Independent Gaussian factor choices at each prime divisor."""
    if z % 3 == 0:
        return 0, 0, 0
    factors = fmpz(value).factor()
    raw = pair = shell = 1
    for p, e in factors:
        if p % 4 == 3:
            if e % 2:
                return 0, 0, 0
            pair = 0
            if z % p == 0:
                shell = 0
        else:
            raw *= e+1
            pair *= 2
            shell *= 2 if z % p == 0 else e+1
    assert raw % 2 == pair % 2 == shell % 2 == 0
    return raw//2, pair//2, shell//2


def valuation(value, p):
    exponent = 0
    while value % p == 0:
        value //= p
        exponent += 1
    return exponent


def compare():
    candidates = [n for n in range(17, 2050, 24) if n-1 < ((n-1) & (1-n))**2]
    candidates.append(3713)
    layers = cancelled = progressions = short = 0
    for n in candidates:
        radius = (n+1)//2
        center = radius-1
        table = {}
        for z in range(2, radius, 2):
            value = radius*radius-z*z
            counts = circle_counts(value, z)
            assert counts == local_counts(value, z)
            table[z] = counts
            layers += 1
            if z != center:
                assert counts[1] % 2 == 0
                cancelled += counts[1]
        raw, pair, shell = table[center]
        assert raw == shell and pair % 2 == fmpz(n).is_prime()
        power = valuation(radius, 3)
        for j in range(1, valuation(center, 2)+1):
            step = 1 << j
            rows = [table[z] for z in range(step, radius, step)]
            full, first_two, all_three = (sum(column) for column in zip(*rows))
            assert first_two % 2 == pair % 2
            if j <= 2:
                expected = j == 1 or power % 2 == 0
                assert full % 2 == expected
                assert all_three % 2 == (radius == 3**power and expected)
            if (step//2-1)**2 > n:
                assert all(row[2] % 2 == 0 for row in rows[:-1])
                assert all_three % 2 == raw % 2
                short += 1
            progressions += 1
        if n in (17, 41, 65, 833, 929, 1025, 3713):
            print("n, center raw, primitive, off-center primitive, full and shell bits",
                  n, raw, pair, sum(row[1] for row in table.values())-pair,
                  sum(row[0] for row in table.values()) % 2,
                  sum(row[2] for row in table.values()) % 2)
    print("Candidates, layers, progressions, short covers, cancelled primitive points",
          len(candidates), layers, progressions, short, cancelled)


def short_counterexample():
    """Here an extra raw contribution survives even beyond the square cutoff."""
    step, height = 512, 43
    radius = 1+step*height
    n = 2*radius-1
    assert n == 44_033 == 11*4003 and (step//2-1)**2 > n
    extra = []
    for ell in range(1, height+1):
        z = step*ell
        value = radius*radius-z*z
        counts = circle_counts(value, z)
        assert counts == local_counts(value, z) and counts[2] % 2 == 0
        if counts[0] % 2:
            extra.append((ell, value, counts))
    assert extra == [(41, 5**2 * 41**2 * 1049, (9, 4, 6))]
    print("Extra row, argument and counts without full coprimality", extra)


def target():
    # M²/4=(M/2)². A gap of at least 2^m covers the subtracted M.
    for label, j in ((29, 166_096_407), (2+3*(COUNT-1), 166_096_419)):
        assert 3 <= j < EXPONENT
        assert 1 << (2*j-2-EXPONENT) > label
        assert 1 << (2*j-4-EXPONENT) < label
        print("Largest multiplier, sufficient level, remaining exponent of two",
              label, j, EXPONENT-1-j)
    m = EXPONENT
    assert m == 332_192_807 and (1+29*pow(2, m-1, 9)) % 9 == 6
    assert all(gcd(1+29*pow(2, m-1, ell), ell) == 1
               for ell in range(1, 30) if ell % 3)
    squares = [u for u in range(1, isqrt(1+3*(COUNT-1)//2)+1) if u % 3]
    assert len(squares) == 6689 and all(2*u*u <= 2+3*(COUNT-1) for u in squares)
    print("Square-family labels, root shift", len(squares), (m+1)//2)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    compare()
    short_counterexample()
    target()
    print("CPU seconds", round(process_time()-start, 4))
