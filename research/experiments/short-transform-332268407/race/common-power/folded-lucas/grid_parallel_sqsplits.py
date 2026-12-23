"""Special factor progressions and limits on rational reparametrizations."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import gcd
from mmap import ACCESS_READ, mmap
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz, fmpz_poly

from grid_parallel_sqprimitive import (
    DIGEST, HEIGHT, LAST, LIMIT, LOWER, RISE, ROWS, mask_value,
)


def sources():
    """Choose one primitive signed relation for each prime above the old cutoff."""
    links = {}
    count = 0
    for h in range(1, 61, 2):
        for k in range(1, 39, 2):
            if gcd(h, k) != 1:
                continue
            for t in (-k, k):
                n = 4**h + 9**k if t < 0 else 1 + 4**h*9**k
                if n.bit_length() > 120:
                    continue
                count += 1
                for p, _ in fmpz(n).factor():
                    if p > LIMIT:
                        prime = int(p)
                        assert p.is_prime() and prime % 12 == 1
                        assert pow(4, h, prime)*pow(9, t, prime) % prime == prime - 1
                        links[prime] = (h, t)
    assert count == 695 and len(links) == 960
    return links


def period(p):
    """Joint least period of the two integer powers modulo p."""
    m = (p - 1)//2
    factors = fmpz(m).factor()
    for prime, _ in factors:
        q = int(prime)
        while m % q == 0 and pow(4, m//q, p) == pow(9, m//q, p) == 1:
            m //= q
    assert pow(4, m, p) == pow(9, m, p) == 1
    for prime, _ in factors:
        q = int(prime)
        if m % q == 0:
            assert pow(4, m//q, p) != 1 or pow(9, m//q, p) != 1
    return m


def v_at(r):
    lower = LOWER*r
    assert lower >> 64 == (lower + r) >> 64
    return HEIGHT - r - 2*(lower >> 64)


def strips():
    """Intervals with fixed affine coefficients for a=2v+1, b=2r+1."""
    drift = (RISE << 64) - ROWS*LOWER
    for y in range(1, ROWS + 1):
        k, residue = divmod(LOWER*y, 1 << 64)
        count = (LAST - y)//ROWS + 1
        split = min(count, residue//drift + 1)
        a, b = 2*v_at(y) + 1, 2*y + 1
        for carry, lo, hi in ((0, 0, split), (1, split, count)):
            if lo == hi:
                continue
            for x in (lo, hi - 1):
                r = y + x*ROWS
                assert v_at(r) == HEIGHT - r - 2*(k + RISE*x - carry)
            yield y, a + 4*carry, b, lo, hi


def positions(h, t, m, grid):
    """Solve h(2r+1)-t(2v+1)=0 mod m along each strip."""
    if m > h*(2*LAST + 1) + abs(t)*(2*HEIGHT + 1):
        # Only an exact zero is possible. The positive-t expression is
        # strictly increasing. The negative-t expression is positive.
        if t > 0:
            lo, hi = 1, LAST + 1
            while lo < hi:
                mid = (lo + hi)//2
                if h*(2*mid + 1) < t*(2*v_at(mid) + 1):
                    lo = mid + 1
                else:
                    hi = mid
            if lo <= LAST and h*(2*lo + 1) == t*(2*v_at(lo) + 1):
                yield lo
        return
    slope = 2*(h*ROWS + t*(ROWS + 2*RISE))
    common = gcd(slope, m)
    step = m//common
    inverse = -pow(slope//common, -1, step)
    for y, a, b, lo, hi in grid:
        offset = h*b - t*a
        if offset % common:
            continue
        first = (offset//common)*inverse % step
        if first < lo:
            first += (lo - first + step - 1)//step*step
        if first < hi:
            for x in range(first, hi, step):
                yield y + x*ROWS


def hits():
    """Yield every (r, prime) incidence before applying any previous mask."""
    grid = tuple(strips())
    assert len(grid) == 16_288
    for p, (h, t) in sources().items():
        m = period(p)
        for r in positions(h, t, m, grid):
            v = v_at(r)
            assert (1 + 36*pow(2, 4*v, p)*pow(3, 4*r, p)) % p == 0
            yield r, p


def old_survivors(found):
    """Recompute the old sieve with its own source and verify the saved digest."""
    with TemporaryDirectory() as folder:
        executable = Path(folder)/"screen"
        mask_file = Path(folder)/"mask"
        source = Path(__file__).with_name("grid_parallel_sqprimitive.cpp")
        run(["rtk", "proxy", "clang++", "-O3", "-std=c++17", "-Wall", "-Wextra",
             source, "-o", executable], check=True)
        run(["rtk", "proxy", executable, mask_file], check=True)
        with mask_file.open("rb") as stream, mmap(stream.fileno(), 0, access=ACCESS_READ) as mask:
            assert sha256(mask).hexdigest() == DIGEST
            return [(r, p) for r, p in found if not mask_value(mask, r)]


def coverage():
    """Count the possible preimages using exact rational separation bounds."""
    margin = HEIGHT
    for degree in range(2, 17):
        for m in range(1, degree + 1):
            for n in range(1, degree + 1):
                if m == n == degree:
                    continue
                bins = m*n*(2 if degree == 2 else 1)
                lower = (HEIGHT - Fraction(HEIGHT, bins) - 800_000)/m
                upper = 1 + Fraction(2*(HEIGHT + 2 + 40_000), degree)
                upper += Fraction(400_000 - HEIGHT, n)
                margin = min(margin, lower - upper)
    assert margin > 239_630
    print("Minimum separation margin in bits", float(margin))


def algebra():
    x = fmpz_poly([0, 1])
    checked = 0
    for a in range(-3, 4):
        if not a:
            continue
        for b in range(-3, 4):
            for c in range(-3, 4):
                _, factors = (1 + 36*(a*x**2 + b*x + c)**4).factor()
                assert len(factors) == 1 and factors[0][1] == 1
                checked += 1
    cubic = -x**3 + 4*x**2 + 8*x - 8
    assert (48**4 + 36*cubic**4) % (x**4 - 4*x**2 + 16) == 0
    g = x + 107_603*(1 + 36*x**4)
    assert (1 + 36*g**4) % (1 + 36*x**4) == 0
    assert g(1) == 3**5*2**14 and gcd(11, 29) == 1
    print("Irreducible quadratic controls, cubic and quartic splits", checked, 2)


def reduced():
    """Compare every determinant prediction with direct integer divisibility."""
    cases = true = 0
    for p, h, t in ((1_422_061, 17, -13), (32_397_061, 13, 5),
                    (4_578_737_833, 1, 31)):
        m = period(p)
        assert pow(4, h, p)*pow(9, t, p) % p == p - 1
        for r in range(1, 90):
            for v in range(90):
                test = (h*(2*r + 1) - t*(2*v + 1)) % m == 0
                n = 1 + 36*(3**r*2**v)**4
                assert (n % p == 0) == test
                cases += 1
                true += test
    print("Reduced determinant checks, hits", cases, true)


def report():
    start = process_time()
    found = list(hits())
    print("Incidences, labels, primes, new sieve CPU seconds",
          len(found), len({r for r, _ in found}), len({p for _, p in found}),
          round(process_time() - start, 4))
    useful = old_survivors(found)
    removed = {r for r, _ in useful}
    assert len(useful) == 21_982 and len(removed) == 21_953
    print("Additional incidences, positions, remaining", len(useful), len(removed),
          8_930_928 - len(removed))
    print("Most frequent", Counter(p for _, p in useful).most_common(6))
    print("Largest prime, r", max((p, r) for r, p in useful))
    for cutoff in (1, 2, 16, 20, 32, 80):
        high = {r for r, p in useful if p > cutoff*1_000_000}
        low = {r for r, p in useful if p <= cutoff*1_000_000}
        print("Cutoff in millions, positions above, above only",
              cutoff, len(high), len(high - low))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 128
    coverage()
    algebra()
    reduced()
    report()
