"""Quadratic splitting on an affine prime grid, with coefficient and rank checks."""
from itertools import pairwise
from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz, nmod_mat

from grid_affine_depth import D_BITS, M, N, TWO, W, primary
from grid_affine_support import BANDS, LINES, WIDTH
from grid_strip_holdout import small_primes


DISCRIMINANTS = tuple(map(fmpz, (-4, -8, -20, -7, -11, -52, -68, -19)))
ODD = (5, 7, 11, 13, 17, 19)
MODULUS = 8*prod(ODD)
WHEEL = 3*MODULUS
OFFSET = MODULUS + 1
BASE = 129_329_201
BAD_CLASS = 22_170_721


def characters(d):
    return [int(a.jacobi(d)) for a in DISCRIMINANTS]


def reciprocal_bounds():
    """Enumerate the admissible classes through 2^27, then integrate Brun–Titchmarsh."""
    modulus, classes = 8, [1]
    for p in ODD:
        squares = {a*a % p for a in range(1, p)}
        classes = [r + k*modulus for r in classes for k in range(p)
                   if (r + k*modulus) % p in squares]
        modulus *= p
    assert modulus == MODULUS and len(classes) == 12_960
    assert len(classes)*256 == 4*prod(p-1 for p in ODD)
    assert all(characters(r) == [1]*8 for r in classes)
    primes = [p for r in classes for p in range(r, 2**27, modulus) if fmpz(p).is_prime()]
    assert min(primes) == 15_401
    yield 27, sum(arb(1)/p for p in primes)
    for lo, hi in pairwise((27, *BANDS[2:])):
        lower = lo*TWO.log() - arb(modulus).log()
        upper = hi*TWO.log() - arb(modulus).log()
        assert lower > 0
        yield hi, (1/upper + (upper/lower).log()) / 128


def square_tail():
    """Upper bound on the sum of R(g)/g² for possible extra square parts."""
    cutoff = 1 << 20
    bound = arb(1)
    for p in small_primes(cutoff):
        if p <= 19:
            continue
        all_inert = all(d.jacobi(p) == -1 for d in DISCRIMINANTS)
        first = 1 if all_inert else 2
        bound *= 1 + (arb(p)/(p-1)) / (p**(2*first-2) * (p*p-1))
    return bound * (arb(2)/cutoff).exp() - 1


def probability():
    density, gap, low, high, _, _, loss = primary()
    low *= arb(WIDTH)/M
    high *= arb(WIDTH)/M
    inflation = 1+TWO**-18
    pairs = high**2*inflation*(gap + arb("2.003")*arb("1.234")/668)
    hit = low-pairs/2
    assert WHEEL == 4*W and WHEEL*WIDTH < 2**60
    masses = list(reciprocal_bounds())
    total = sum(a for _, a in masses)
    rate = density*(1+TWO**-492)*(total + arb(1)/15_400).exp()

    def log_level(u):
        bits = (D_BITS-u)//2-1024
        assert 0 < bits <= BANDS[-1] and 2*bits + u <= D_BITS-2048
        return bits*TWO.log()

    cost = sum(a/log_level(u) for u, a in masses)
    base = WIDTH*(rate*cost+len(masses)*TWO**-2048)
    harmonic = square_tail()
    extra = WIDTH*(rate*harmonic/log_level(60) + TWO**-2048
                   + TWO**-60 + TWO**(BANDS[-1]-D_BITS))
    for name, upper in (("Exact", base), ("Eight series", base+extra)):
        mixed = high*inflation*gap*upper
        clean = hit-mixed-pairs/6
        assert 0 < clean < clean+upper < 1
        chance = clean/(clean+upper)*(1-(1-clean-upper)**LINES)-loss
        print(name, "composite upper, mixed, first nonzero line",
              *(v.str(14) for v in (upper, mixed, chance)))
        assert chance > arb("0.56")
    print("Reciprocal mass, square tail, extra per line",
          *(v.str(14) for v in (total, harmonic, extra)))


def rank_bounds():
    """Prime supply in both witness classes by the explicit theta estimate."""
    assert fmpz(BASE).is_prime() and BASE % WHEEL == OFFSET
    assert characters(BASE) == [1]*8
    assert BAD_CLASS**2 % WHEEL == 1 and BAD_CLASS % 7 == 6
    assert characters(BAD_CLASS) == [1, 1, 1, -1, 1, 1, 1, 1]
    shift = 166_096_390
    assert 2**(N-2*shift) < 9*BASE
    assert 25*9*BASE < 32*2**(N-2*shift)
    log_y = shift*TWO.log() + arb(3).log()
    log_m = arb(WHEEL).log()
    constant = arb("9.645908801")
    assert log_y > 500*arb(10).log() and log_y > 4*constant*log_m**2
    t = (log_y/constant).sqrt()
    relative = (arb("1.012")*(-40*log_y/(arb(WHEEL).sqrt()*log_m**2)).exp()
                + arb("1.4579")*WHEEL*t*(-t).exp()
                + arb("1.001")*WHEEL*(-log_y/2).exp())
    assert relative < arb("0.001")
    phi = 8*prod(p-1 for p in ODD)
    prime_floor = 3*TWO**shift/(5*phi*(log_y+arb("1.25").log()))
    print("log2 lower on witness primes per class", (prime_floor.log()/TWO.log()).str(14))
    assert prime_floor > TWO**166_096_338 + 1


def local_product(factors):
    """Coefficientwise product modulo three from given prime powers."""
    value = 1
    for p, exponent in factors:
        for sign in characters(p):
            value *= exponent+1 if sign == 1 else int(exponent % 2 == 0)
            value %= 3
    return value


def rank_control():
    for residue in (1, BAD_CLASS):
        primes = [residue+k*WHEEL for k in range(1000) if fmpz(residue+k*WHEEL).is_prime()][:32]
        assert len(primes) == 32
        entries = []
        for p in primes:
            row = []
            for q in primes:
                assert BASE*p*q % WHEEL == OFFSET
                factors = [(p, 2)] if p == q else [(p, 1), (q, 1)]
                row.append(local_product([(BASE, 1), *factors]))
            entries.append(row)
        if residue == 1:
            assert all(entries[i][j] == int(i != j) for i in range(32) for j in range(32))
        else:
            assert not any(map(any, entries))
        for scalar in (0, 1, 2):
            if (scalar == 0) != (residue == 1):
                continue
            for i, row in enumerate(entries):
                row[i] = scalar * (-1)**i
            assert nmod_mat(entries, 3).rank() >= 31
    for p, expected in ((15401, 0), (6991, 1)):
        assert fmpz(p).is_prime()
        assert local_product([(BASE, 1), (p, 2)]) == expected
        assert all(sign == 1-2*expected for sign in characters(p))


def shared_coefficients(start, step, width):
    """One paired-divisor sweep for the eight Lambert series on a full progression."""
    top = start + (width-1)*step
    coefficients = [[0]*8 for _ in range(width)]
    steps = isqrt(top)
    for d in range(1, steps+1):
        common = gcd(d, step)
        if start % common:
            continue
        period = d//common
        i = -(start//common)*pow(step//common, -1, period) % period
        if i >= width:
            continue
        values = characters(d)
        for j in range(i, width, period):
            if d*d >= start + step*j:
                continue
            for a, sign in enumerate(values):
                coefficients[j][a] += 2*sign
    return [prod(row) % 3 for row in coefficients], steps


def controls():
    """A direct full progression and an independent check by the local formulas."""
    for width in (32, 256, 2048):
        start = OFFSET + width*WHEEL
        labels = range(start, start + width*WHEEL, WHEEL)
        before = process_time()
        actual, steps = shared_coefficients(start, WHEEL, width)
        shared = process_time() - before
        before = process_time()
        primes = [bool(fmpz(n).is_prime()) for n in labels]
        check = process_time() - before
        expected = [local_product(fmpz(n).factor()) for n in labels]
        assert actual == expected
        assert all(not prime or a == 1 for prime, a in zip(primes, actual, strict=True))
        print("Width, divisor visits, primes, nonzero coefficients, shared ms, primality ms",
              width, steps, sum(primes), sum(bool(a) for a in actual),
              round(1000*shared, 3), round(1000*check, 3))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 192
    started = process_time()
    probability()
    rank_bounds()
    rank_control()
    controls()
    print("CPU seconds after imports", process_time() - started)
