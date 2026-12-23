"""Small exact controls for a shifted Lambert coefficient and a cubic Jacobi sum."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import ctx, fmpz

from proth_eta_inverse import EXPONENT, LIVE, START, WITNESSES
from proth_eta_lambert import direct, matched_value, symbol


POPULATION = LIVE - len(WITNESSES)
WINDOW_MASK = (1 << 80) - 1
FIELD = 2**23 - 15


def factors(n):
    return [(int(p), int(e)) for p, e in fmpz(n).factor()]


def shifts(seed, k):
    return [4 * (seed + i) + 1 for i in range(k)]


def guard(seed):
    window = ((4 * seed + 1) >> 128) & WINDOW_MASK
    return 0 < window < WINDOW_MASK


def guard_controls():
    assert EXPONENT > 208 and 2 + 3 * ((1 << 26) - 1) < 2**28
    # Use the same 80-bit guard and 108-bit seed overhead at a smaller depth.
    m = 257
    for window in (0, 1, WINDOW_MASK - 1, WINDOW_MASK):
        for low in (0, 1, 2**126 - 17, 2**126 - 1):
            seed = 2**(m + 108) - 2**206 + (window << 126) + low
            assert guard(seed) == (window in (1, WINDOW_MASK - 1))
            if guard(seed):
                for b in shifts(seed, 18):
                    assert 2**128 <= b % 2**m and b < 2**(m + 111)
                    for h in (2, 5, 2 + 3 * (2**26 - 1)):
                        n = 1 + (h << m)
                        assert b // n < 2**110 and b % n
    # Rejecting proper gcds alone misses this composite when the guard is absent.
    bs = shifts(38, 5)
    assert [gcd(161, b) for b in bs] == [1, 1, 161, 1, 1]
    assert [direct(factors(161), b, True) for b in bs] == [2, 2, 1, 0, 0]
    assert gcd(17, prod(shifts(4, 5))) == 17


def lambert(size, bs, modulus, weights=None, masked=True):
    """Build all small coefficients with no input factorizations."""
    if weights is None:
        weights = [1] * len(bs)
    allowed = bytearray([1]) * size
    if masked:
        for j in range(2, isqrt(size - 1) + 1):
            for d in range(j * j, size, j * j):
                allowed[d] = 0
    values = [0] * size
    for d in range(1, size, 2):
        if allowed[d] and symbol(3, d) == 1:
            weight = sum(w * symbol(-b, d) for b, w in zip(bs, weights))
            for n in range(d, size, d):
                values[n] = (values[n] + weight) % modulus
    return values


def series_controls(k, modulus):
    seed = 2**161 + 2**128 + 38
    assert guard(seed)
    bs = shifts(seed, k)
    total = prod(bs)
    size = 24 * 512
    values = lambert(size, bs, modulus)
    hits = primes = units = 0
    for n in range(17, size, 24):
        fs = factors(n)
        coefficient = sum(direct(fs, b, True) for b in bs)
        assert values[n] == coefficient % modulus
        if fmpz(n).is_prime():
            assert coefficient == k
            primes += 1
        if gcd(n, total) == 1:
            units += 1
            assert coefficient == sum(matched_value(fs, b) for b in bs)
            assert (values[n] == k) == (len(fs) == 1)
            hits += values[n] == k
    print("Shifts, modulus", k, modulus, "indices", size // 24, "primes", primes,
          "unit products", units, "unit hits", hits)


def root_controls():
    units = tests = 0
    for n in range(17, 600, 24):
        fs = factors(n)
        roots = Counter(x * x % n for x in range(1, (n + 1) // 2))
        values = [direct(fs, b, True) for b in range(n)]
        for b in range(n):
            if gcd(b, n) == 1:
                units += 1
                assert values[b] == roots[-b % n] + roots[-3 * b % n]
        for seed in range(n):
            bs = shifts(seed, 5)
            if gcd(n, prod(bs)) == 1:
                tests += 1
                hit = sum(values[b % n] for b in bs) % 23 == 5
                assert hit == bool(fmpz(n).is_prime())
    print("Single unit root tests", units, "five-shift unit seed tests", tests)


def cubic_controls():
    counts = Counter()
    for n in [*range(17, 1500, 24), 17**3]:
        fs = factors(n)
        support = prod(p**(e - 1) * (p - 3) for p, e in fs)
        for a in (1, 2):
            total = sum(symbol(x * (x - a) * (x + a), n) for x in range(n))
            assert total % 4 == support % 4 == 2 * (len(fs) == 1)
            counts[total % 4] += 1
    # An actual Proth composite with the same two-factor sum as a prime.
    n = 1 + (11 << 17)
    assert factors(n) == [(29, 1), (83, 1), (599, 1)]
    assert prod(sum(symbol(x * (x - 1), p) for x in range(p))
                for p, _ in factors(n)) == -1
    print("Cubic tests with residues 0, 2", counts[0], counts[2])


def sign_controls():
    patterns = 0
    for q in (17, 41, 73, 113, 257, 1031, 4099):
        assert fmpz(q).is_prime()
        squares = {x * x % q for x in range(q)}
        counts = Counter()
        for s in range(q):
            ys = [-b % q for b in shifts(s, 5)]
            if all(ys):
                counts[tuple(y in squares for y in ys)] += 1
        assert sum(counts.values()) == q - 5
        for count in list(counts.values()) + [0] * (32 - len(counts)):
            assert max(0, 32 * count - q)**2 <= 49**2 * q
            assert max(0, q - 32 * count - 80)**2 <= 49**2 * q
            patterns += 1
    print("Prescribed sign counts checked", patterns)
    # Realize all 27 outcomes, once with and once without a repeated prime.
    for n, period in ((41 * 73, 41 * 73), (41**2 * 89, 41 * 89)):
        assert n % 24 == 17
        squares = {x * x % n for x in range(n)}
        outcomes = set()
        for s in range(period):
            bs = shifts(s, 3)
            if gcd(n, prod(bs)) == 1:
                outcomes.add(tuple(0 if -b % n in squares else symbol(-b, n) for b in bs))
        assert len(outcomes) == 27
    print("Ternary patterns for three affine forms", len(outcomes))


def alias_controls(k, modulus, r):
    """Construct an actual accepting composite, then deactivate a single shift."""
    primes = []
    for residue, count in ((1, r - 1), (17, 1)):
        q = START + (residue - START) % 24
        while count:
            if fmpz(q).is_prime():
                primes.append(q)
                count -= 1
            q += 24
    n = prod(primes)
    assert n % 24 == 17 and min(primes) > START
    fs = [(q, 1) for q in primes]
    seed = 0
    for q in primes:
        # Match a run of k quadratic residues at every prime.
        local = next(s for s in range(1, 2**20)
                     if all(symbol(-(4 * (s + i) + 1), q) == 1 for i in range(k)))
        seed += local * (n // q) * pow(n // q, -1, q)
    q = primes[0]
    # Keep all other primes fixed and flip only the first sign at q.
    flip = next(s for s in range(2**20)
                if symbol(-(4 * s + 1), q) == -1 and
                all(symbol(-(4 * (s + i) + 1), q) == 1 for i in range(1, k)))
    changed = seed + (flip - seed) * (n // q) * pow(n // q, -1, q)
    for test, active in ((seed, k), (changed, k - 1)):
        s = test % n
        assert guard(s)
        bs = shifts(s, k)
        assert gcd(prod(bs), n) == 1
        value = sum(direct(fs, b, True) for b in bs)
        assert value == active * 2**(r - 1)
        assert (value % modulus == k) == (active == k)
    print("Constructed collision", r, "primes", n.bit_length(), "bits",
          "accepted and one-sign perturbation rejected")


def ordinary(exponents, z, w):
    """Compute the unmasked sum at a unit from local signs."""
    positive = twisted = 1
    for e, zi, wi in zip(exponents, z, w):
        positive *= e + 1 if wi == 1 else (e + 1) % 2
        twisted *= e + 1 if wi == zi else (e + 1) % 2
    return (positive + twisted) // 2


def pivot_controls():
    checks = 0
    for r in (2, 3, 4):
        for es in product(range(1, 5), repeat=r):
            odd = [i for i, e in enumerate(es) if e % 2]
            for z in product((1, -1), repeat=r):
                if prod(z[i] for i in odd) != -1:
                    continue
                if len(odd) == 1:
                    pivot = next(i for i in range(r) if i not in odd)
                else:
                    pivot = next((i for i in odd if z[i] == 1), odd[0])
                for fixed in product((1, -1), repeat=r - 1):
                    values = [ordinary(es, z, fixed[:pivot] + (sign,) + fixed[pivot:])
                              for sign in (1, -1)]
                    for p in (5, FIELD):
                        assert sum(v % p == 1 for v in values) <= 1
                        checks += 1
    print("Local sign pairs checked", checks)


def ordinary_controls():
    units = 0
    for n in (41 * 73**2, 41 * 89**2, 41**3 * 73**2, 41 * 73**2 * 97**2,
              41 * 73 * 97, 41 * 89 * 113, 41 * 73**3, 41 * 73**10):
        assert n % 24 == 17
        fs = factors(n)
        es = [e for _, e in fs]
        z = [symbol(3, q) for q, _ in fs]
        values = set()
        for b in range(1, 257):
            if gcd(n, b) == 1:
                units += 1
                value = direct(fs, b, False)
                assert value == ordinary(es, z, [symbol(-b, q) for q, _ in fs])
                values.add(value)
        if es == [1, 10]:
            # A too-small field can make a repeated factor invisible.
            assert values == {1, 11} and {v % 5 for v in values} == {1}
        assert len({v % FIELD for v in values}) >= 2
    print("Ordinary divisor sums checked on composite units", units)

    rng = Random(230018)
    bs = []
    for _ in range(3):
        seed = rng.getrandbits(256)
        assert guard(seed)
        bs.extend(shifts(seed, 18))
    p = 2**31 - 1
    weights = [rng.randrange(p) for _ in bs]
    values = lambert(24 * 512, bs, p, weights, masked=False)
    primes = 0
    for n in range(17, len(values), 24):
        fs = factors(n)
        value = sum(w * direct(fs, b, False) for b, w in zip(bs, weights))
        assert values[n] == value % p
        if fmpz(n).is_prime():
            assert value == sum(weights)
            primes += 1
    print("Ordinary weighted series", 512, "indices", primes, "primes")

    vectors = list(product(range(5), repeat=3))
    for errors in vectors[1:]:
        hits = sum(sum(a * b for a, b in zip(errors, row)) % 5 == 0 for row in vectors)
        assert hits == 25
    print("Hash checks with all 125 weight choices", len(vectors) - 1)


def constant(k):
    return Fraction(k, 2) - 1 + Fraction(1, 2**k)


def beta(k):
    return Fraction(1, 2**k) + constant(k) / isqrt(START)


def guarded_bound(mass):
    return (mass + Fraction(1, 2**80)) / (1 - Fraction(1, 2**79))


def bounds():
    assert START == 2**34
    lower = Fraction(START, 2**14) - constant(14) * isqrt(START) - 7
    assert lower == 262129
    print("Population", POPULATION, "14-sign count lower bound", lower)
    for k, modulus, r in ((5, 23, 12), (15, 31, 6)):
        order = next(h for h in range(1, modulus) if pow(2, h, modulus) == 1)
        assert order == r - 1
        hits = [(j, h) for j in range(k + 1) for h in range(order)
                if j * pow(2, h, modulus) % modulus == k]
        assert hits == [(k, 0)]
        risk = POPULATION * guarded_bound(2**k * beta(k)**r)
        assert risk < (Fraction(1338, 10**13) if k == 5 else Fraction(42, 10**15))
        print("Shifts", k, "local bound", float(beta(k)), "batch risk", float(risk))
    risk = POPULATION * guarded_bound(beta(18))**3
    assert risk < Fraction(131, 10**8)
    print("Three independent seeds, 18 global square tests each", float(risk))
    assert fmpz(FIELD).is_prime() and 2 * FIELD * 34 > EXPONENT + 28
    risk = POPULATION * (guarded_bound(beta(18)) + Fraction(1, FIELD))**3
    assert risk < Fraction(1316, 10**9)
    print("Three ordinary 23-bit coefficients", float(risk))
    for p, cap in ((2**31 - 1, Fraction(2236, 10**6)), (2**43 - 57, Fraction(1855, 10**9))):
        assert fmpz(p).is_prime() and p > FIELD
        risk = POPULATION * (guarded_bound(beta(18))**3 + Fraction(1, p))
        assert risk < cap
        print("One ordinary coefficient, bits", p.bit_length(), "risk", float(risk))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    bounds()
    guard_controls()
    series_controls(5, 23)
    series_controls(15, 31)
    root_controls()
    cubic_controls()
    sign_controls()
    alias_controls(5, 23, 12)
    alias_controls(15, 31, 6)
    pivot_controls()
    ordinary_controls()
    print("CPU seconds", round(process_time() - start, 3))
