"""Unmarked pooled counts from the zero-product relation, in real and 2-adic arithmetic."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, factorial, gcd, isqrt, prod
from random import Random
from statistics import median
from time import process_time

from flint import ctx, fmpz, fmpz_poly

from proth_cm58wrapadjoint import valuation
from proth_cm58wrapkernel import FIRST, HIGH, M, N, proth

SIZE = 1 << 26
CAP = 12
ROOT_BITS = 28
PREC = CAP * ROOT_BITS + 1 + valuation(factorial(CAP - 1))
GROUPS = {28: [15, 16, 22, 26, 60000, 60006, 60009, 60016],
          46: [11000004, 11000009, 11000018, 11000024,
               62000002, 62000007, 62000017, 62000021]}


def multiplier(i):
    return 29 * (FIRST + 6*i)**2


def direct(n, dimension, colors):
    """One summand per tuple. Count idempotents in the common GCD by enumeration."""
    counts = Counter(gcd(n, *xs) for xs in product(range(n), repeat=dimension))
    total = 0
    for g, size in counts.items():
        roots = sum(y * (y-1) % g == 0 for y in range(g))
        assert roots & (roots - 1) == 0
        total += size * colors**(roots.bit_length() - 1)
    return total


def divisor_table(n, dimension, *, full_powers=False):
    """Recover the counting polynomial by a divisor sweep, without a factor list."""
    low = [d for d in range(1, isqrt(n) + 1) if n % d == 0]
    divisors = [n // d for d in low if d*d != n] + low[::-1]
    classes = {}
    coeff = Counter()
    for g in divisors:
        size = (n // g)**dimension - sum(v for d, v in classes.items() if d % g == 0)
        classes[g] = size
        modulus = n if full_powers else g
        roots = sum(g % d == 0 and gcd(d, modulus//d) == 1 for d in divisors)
        coeff[roots.bit_length() - 1] += size
    return fmpz_poly([coeff[i] for i in range(len(coeff))])


def parts(n):
    return [(int(p), a) for p, a in fmpz(n).factor()]


def point(factors, dimension, colors):
    return prod(p**(dimension*(a-1)) * (p**dimension - 1 + colors) for p, a in factors)


def literal_controls():
    checks = 0
    for d, top in [(1, 150), (2, 50), (3, 24)]:
        for n in range(3, top, 2):
            poly = divisor_table(n, d)
            factors = parts(n)
            for t in (1, 2, 3, 32):
                assert direct(n, d, t) == poly(t) == point(factors, d, t)
                checks += 1
    print("Direct tuple, divisor and CRT comparisons", checks)


def normalized(value):
    shift = valuation(value)
    return shift, value >> shift


def recover_coefficients(ys, bits):
    """Interpolate a monic polynomial from its values at 1 through h."""
    h = len(ys)
    # Clear the 2-parts of all Lagrange denominators before adding any terms.
    loss = valuation(factorial(h - 1))
    polynomial = fmpz_poly([0]*h + [1 << loss])
    for j, y in enumerate(ys, 1):
        term = fmpz_poly([1])
        denominator = 1
        for i in range(1, h + 1):
            if i != j:
                term *= fmpz_poly([-i, 1])
                denominator *= j - i
        shift, odd = normalized(denominator)
        difference = y - j**h
        coefficient = (difference << (loss-shift)) * pow(odd, -1, 1 << bits)
        polynomial += term * coefficient
    low = (1 << loss) - 1
    out = []
    for j in range(h + 1):
        value = int(polynomial[j])
        assert value & low == 0
        out.append((value % (1 << bits)) >> loss)
    return out, bits - loss


def roots(coeff, bits, depth):
    """Split a monic product of integer linear terms by low bits of their roots."""
    if depth == 0:
        yield 0
        return
    for bit in (0, 1):
        shifted = [sum(c * comb(j, i) * bit**(j-i) for j, c in enumerate(coeff) if j >= i)
                   << i for i in range(len(coeff))]
        if shifted[0] % 2:
            continue
        loss = min(valuation(c) for c in shifted if c)
        assert 0 < loss < bits
        reduced = [(v % (1 << bits)) >> loss for v in shifted]
        for child in roots(reduced, bits - loss, depth - 1):
            yield bit + 2*child


def index_from_root(x):
    """The root is -(k-5)/8. Lift s^2=k/29 one bit at a time."""
    width = ROOT_BITS + 3
    square = (5 - 8*x) * pow(29, -1, 1 << width) % (1 << width)
    residues = [1]
    for bit in range(1, width):
        residues = [s + offset for s in residues for offset in (0, 1 << bit)
                    if ((s + offset)**2 - square) % (2 << bit) == 0]
    indices = [(s - FIRST)//6 for s in residues
               if FIRST <= s < FIRST + 6*SIZE and (s - FIRST) % 6 == 0]
    assert len(indices) == 1
    return indices[0]


def decode(m, evaluate):
    """Request valuations and the low PREC bits of the odd parts of the aggregate."""
    modulus = 1 << PREC
    low, odd = evaluate(1 << (m - PREC))
    high, _ = evaluate(1 << m)
    h, rem = divmod(high - low, PREC + 1)
    assert h >= 0 and rem == 0
    if h > CAP or h == 0:
        return h, None if h > CAP else []
    inv = pow(odd, -1, modulus)
    values = []
    for j in range(1, h + 1):
        v, unit = evaluate((8*j - 5) << m)
        shift = v - low - h*(PREC + 3)
        assert shift >= 0
        values.append(0 if shift >= PREC else ((unit * inv) << shift) % modulus)
    coefficients, precision = recover_coefficients(values, PREC)
    positions = sorted(index_from_root(x) for x in roots(coefficients, precision, ROOT_BITS))
    assert len(positions) == h
    return h, positions


def decoder_controls():
    # Exact primes at a reduced exponent. The composites share a factor, exercising overlap.
    m = 791
    winners = [13, 32, 47, 62, 94, 230, 246, 350, 412, 781, 817, 825, 928]
    losers = [194, 2050]
    assert all(proth(1 + (multiplier(i) << m)) for i in winners)
    fixed = [(37, 2)]
    for i in losers:
        n = 1 + (multiplier(i) << m)
        q, rem = divmod(n, 37)
        assert rem == 0 and fmpz(q).is_prime()
        fixed.append((q, 1))
    assert max(valuation(p-1) for p, _ in fixed) == 2
    assert m - PREC >= 2 + PREC
    for h in range(CAP + 2):
        factors = fixed + [(1 + (multiplier(i) << m), 1) for i in winners[:h]]

        def evaluate(t):
            nbits, unit = normalized(point(factors, 1, t))
            return nbits, unit % (1 << PREC)

        assert decode(m, evaluate) == (h, winners[:h] if h <= CAP else None)

    # Synthetic stress tests place roots at the extremes of the 26-bit index interval.
    rng = Random(332192807)
    tests = 0
    for h in range(1, CAP+1):
        for labels in (list(range(h)), list(range(SIZE-h, SIZE)),
                       [1 + (j << 22) for j in range(h)], rng.sample(range(SIZE), h)):
            slopes = [multiplier(i) for i in labels]
            # A synthetic background at the exact precision boundary.
            def oracle(t):
                background = ((1 << (m - 2*PREC)) + t) * (6 + t)
                bits, unit = normalized(prod((k << m) + t for k in slopes) * background)
                return bits, unit % (1 << PREC)

            assert decode(m, oracle) == (h, sorted(labels))
            tests += 1
    print("Exact subset counts and synthetic root sets", CAP + 2, tests)


def ratio(get, m, lo, stride=9):
    """Three positive evaluations for a yes/no decision on a single size band."""
    left, middle, right = (int(get(1 << (3*(m + lo + j*stride)))) for j in range(3))
    return Fraction(middle**2, left*right)


def short_pools():
    presieve = int(fmpz.primorial_ui(64))
    pools = []
    for m in range(11, 20, 2):
        candidates = [1 + (k << m) for k in range(65, 256, 6)]
        pool = [n for n in candidates if gcd(n, presieve) == 1]
        assert all(gcd(n, prod(pool[:i])) == 1 for i, n in enumerate(pool))
        pools.append((m, pool))
    return pools


def factor_free():
    """Binary splitting with exact evaluations. All divisors and polynomials are timed."""
    pools = short_pools()
    times = []
    for _ in range(3):
        start = process_time()
        hits = []
        probes = 0
        for m, pool in pools:
            table = {n: divisor_table(n, 3) for n in pool}
            pending = [pool]
            while pending:
                segment = pending.pop()
                poly = prod(table[n] for n in segment)
                probes += 1
                if ratio(poly, m, 6, stride=1) >= Fraction(7, 10):
                    continue
                if len(segment) == 1:
                    hits.extend(segment)
                else:
                    mid = len(segment) // 2
                    pending.extend((segment[mid:], segment[:mid]))
        split = process_time()
        direct_hits = [n for _, pool in pools for n in pool if proth(n)]
        times.append((split-start, process_time()-split))
        assert hits == direct_hits
    assert all(fmpz(n).is_prime() == (n in hits) for _, pool in pools for n in pool)
    print("Factor-free labels, hits, queries, CPU ms ours and Proth",
          sum(len(pool) for _, pool in pools), len(hits), probes,
          *(round(1000*median(samples), 5) for samples in zip(*times)))


def scaled_filter():
    m = 67
    inputs = [1 + (multiplier(i) << m) for labels in GROUPS.values() for i in labels]
    factors = [parts(n) for n in inputs]
    truths = list(map(proth, inputs))
    assert all(p > HIGH for fs in factors for p, _ in fs)
    assert all(gcd(n, prod(inputs[:j])) == 1 for j, n in enumerate(inputs))
    checks = 0
    for offset, (lo, labels) in zip((0, 8), GROUPS.items()):
        assert all(2**lo <= multiplier(i) < 2**(lo+18) for i in labels)
        scores = []
        for mask in range(1, 1 << len(labels)):
            indices = [offset+j for j in range(len(labels)) if mask >> j & 1]
            fs = [pair for j in indices for pair in factors[j]]
            value = ratio(lambda t: point(fs, 3, t), m, lo)
            known = any(truths[j] for j in indices)
            scores.append((known, value))
            assert (value < Fraction(7, 10)) == known
            checks += 1
        print("Band, largest positive-case ratio, minimum negative-case ratio", lo,
              float(max(v for prime, v in scores if prime)),
              float(min(v for prime, v in scores if not prime)))
    print("Reduced subset decisions", checks)
    for label in ("factor and evaluate", "Proth"):
        costs = []
        for _ in range(3):
            start = process_time()
            if label == "Proth":
                flags = list(map(proth, inputs))
                outcome = [any(flags[:8]), any(flags[8:])]
            else:
                outcome = []
                for j, lo in ((0, 28), (8, 46)):
                    fs = [pair for n in inputs[j:j+8] for pair in parts(n)]
                    outcome.append(ratio(lambda t: point(fs, 3, t), m, lo) < Fraction(7, 10))
            costs.append(process_time() - start)
            assert outcome == [True, True]
        print(label, "median CPU ms", round(1000*median(costs), 5))


def limits():
    assert (1 << 28) < multiplier(0) < multiplier(SIZE-1) < 1 << 63
    assert HIGH > 2**29 and N < 2**24
    assert PREC == 345 and M - PREC >= (M + 63)//2 + PREC
    bound = Fraction(2*N, 2**33)
    peak = Fraction((1 + (1 << 27))**2, 2*(1 + (1 << 54)))
    inflation = Fraction(105, 95)**2
    assert peak * inflation < Fraction(7, 10) < (1 - bound) / inflation
    print("OR margins with 5% perturbations", float(peak*inflation), float((1-bound)/inflation))
    print("Two-adic precision and worst-case valuation", PREC, N * (M+63))
    print("Uniform triple hit upper bound", float(Fraction(114, 100 * HIGH**2)))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    limits()
    literal_controls()
    factor_free()
    scaled_filter()
    decoder_controls()
    print("CPU seconds", process_time() - start)

