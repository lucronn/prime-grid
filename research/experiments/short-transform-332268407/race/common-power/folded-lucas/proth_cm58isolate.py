"""Recover zero locations by a random integer shift in one linear sum."""
from math import gcd, lcm, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz, fmpq

def error_bits(h=512, slope=80, cutoff=27):
    """Log2 of the whole-pool collision probability bound by Rankin's trick."""
    alpha = arb(slope)/100
    log2 = arb(2).log()
    def cost(p):
        return -(1-arb(p)**(-alpha)).log()/log2
    small = [p for p in range(2, 1 << 12) if fmpz(p).is_prime()]
    value = sum(cost(p) for p in small)
    for j in range(12,cutoff):
        diff = cost(1 << j)
        if j+1 < cutoff:
            diff -= cost(2 << j)
        bound = arb("1.25506")*(2 << j)/((j+1)*log2)
        value += diff*(bound-len(small))
    value += cost(1 << cutoff)*332192870/cutoff
    return 26 + (h+1)*alpha-h + value


def defects(m, size, start=3073, direct=False):
    start_time = process_time()
    numbers = [1+((29*(start+6*i)**2) << m) for i in range(size)]
    if direct:
        rows = [sum(gcd(x, n)>1 for x in range(1, n)) for n in numbers]
    else:
        rows = [n-1-int(fmpz(n).euler_phi()) for n in numbers]
    elapsed = process_time()-start_time
    start_time = process_time()
    if direct:
        truth = [i for i, n in enumerate(numbers) if fmpz(n).is_prime()]
    else:
        assert all(n-1 < 1 << (2*m) for n in numbers)
        truth = [i for i, n in enumerate(numbers) if pow(3, (n-1)//2, n) == n-1]
    power = process_time()-start_time
    assert truth == [i for i, d in enumerate(rows) if not d]
    if direct:
        assert rows == [n-1-int(fmpz(n).euler_phi()) for n in numbers]
    return rows, truth, elapsed, power


def rational(rows, shift):
    """Compute the reduced denominator by balanced exact addition."""
    level = [fmpq(d, shift+i) for i, d in enumerate(rows)]
    while len(level) > 1:
        parents = [x+y for x, y in zip(level[::2], level[1::2])]
        if len(level) % 2:
            parents.append(level[-1])
        level = parents
    return level[0]


def split(value, products):
    """All leaf reductions by a product and remainder tree."""
    levels = [products]
    while len(products)>1:
        parents = [x*y for x, y in zip(products[::2], products[1::2])]
        if len(products) % 2:
            parents.append(products[-1])
        products = parents
        levels.append(products)
    remainders = [value % products[0]]
    for level in reversed(levels[:-1]):
        remainders = [remainders[j//2] % p for j, p in enumerate(level)]
    return [j for j, r in enumerate(remainders) if not r]


def extrapolate(rows, shift):
    """Degree < N interpolation at -shift via consecutive integer-valued weights."""
    count = len(rows)
    term = fmpz(1)
    for j in range(1, count):
        term = term*(shift+j)//j
    total = term*rows[0]
    for i in range(count-1):
        num = -(count-1-i)*(shift+i)
        den = (i+1)*(shift+i+1)
        term, rem = divmod(term*num, den)
        assert not rem
        total += term*rows[i+1]
    return total


def scan(rows, shift):
    before = process_time()
    terms = [fmpz(shift+i) for i in range(len(rows))]
    result = rational(rows, shift)
    factors = prod(terms)
    kept = split(factors//result.q, terms)
    first = process_time()
    # Retain exactly those i for which omitting A+i can still supply the denominator.
    common = fmpz(1)
    for t in terms:
        common = common.lcm(t)
    residual = common//result.q
    scale = 1
    scales = [1]
    for j in range(1, len(rows)):
        scale = lcm(scale, j)
        scales.append(scale)
    reduced = []
    for i, t in enumerate(terms):
        radius = max(i, len(rows)-1-i)
        private = t//t.gcd(scales[radius])
        if residual % private == 0:
            reduced.append(i)
        assert (residual % private == 0) == (rows[i] % private == 0)
    filtered = process_time()
    interpolated = extrapolate(rows, shift)
    hits = split(scale*interpolated, terms)
    second = process_time()

    direct = [i for i, d in enumerate(rows) if scale*d % (shift+i) == 0]
    assert hits == direct
    assert all(scale*(interpolated-d) % (shift+i) == 0 for i, d in enumerate(rows))
    assert kept == [i for i, (t, d) in enumerate(zip(terms, rows)) if factors//t*d % t == 0]
    assert set(reduced) <= set(kept) & set(hits)
    return (kept, hits, reduced, result.q.bit_length(), abs(interpolated).bit_length(),
            first-before, filtered-first, second-filtered)


def trials():
    rng = Random(2026121763)
    for m, size, start, direct in [(3, 12, 1, True), (33, 128, 3073, False),
                                    (41, 512, 3073, False), (49, 1024, 3073, False)]:
        rows, truth, cost, proth = defects(m, size, start, direct)
        shift = rng.randrange(1 << 511, 1 << 512)
        kept, hits, reduced, den, bits, a, shared, b = scan(rows, shift)
        assert truth == kept == hits == reduced
        print("m, size, primes, bits of denominator and extrapolation, CPU generation/test/aggregate/private/interpolation",
              m, size, len(truth), den, bits, cost, proth, a, shared, b)
        if size == 128:
            for h in (12, 16, 20, 24, 32):
                trial = rng.randrange(1 << (h-1), 1 << h)
                small, other, optimal, *_ = scan(rows, trial)
                print("Short shift, false passes", trial, len(small)-len(truth), len(other)-len(truth),
                      len(optimal)-len(truth))
            direct_substitution(rows, truth, m)


def direct_substitution(rows, truth, m):
    """Trying the quadratic at the extrapolation point need not respect divided differences."""
    scale = lcm(*range(1, len(rows)))
    for shift in (1, 514, 4097, 65537):
        n = 1+((29*(3073-6*shift)**2) << m)
        moved = n-1-int(fmpz(n).euler_phi())
        computed = extrapolate(rows, shift)
        missed = [i for i in truth if scale*moved % (shift+i)]
        assert moved != computed
        print("Input substitution, shifted defect, false negatives", shift, moved, missed)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    begin = process_time()
    for bits, slope in [(384, 82), (448, 81), (512, 80)]:
        error = error_bits(bits, slope)
        print("Shift range bits, log2 bound", bits, error.str(12))
    assert error_bits() < -33
    trials()
    print("Total CPU", process_time()-begin)

