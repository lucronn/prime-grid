"""Shared binomial squaring on the Pell grid and exact early coefficient bounds."""
from hashlib import sha256
from itertools import combinations
from math import factorial, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_pell_six import FIRST, LIMIT, S, WIDTH, forms, scan, value
from grid_parallel_sqjointgoldsanity import primes_through


def transform(row, axes, inverse=False):
    """Tensor binomial evaluation, or mixed forward differences at the origin."""
    result = list(row)
    stride = 1
    for width in axes:
        for block in range(0, len(result), width*stride):
            for column in range(block, block+stride):
                for level in range(1, width):
                    for digit in range(width-1, level-1, -1):
                        i = column+digit*stride
                        result[i] += (-1 if inverse else 1)*result[i-stride]
        stride *= width
    assert stride == len(row)
    return result


def joint(axes, s, first, base):
    """Store only nonzero Newton coefficients, expand for pointwise reductions."""
    count = prod(axes)
    us = [first+10*i for i in range(count)]
    ns = [value(u << s) for u in us]
    assert s % 4 == 0 and first % 10 == 1 and 12*(11*us[-1]**2)**6 < 1 << (2*s+2)
    live = {0: base}
    active = []
    for j in range(1, 6*s+1):
        points = transform([live.get(t, 0) for t in range(count)], axes)
        residues = [x*x % n for x, n in zip(points, ns)]
        coeffs = transform(residues, axes, inverse=True)
        live = {t: x for t, x in enumerate(coeffs) if x}
        active.append(len(live))
        if j == 2*s:
            saved = residues
    scale = 1 if base == 5**11 else 11
    final = transform([live.get(t, 0) for t in range(count)], axes)
    decisions = [(pow(x, 968*scale*u**6, n)+pow(y, 2*scale*u**2, n)) % n == 0
                 for u, n, x, y in zip(us, ns, final, saved)]
    assert decisions == [pow(5, (n-1)//2, n) == n-1 for n in ns]
    assert decisions == [bool(fmpz(n).is_prime()) for n in ns]
    first_full = active.index(count)
    assert all(n == count for n in active[first_full:])
    return sum(decisions), first_full+1, sum(active), len(active)*count


def local_checks():
    """Exact mixed differences and cleared divided differences on a small grid."""
    s = 112
    shift = 2*s+2
    labels = [value((1+10*i) << s) for i in range(32)]
    for base, j, lost in [(5**11, 5, 0), (5, 9, 4)]:
        modulus = 1 << (shift if lost == 0 else 3*shift-2)
        power = base**(1 << j)
        qs, rs = zip(*(divmod(power, n) for n in labels))
        for i, (q, r, n) in enumerate(zip(qs, rs, labels)):
            z = (11*(1+10*i)**2) << shift
            inverse = 1 if lost == 0 else 1+z+z*z
            assert n*inverse % modulus == 1 and q % modulus == (power-r)*inverse % modulus
        for axes in ((32,), (2, 16), (4, 8), (2, 2, 2, 2, 2)):
            mixed = transform(qs, axes, inverse=True)
            assert transform(mixed, axes) == list(qs)
            assert all(0 < abs(x) < modulus for x in mixed)
            actual = transform(rs, axes, inverse=True)
            assert all(x % modulus != 0 for x in actual)
        checked = 0
        for length in range(2, 11):
            for indices in combinations(range(10), length):
                numer = factorial(9)
                multipliers = [numer//prod(i-k for k in indices if i != k) for i in indices]
                qsum = sum(qs[i]*w for i, w in zip(indices, multipliers))
                assert 0 < abs(qsum) < modulus
                if length > lost+1:
                    assert sum(rs[i]*w for i, w in zip(indices, multipliers)) % modulus
                checked += 1
        print("Base, checkpoint, nonzero divided differences", base, j, checked)


def scale():
    log2 = arb(2).log()
    step = 2*S+2
    assert WIDTH == 1 << 25 and FIRST+10*(WIDTH-1) < 10*(1 << 27)
    for seed, j, low, high, error, index_bits, span, lost in (
        (11, 24, 96_317_568, 96_317_572, 1, 24, 786_432, 0),
        (1, 28, 291_095_014, 291_095_018, 70_000_000, 25, 2_000_000, 4),
    ):
        modulus_bits = step if lost == 0 else 3*step-2
        for u in (FIRST, FIRST+10*(WIDTH-1)):
            size = (seed*(1 << j)*arb(5).log()/log2-6*S-arb(21296*u**6).log()/log2)
            assert low < size < high
        assert high-4*S+2 < error
        order = 1 << index_bits
        # K! / 2^(27K) > 2^((index_bits-28.5)K) at the largest K.
        assert low+(2*index_bits-57)*order//2 > order+error
        assert max(high, order+error)+1 < modulus_bits
        factorial_bits = int(((span*arb(span).log()-span+1)/log2).ceil().unique_fmpz())
        assert factorial_bits+high+1 < modulus_bits
        assert low-27*span > factorial_bits+error
        print("Seed exponent, checkpoint, modulus bits, span, factorial cap",
              seed, j, modulus_bits, span, factorial_bits)
    flags = scan(primes_through(LIMIT), forms(), S, FIRST, WIDTH, LIMIT)
    assert sha256(flags).hexdigest() == "663022c51ee0e1737164cce8473760364227e404059d6693a6770b729390f4f2"
    for span, lost, largest in ((786432, 0, 215963), (2000000, 4, 548527)):
        counts = [flags.count(1, i, i+span) for i in range(0, WIDTH, span)]
        assert sum(counts) == 9_191_709 and max(counts) == largest and min(counts) > lost
        print("Span, blocks, maximum, minimum local slots, segmented slots",
              span, len(counts), max(counts), max(counts)-lost, sum(counts)-lost*len(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec, ctx.threads = 160, 1
    start = process_time()
    local_checks()
    for axes in ((2, 2, 2, 2), (4, 4), (16,)):
        for base in (5**11, 5):
            print("Axes, base, primes, first full, active/possible slots",
                  axes, base, *joint(axes, 112, 1, base))
    scale()
    print("CPU seconds", round(process_time()-start, 3))
