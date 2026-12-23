"""Bound and test one common polynomial in the varying radix."""
from math import gcd, lcm, prod, sqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_heritage_slot import D, FIRST, STOP, W, survivors


def floor(x):
    return int(x.floor().unique_fmpz())


def leading_bits(keep):
    """Classify the second significant bit via a certified quadratic log expansion."""
    width, scale = 1 << 10, 1 << 44
    delta = np.arange(width, dtype=np.int64)
    ln2 = arb(2).log()
    slope = (2*D-4)/ln2
    threshold = arb(1.5).log()/ln2
    cut = floor(scale*threshold)
    error = 1 << 22
    assert 2+width+width**2+scale*slope*(arb(width)/FIRST)**3/3 < error
    assert scale*(1+slope*width/FIRST) < 1 << 62
    counts = [0, 0]
    lower = [arb(0), arb(0)]
    upper = arb(0)
    refined = 0
    assert (STOP-FIRST) % width == 0
    for a in range(FIRST, STOP, width):
        base = W*a*a
        anchor = floor(scale*(D-2)*arb(base).log()/ln2) % scale
        linear = floor(scale*slope/a)
        quadratic = floor(scale*slope/(2*a*a))
        phase = (anchor+delta*(linear-delta*quadratic)) % scale
        ones = phase > cut
        uncertain = (phase < error) | (phase > scale-error) | (abs(phase-cut) < error)
        mask = keep[a-FIRST:a-FIRST+width]
        for i in np.flatnonzero(uncertain & mask):
            log = (D-2)*arb(W*(a+int(i))**2).log()/ln2
            fraction = log-floor(log)
            assert fraction < threshold or fraction > threshold
            ones[i] = fraction > threshold
            refined += 1
        total = int(mask.sum())
        high = int((mask & ones).sum())
        low_log = arb(base-1).log()/ln2
        upper += total*arb(W*(a+width-1)**2+1).log()/ln2
        for c, size in enumerate((total-high, high)):
            counts[c] += size
            lower[c] += size*low_log
    assert counts == [3_672_707, 2_607_287]
    assert floor(max(lower)) == 582_758_221
    assert floor(sum(lower)) == 996_463_224 and upper < 996_463_627
    print("First updates 9, 27, boundary refinements", *counts, refined)
    print("Lower log2 products by class", *(x.str(18) for x in lower))
    print("Kernel log2 height bracket", sum(lower).str(18), upper.str(18))
    print("Dense fixed-width TB, mixed first update and kernel",
          floor(max(lower))*D/8e12, floor(sum(lower))*D/8e12)


def order():
    value = lcm(*(int(p-1)*int(p)**(e-1) for p, e in fmpz(W).factor()))
    for p, e in fmpz(value).factor():
        for _ in range(e):
            if pow(3, value//int(p), W) != 1:
                break
            value //= int(p)
    assert pow(3, value, W) == 1
    assert all(pow(3, value//int(p), W) != 1 for p, _ in fmpz(value).factor())
    return value


def normalized(keep):
    assert order() == 673_117_449_175_584_000
    assert 3**128 > W*(STOP-1)**2
    assert (1 << 27)*arb(3).log() < D*arb(W*FIRST**2).log()-arb(4).log()
    assert 1 << 158 < W*FIRST**2 < W*(STOP-1)**2 < 1 << 159
    assert 2*159+23 < 3*158
    assert 2**9 > 2*159+21
    assert 3**(2*128) > D*(1 << (2*159))
    print("Ten-layer sharing bounds, identical inputs and equal squares",
          10*sqrt(int(keep.sum())), 10*sqrt(2*int(keep.sum())))
    lower = (D-2)*arb(W*FIRST**2).log()/arb(2).log()
    assert floor(lower) == 332_192_492
    digits = set()
    prefixes = set()
    for i in np.flatnonzero(keep[:4096])[:1024]:
        b = W*(FIRST+int(i))**2
        log = (D-2)*arb(b).log()/arb(2).log()
        exponent = floor(arb(2)**(log-floor(log)+7))
        prefixes.add(exponent)
        assert 128 <= exponent < 256
        n = 3**exponent
        row = []
        while n:
            n, r = divmod(n+b//2, b)
            row.append(r-b//2)
        assert sum(x*b**i for i, x in enumerate(row)) == 3**exponent
        digits.add(tuple(row))
    assert len(digits) == 1024
    print("Distinct step-seven prefixes and digit vectors", len(prefixes), len(digits))


def multiply(f, g):
    """Negacyclic product of integer coefficient arrays."""
    degree = len(f)
    z = [0]*degree
    for i, x in enumerate(f):
        for j, y in enumerate(g):
            if i+j < degree:
                z[i+j] += x*y
            else:
                z[i+j-degree] -= x*y
    return z


def evaluation(f, b):
    return sum(x*b**i for i, x in enumerate(f)) % (1+b**len(f))


def crt_plan(bases, degree):
    one = [1]+[0]*(degree-1)
    generator, inverse = one, one
    numerators = []
    for b in bases:
        factor = [b, -1]+[0]*(degree-2)
        generator = multiply(generator, factor)
        inverse = multiply(inverse, [b**i for i in reversed(range(degree))])
        numerators.append(factor)
    modulus = prod(1+b**degree for b in bases)
    assert multiply(generator, inverse) == [modulus]+[0]*(degree-1)
    bounds = prod(b-1 for b in bases), prod(b+1 for b in bases)
    assert bounds[0] <= max(map(abs, generator)) <= bounds[1]
    basis = []
    for i, b in enumerate(bases):
        cofactor = one
        for j, factor in enumerate(numerators):
            if i != j:
                cofactor = multiply(cofactor, factor)
        scale = pow(evaluation(cofactor, b), -1, 1+b**degree)
        basis.append([scale*x for x in cofactor])

    def pack(values):
        f = [sum(a*x for a, x in zip(values, col)) for col in zip(*basis)]
        rounded = [(2*x+modulus)//(2*modulus) for x in multiply(f, inverse)]
        result = [x-y for x, y in zip(f, multiply(rounded, generator))]
        assert 2*max(map(abs, result)) <= bounds[1]
        assert [evaluation(result, b) for b in bases] == list(values)
        return result

    return pack


def reduced():
    # These labels share the rational prime 5. Their evaluation ideals are comaximal.
    pack = crt_plan([2, 8], 2)
    vectors = {tuple(pack([a, b])) for a in range(5) for b in range(65)}
    assert len(vectors) == 325 and gcd(5, 65) == 5
    degree = 8
    bases = [16*t*t for t in range(1, 7)]
    pack = crt_plan(bases, degree)
    exponents = [b**(degree-2) for b in bases]
    rows = []
    for j in range(min(e.bit_length() for e in exponents)):
        powers = [e >> (e.bit_length()-1-j) for e in exponents]
        values = [pow(3, k, 1+b**degree) for b, k in zip(bases, powers)]
        shared = pack(values)
        if j:
            square = multiply(rows[-1], rows[-1])
            for b, k, value in zip(bases, powers, values):
                scalar = 3 if k % 2 else 1
                assert scalar*evaluation(square, b) % (1+b**degree) == value
        rows.append(shared)
    print("Reduced mixed CRT states, first five heights in bits", len(rows),
          [max(map(abs, f)).bit_length() for f in rows[:5]])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    live = survivors()
    leading_bits(live)
    normalized(live)
    reduced()
    print("CPU seconds", process_time()-start)
