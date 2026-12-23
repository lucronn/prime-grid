"""Check rational prefix interpolation on the screened Proth shift grid."""
from bisect import bisect_left
from itertools import product
from math import gcd, lcm, prod
from statistics import median
from time import process_time

from flint import arb, ctx
from gmpy2 import mpz, popcount

from grid_affine_word_shifts import COUNT, SIZE, bases
from grid_strip_holdout import small_primes


MIN_BITS = 332_204_005
COLUMNS = COUNT//2
LOSS = 16*COLUMNS*(COLUMNS-1)
SAMPLE = 1 << 16
SHARED = 1 << 18


def end_blocks(u, width):
    """Enclose the top bits of u^SIZE with integer bounds, compute the bottom exactly."""
    lo = hi = mpz(u)
    scale = 0
    for _ in range(24):
        lo, hi = lo*lo, hi*hi
        cut = max(0, hi.bit_length()-width-80)
        lo >>= cut
        hi = -((-hi) >> cut)
        scale = 2*scale+cut
    assert lo.bit_length() == hi.bit_length() >= width
    shift = lo.bit_length()-width
    assert lo >> shift == hi >> shift
    bits = scale+lo.bit_length()
    assert bits >= 2*width
    return bits, (lo >> shift, pow(mpz(u), SIZE, mpz(1) << width))


def mixed(number, bits, span):
    """Disjoint windows from the low end. State zero has already absorbed one bit."""
    assert span in (34, 47)
    changes = number ^ (number >> 1)
    mask = changes | (changes >> 1) | (changes >> 2) | (changes >> 3) | (changes >> 4)
    # Edges 2..7 for the glued path, edges 1..6 for a single uninterrupted path.
    offset = span-8 if span == 47 else span-7
    count = bits//span
    starts = ((mpz(1) << (count*span))-1)//((1 << span)-1)
    return popcount((mask >> offset) & starts)


def windows():
    rows = list(bases())
    assert len(rows) == 81 and SIZE == 1 << 24 and COLUMNS == 1 << 18
    assert SIZE*arb(min(rows)).log()/arb(2).log()+32 > MIN_BITS
    assert max(rows) < 2**20
    odd = [b//(b & -b) for b in rows]
    counts = []
    for u in odd:
        _, ends = end_blocks(u, SAMPLE)
        counts.append(tuple(sum(mixed(x, SAMPLE, size) for x in ends) for size in (47, 34)))
    minima = tuple(min(row) for row in zip(*counts))
    sums = tuple(sum(row) for row in zip(*counts))
    assert minima == (2676, 3694) and sums == (218751, 302270)
    print("Per-row samples, minima and sums (47, 34)", minima, sums)

    bits, blocks = end_blocks(lcm(*odd), SHARED)
    shared = tuple(sum(mixed(x, SHARED, size) for x in blocks) for size in (47, 34))
    assert bits == 8_901_022_856 and shared == (10796, 14960)
    print("Shared odd exponent bits and sampled windows", bits, shared)

    # A 5.9 MB complete exponent for the shortest row checks both end extractions.
    full = mpz(7)**SIZE
    bits, (top, bottom) = end_blocks(7, SAMPLE)
    assert bits == full.bit_length() == 47_099_600
    assert top == full >> (bits-SAMPLE) and bottom == full % (mpz(1) << SAMPLE)
    whole = tuple(mixed(full, bits, size) for size in (47, 34))
    assert whole == (970598, 1341866)
    print("Odd part seven, all prefix bits and mixed windows", bits, whole)


def cap(degree, coefficient_bits):
    """Largest number of labels a failing triple's nonzero products could cover."""
    height = coefficient_bits+degree*20*SIZE+16
    assert degree+1 < 2**15 and height < 2**39
    return (27*(3*height+2)+LOSS)//MIN_BITS


def limits():
    for size, degree, pooled_degree in ((8_924_558, 1024, 512), (5_620_572, 640, 256)):
        row = (size+80)//81
        capacity = cap(degree, 1 << 35)
        assert 96*row > 100*capacity
        print("Selected, minimum busiest row, row degree, triple capacity",
              size, row, degree, capacity)
        # Even if 1% of ALL sampled label-states are dropped anywhere, the
        # minimum sum of required omissions exceeds this budget.
        pooled = cap(pooled_degree, 1 << 32)
        row_loss = 2676*size-218751*pooled
        shared_loss = 10796*(size-81*pooled)
        assert 100*row_loss > 2*SAMPLE*size
        assert 100*shared_loss > 2*SHARED*size
        print("Pooled degree, capacity, omitted percentages required (rows, shared)",
              pooled_degree, pooled, 100*row_loss/(2*SAMPLE*size),
              100*shared_loss/(2*SHARED*size))

    # Height of an index recurrence, including the final readout and additive error.
    transfer = 256+(COLUMNS+1)*(256+20)+32_000_001
    polynomial = (1 << 25)+(1 << 20)*18+21+32_000_001
    assert polynomial < transfer < 104_353_000 < 2**27
    assert 3*transfer+2 < MIN_BITS
    print("Index transfer and polynomial heights", transfer, polynomial)


def reduced():
    """Optimize every common numerator over 31 denominators and all 81 error words."""
    size, base = 128, 56
    wheel = prod(small_primes(127))
    indices = []
    labels = []
    for i in range(1, size//4+1):
        n = 1+(base**size << (2*i))
        if gcd(n, wheel*prod(labels)) == 1:
            labels.append(n)
            indices.append(i)
    assert indices == [4, 8, 12, 28] and len(labels) == 4
    modulus = mpz(prod(labels))
    for j, n in zip(indices, labels, strict=True):
        assert pow(4, j, n) == -pow(base**size, -1, n) % n
    basis = [(modulus//n)*pow(modulus//n, -1, n) for n in labels]
    shifts = [sum(a*b for a, b in zip(word, basis)) for word in product((-1, 0, 1), repeat=4)]
    choices = {q: sorted((q*d) % modulus for d in shifts) for q in range(1, 32)}
    assert all(len(set(row)) == 81 for row in choices.values())
    exact, approximate = [], []
    residue = mpz(1)
    exponent = 7**size
    for bit in bin(exponent)[2:]:
        residue = residue*residue*(3 if bit == "1" else 1) % modulus
        exact.append(min(residue, modulus-residue).bit_length())
        best = modulus
        for q, ordered in choices.items():
            target = q*residue % modulus
            index = bisect_left(ordered, target)
            for offset in (ordered[index-1], ordered[index % len(ordered)]):
                p = (target-offset) % modulus
                if 2*p > modulus:
                    p -= modulus
                height = max(abs(p), q)
                if height < best:
                    best, pair = height, (p, q)
        p, q = pair
        assert all((residue-p*pow(q, -1, n)) % n in (0, 1, n-1) for n in labels)
        approximate.append(best.bit_length())
    assert len(exact) == 360 and modulus.bit_length() == 3078
    assert all(residue % n == pow(3, exponent, n) for n in labels)
    assert all(a <= b for a, b in zip(approximate, exact, strict=True))
    results = median(exact[16:]), median(approximate[16:]), min(approximate[16:])
    assert results == (3076, 3066, 3056)
    print("Reduced positions, states, modulus bits", indices, len(exact), modulus.bit_length())
    print("After 16 bits, exact median, optimized median and minimum", *results)

    # Independently count the tested mixed edge patterns directly from binary text.
    text = bin(exponent)[2:]
    for span, start in ((47, 2), (34, 1)):
        direct = 0
        for i in range(len(text) % span, len(text), span):
            direct += len(set(text[i+start:i+start+6])) == 2
        assert direct == mixed(mpz(exponent), len(text), span)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    windows()
    limits()
    reduced()
    print("CPU seconds", round(process_time()-started, 3))
