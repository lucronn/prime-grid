"""Integer cyclic discrepancies, shared divisor weights, and a dyadic sketch."""

from fractions import Fraction
from itertools import product
from math import comb, prod
from random import Random
from time import process_time

from flint import ctx, fmpz

M = 332_192_807
J = 166_096_435
START = 27
BITS = 128
Q = 1 << BITS
RADIX = 114
DEPTH = 4


def cyclic(n, limit):
    """Literal subset counts over X^n=1, packed with enough room to prevent carries."""
    width = comb(n-1, min(limit, (n-1)//2)).bit_length()
    digit = (1 << width)-1
    mask = (1 << (width*n))-1
    parts = [1]+[0]*limit
    for j in range(1, n):
        shift = j*width
        for k in range(min(j, limit), 0, -1):
            v = parts[k-1]
            parts[k] += ((v << shift) & mask) | (v >> (n*width-shift))
    return [1-(-1)**k*((v & digit)-((v >> width) & digit)) for k, v in enumerate(parts)]


def contribution(n, k, d):
    """Integer numerator of the trace contribution from the primitive order d."""
    m, r = divmod(n, d)
    assert not r
    size = k//d
    return int(fmpz(d).euler_phi()-fmpz(d).moebius_mu())*(1-(-1)**size*comb(m-1, size))


def universal(k, d):
    """The same divisor weight for every n=1 mod 2^M, with no n as input."""
    size = k//d
    if not size:
        return 0
    precision = BITS+size.bit_length()-1
    assert precision <= M and d % 2
    m = pow(d, -1, 1 << precision)
    return contribution(d*m, k, d) % Q


def random_tables(seed):
    source = Random(seed)
    return [[source.getrandbits(BITS) for _ in range(RADIX)] for _ in range(DEPTH)]


def weight(tables, j):
    index = j-START
    result = 1
    for table in tables:
        index, digit = divmod(index, len(table))
        result *= table[digit]
    assert index == 0
    return result % Q


def prefix(tables, length):
    """Sum a consecutive prefix of mixed-radix weights in O(radix times depth)."""
    if not tables:
        assert 0 <= length <= 1
        return length
    block = prod(len(t) for t in tables[:-1])
    whole, tail = divmod(length, block)
    last = tables[-1]
    result = sum(last[:whole])*prod(sum(t) for t in tables[:-1])
    if tail:
        result += last[whole]*prefix(tables[:-1], tail)
    return result % Q


def failure(depth, bits):
    """Tail probability of the sum of depth geometric zero counts."""
    return sum(Fraction(comb(bits+j-1, j), 1 << (bits+j)) for j in range(depth))


def arithmetic_checks():
    compared = composite = repeated = multiple = total = 0
    for n in range(3, 258, 2):
        end = 1 << (((n-1).bit_length()+1)//2)
        assert end < n and end**2 >= n
        obs = cyclic(n, end)
        divisors = [d for d in range(2, end+1) if n % d == 0]
        for k, value in enumerate(obs):
            assert value*n == sum(contribution(n, k, d) for d in divisors if d <= k)
            compared += 1
        powers = [1 << j for j in range(end.bit_length())]
        first = next((k for k in powers if obs[k]), None)
        assert (first is None) == bool(fmpz(n).is_prime())
        if first is not None:
            composite += 1
            assert first//2 < min(divisors) <= first
            assert obs[first] == sum(d <= first for d in divisors)
            repeated += any(n % (d*d) == 0 for d in divisors)
            multiple += obs[first] > 1
        total += 1
    print("Odd inputs, all coefficients, composites, repeated, multiple", total, compared,
          composite, repeated, multiple)


def shared_checks():
    # Use the actual low binary digits on smaller numbers with known divisors.
    tables = random_tables(2026121811)
    cnt = hits = variants = 0
    for n in [1+(29*(3073+6*i)**2 << 193) for i in range(256)]:
        divisors = [d for d in range(3, 1025, 2) if n % d == 0]
        x = y = 0
        for j in range(11):
            k = 1 << j
            numerator = sum(contribution(n, k, d) for d in divisors)
            assert numerator % n == 0
            raw = numerator//n
            common = sum(universal(k, d) for d in divisors)
            assert raw % Q == common % Q
            a = weight(tables, j+START)
            x += raw*a
            y += common*a
            cnt += 1
        assert x % Q == y % Q
        hits += bool(divisors)
        variants += bool(x % Q)
    for j in (1, 17, 114, 115, 513, 13161):
        assert prefix(tables, j) == sum(weight(tables, k+START) for k in range(j)) % Q
    print("Transferred coefficients, inputs with divisors, sketch hits", cnt, hits, variants)


def probability_checks():
    cases = 0
    for bits in range(1, 5):
        for levels in range(1, DEPTH+1):
            size = 1 << bits
            zeros = sum(prod(choices) % size == 0 for choices in product(range(size), repeat=levels))
            assert failure(levels, bits) == Fraction(zeros, size**levels)
            cases += 1
    # Two nontrivial dimensions, all 2 by 2 tensors and all weights over Z/4.
    counts = 0
    for row in product(range(4), repeat=4):
        if not any(row):
            continue
        at_risk = 2 if any(x % 2 for x in row) else 1
        zeros = 0
        for a, b, c, d in product(range(4), repeat=4):
            z = (a*row[0]+b*row[1])*c+(a*row[2]+b*row[3])*d
            zeros += z % 4 == 0
        assert Fraction(zeros, 256) <= failure(2, at_risk)
        counts += 1
    largest = 29*(3073+6*((1 << 26)-1))**2
    assert largest < (1 << 63) and 2*J == M+63 and BITS+J < M
    assert (M+63)//26 < 1 << 24 and J-START+1 < RADIX**DEPTH
    bound = failure(DEPTH, BITS-23)
    assert bound*12_824_929 < Fraction(1, 1 << 66)
    print("Scalar, matrix cases, per-vector and whole-list bound", cases, counts,
          float(bound), float(bound*12_824_929))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    arithmetic_checks()
    shared_checks()
    probability_checks()
    print("Internal CPU", process_time()-start)
