"""Product-wide cycle multiplicities in characteristic two and three."""
from collections import Counter
from functools import cache
from math import gcd, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz, nmod_mat, nmod_poly

from grid_parallel_sqjoint import halves
from grid_parallel_sqsplits import v_at


def valuation(n, base):
    assert n > 0
    exponent = 0
    while n % base == 0:
        n //= base
        exponent += 1
    return exponent


def direct(n, multiplier):
    """Walk every cycle, including zero."""
    marked = bytearray(n)
    counts = Counter()
    for first in range(n):
        if marked[first]:
            continue
        x, length = first, 0
        while not marked[x]:
            marked[x] = 1
            x = multiplier*x % n
            length += 1
        assert x == first
        counts[length] += 1
    return counts


def dense(n, multiplier, q, factors):
    """Independent multiplicities by polynomial division."""
    matrix = nmod_mat(n, n, q)
    for x in range(n):
        matrix[multiplier*x % n, x] = 1
    poly = matrix.charpoly()
    result = []
    for factor in factors:
        count = 0
        while not poly % factor:
            poly //= factor
            count += 1
        result.append(count)
    return tuple(result)


@cache
def local(p, exponent):
    """Compute cycle lengths modulo a prime power for reduced examples."""
    order = p-1
    for factor, _ in fmpz(order).factor():
        factor = int(factor)
        while order % factor == 0 and pow(5, order//factor, p) == 1:
            order //= factor
    counts = Counter({1: 1})
    for j in range(1, exponent+1):
        if pow(5, order, p**j) != 1:
            order *= p
        assert pow(5, order, p**j) == 1
        counts[order] += p**(j-1)*(p-1)//order
    return counts


def combine(factors):
    """CRT product of permutations, retaining lengths and multiplicities."""
    counts = Counter({1: 1})
    for p, exponent in factors.items():
        merged = Counter()
        for left, a in counts.items():
            for right, b in local(p, exponent).items():
                merged[lcm(left, right)] += a*b*gcd(left, right)
        counts = merged
    return counts


def power(counts, k):
    result = Counter()
    for length, count in counts.items():
        split = gcd(length, k)
        result[length//split] += count*split
    return result


def read(counts, ell):
    q = 5-ell
    u = w = 0
    for length, count in counts.items():
        mass = count*q**valuation(length, q)
        u += mass
        if length % ell == 0:
            w += mass
    return u, w


def verify(n, counts, ell, s, marked, walk=False):
    """Check both extraction formulas against an independent prime list."""
    q, d = 5-ell, ell**s
    k = d//ell
    assert sum(length*c for length, c in counts.items()) == n
    shifted = power(counts, k)
    u, w = read(shifted, ell)
    if walk:
        multiplier = pow(5, k, n)
        assert shifted == direct(n, multiplier)
        if n < 200:
            x = nmod_poly([0, 1], q)
            roots = (x-1, x+1 if q == 3 else x*x+x+1)
            assert (u, w) == dense(n, multiplier, q, roots)
            if ell == 2:
                factor = x**(d//4)+x**(d//8)-1
            else:
                factor = x**(2*k)+x**k+1
            assert factor.factor() == (1, [(factor, 1)])
            assert (w//k,) == dense(n, 5, q, [factor])
    assert w % k == 0 and (u-w) % 12 == 1
    assert (w//k) % (u-w) == 0
    expected = sorted(valuation(p-1, q) for p in marked)
    assert bool(w) == bool(marked)
    if w:
        assert valuation(w, q) == expected[0]
    digits = sum(q**j for j in expected)
    assert digits < d and len(set(expected)) == len(expected)
    assert w//k * pow(u-w, -1, d) % d == digits
    assert sum(c for length, c in counts.items() if length % d == 0) % 12 == len(marked) % 12
    return u, w, digits


def controls():
    # Small dense matrices and two products with two marked primes.
    tests = ((13, 2, 3), (13**2, 2, 3), (13, 3, 2), (13**2, 3, 2),
             (37, 3, 2), (73, 3, 2), (97, 2, 5), (97*13**2, 2, 5),
             (2917*13, 3, 6), (97*577*13, 2, 5), (433*2917, 3, 3))
    for n, ell, s in tests:
        factors = {int(p): e for p, e in fmpz(n).factor()}
        marked = [p for p in factors if (p-1) % ell**s == 0]
        counts = combine(factors)
        assert counts == direct(n, 5)
        answer = verify(n, counts, ell, s, marked, walk=True)
        if len(marked) == 2:
            print("Direct product, base, (u,w,digit sum)", n, ell, answer)


def grid():
    windows = shared = positive = multiple = mixed = largest = 0
    for height in range(7, 34, 2):
        groups = halves(height)
        labels = groups[2]+groups[3]
        factors = [{int(p): e for p, e in label.n.factor()} for label in labels]
        primes = {int(label.n) for label in labels if label.n.is_prime()}
        thresholds = {2: min(a.a for a in groups[2]), 3: min(a.b for a in groups[3])}
        for i in range(len(labels)-2):
            chosen = [int(label.n) for label in labels[i:i+3]]
            n = prod(chosen)
            combined = Counter()
            for individual in factors[i:i+3]:
                combined.update(individual)
            assert prod(p**e for p, e in combined.items()) == n
            shared += any(gcd(x, n//x) > 1 for x in chosen)
            counts = combine(combined)
            largest = max(largest, n.bit_length())
            for ell, s in thresholds.items():
                marked = [x for x in chosen if x in primes and (x-1) % ell**s == 0]
                assert all(p in marked and e == 1 for p, e in combined.items()
                           if (p-1) % ell**s == 0)
                u, w, digits = verify(n, counts, ell, s, marked)
                positive += bool(w)
                multiple += len(marked) > 1
                if len(marked) > 1:
                    print("Two marks, height, first r, base, digits, valuation",
                          height, labels[i].r, ell, digits, valuation(w, 5-ell))
            mixed += i < len(groups[2]) <= i+2
            windows += 1
    print("Windows, mixed, shared, positive tests, multiple tests, max bits",
          windows, mixed, shared, positive, multiple, largest)


def target():
    log3 = arb(3).log()/arb(2).log()
    split2, split3 = 26_198_776, 26_198_798
    s2, s3 = 166_096_510, 104_795_194
    assert 4*v_at(split2)+2 == s2 > 4*v_at(split2+1)+2
    assert 4*split3+2 == s3
    for ell, s, b in ((2, s2, 4*split2+2), (3, s3, 4*v_at(split3)+2)):
        q = 5-ell
        bound = (s-b*log3 if ell == 2 else s*log3-b)
        gap = bound + (1-arb(q)**-4).log()/arb(2).log()
        assert gap > 1
        print("Base, threshold, last digit, spare bits", ell, s, b, gap)
    bits = 2*(s2+int((s3*log3).ceil().unique_fmpz()))
    print("Bytes for four bit-packed reduced integers", (bits+7)//8)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    started = process_time()
    target()
    controls()
    grid()
    print("CPU seconds", round(process_time()-started, 4))
