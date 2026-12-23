"""Sparse binary masks for the signed prime strip, with explicit CRT ambiguities."""
from decimal import Decimal, localcontext
from functools import reduce
from hashlib import sha256
from math import comb, isqrt
from operator import xor
from random import Random
from time import process_time

import numpy as np
from flint import ctx, fmpz, fmpz_poly, fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx

from grid_record_ternary_center import COUNT, E, FIRST, LAST, R, sieve_data
from grid_record_ternary_diagonal import (DIGEST, END, LIMIT, PACKED, remainder_tree,
                                         small_primes)
from grid_record_ternary_scan import odd_pairs, root
from grid_record_ternary_witness import decide
from grid_sphere_tree import tree, viewer
from mersenne_grid_selection import LAST as GRID_LAST, WIDTH

BITS = 28
CAP = 8
SIZE = 1 << BITS
BASE = fmpz_mod_poly_ctx(2)
Z = BASE([0, 1])
MODULUS = Z**BITS+Z+BASE([1])
assert MODULUS.is_irreducible() and COUNT < SIZE
FIELD = fq_default_ctx(modulus=MODULUS)
RING = fq_default_poly_ctx(FIELD)


def element(n):
    return FIELD([(n >> i) & 1 for i in range(BITS)])


def number(a):
    return sum(int(c) << i for i, c in enumerate(a.to_list()))


def column(index):
    """224 membership bits for a zero-based position in the strip."""
    assert 0 <= index < SIZE-1
    a = element(index+1)
    return sum(number(a**(2*j+1)) << (BITS*j) for j in range(CAP))


def solve(matrix):
    """Solve a square field system with one augmented column, or report singularity."""
    for i in range(len(matrix)):
        pivot = next((r for r in range(i, len(matrix)) if not matrix[r][i].is_zero()), None)
        if pivot is None:
            return None
        matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
        inv = matrix[i][i].inverse()
        matrix[i] = [c*inv for c in matrix[i]]
        for r, row in enumerate(matrix):
            if r != i and not row[i].is_zero():
                matrix[r] = [x+row[i]*y for x, y in zip(row, matrix[i], strict=True)]
    return [row[-1] for row in matrix]


def split(poly):
    """Split a product of distinct linear factors by the 28 binary trace coordinates."""
    x = RING.gen()
    if not ((x.pow_mod(SIZE, poly)-x) % poly).is_zero():
        return []
    factors = [poly]
    for j in range(BITS):
        if all(f.degree() == 1 for f in factors):
            break
        term = x*(FIELD.gen()**j)
        trace = term
        for _ in range(1, BITS):
            term = (term*term) % poly
            trace += term
        following = []
        for f in factors:
            part = f.gcd(trace)
            if 0 < part.degree() < f.degree():
                following.extend([part, f//part])
            else:
                following.append(f)
        factors = following
    assert all(f.degree() == 1 for f in factors)
    return sorted(number(f[0]/f[1])-1 for f in factors)


def decode(bits, length):
    """Return the unique support of size at most eight compatible with the response."""
    if not bits:
        return []
    sums = [FIELD.zero()]
    for j in range(1, 2*CAP+1):
        if j % 2:
            sums.append(element(bits >> (BITS*(j//2))))
        else:
            sums.append(sums[j//2]**2)
    for size in range(CAP, 0, -1):
        coeffs = solve([sums[i+1:i+size+2] for i in range(size)])
        if coeffs is None:
            continue
        labels = split(RING(coeffs+[FIELD.one()]))
        if len(labels) != size or labels[0] < 0 or labels[-1] >= length:
            return None
        if reduce(xor, map(column, labels), 0) == bits:
            return labels
        return None
    return None


def find_one(parity, length, rng, attempts=10):
    """An odd subset suffices, regardless of sparsity. The callback takes a mask."""
    for trial in range(1, attempts+1):
        a, b = element(rng.randrange(SIZE)), element(rng.randrange(SIZE))
        projection = rng.randrange(SIZE)

        def selected(i):
            high, low = divmod(i, 1 << 14)
            value = number((a**high)*(b**low))
            return (value & projection).bit_count() % 2

        if not parity(selected):
            continue
        lo, hi = 0, length
        calls = trial
        while hi-lo > 1:
            mid = (lo+hi)//2
            if parity(lambda i: lo <= i < mid and selected(i)):
                hi = mid
            else:
                lo = mid
            calls += 1
        return lo, calls
    return None, attempts


def residue_decode(table, length):
    """CRT of collision-free directed position tables, under the eight-mark promise."""
    histograms = []
    product = 1
    for p in small_primes(1000):
        if p < 5:
            continue
        histograms.append((p, table(p)))
        product *= p
        if product > length**(CAP*(CAP+1)//2):
            break
    assert product > length**(CAP*(CAP+1)//2)
    if length == COUNT:
        assert len(histograms) == 127 and sum(p for p, _ in histograms) == 42463
        assert histograms[-1][0] == 727
    size = max(len(odd) for _, odd in histograms)
    assert size <= CAP
    if size == 0:
        return []
    # Coefficients of product (X+i), with nonnegative integer positions i.
    coeffs = [0]*(size+1)
    modulus = 1
    for p, odd in histograms:
        if len(odd) != size:
            continue
        row = [1]
        for i in odd:
            row = [((a*i+b) % p) for a, b in zip(row+[0], [0]+row, strict=True)]
        inv = pow(modulus, -1, p)
        coeffs = [a+modulus*((b-a)*inv % p) for a, b in zip(coeffs, row, strict=True)]
        modulus *= p
    assert modulus > length**CAP
    return sorted(-int(z) for z, _ in fmpz_poly(coeffs).roots())


def directed_table(indices, p):
    result = set()
    for i in indices:
        result.symmetric_difference_update({i % p})
    return result


def visual():
    """Use all 4,096 leaves, then compare with divisor counts and the actual viewer."""
    e, x, q = 27, 427, 243
    labels = range(-19, 20)
    offsets = {abs(x+2*q*j): i for i, j in enumerate(labels)}
    leaves = [offsets[abs(z)] for _, _, z in tree(12) if abs(z) in offsets]
    bits = reduce(xor, map(column, leaves), 0)
    recovered = decode(bits, len(labels))
    values = [(1 << e)-(x+2*q*j)**2 for j in labels]
    assert recovered == [i for i, n in enumerate(values) if odd_pairs(n)]
    assert len(recovered) == CAP
    assert residue_decode(lambda p: directed_table(leaves, p), len(labels)) == recovered
    ts = [t for t in range(1, isqrt(1 << e)+1, 2) if t % 3]
    pixels = dict(zip(ts, viewer(e, ts), strict=True))
    print("Visual example j, N, x, y, prime")
    for i in recovered:
        n, j = values[i], labels[i]
        prime = bool(fmpz(n).is_prime())
        assert prime == bool(pixels[abs(x+2*q*j)])
        row, col = divmod(GRID_LAST-n, WIDTH)
        print(j, n, col, row, prime)
    assert sum(fmpz(values[i]).is_prime() for i in recovered) == 7

    def parity(mask):
        return sum(mask(i) for i in leaves) % 2

    found, calls = find_one(parity, len(labels), Random(107))
    assert found in recovered
    print("Single recovery j, N, calls", labels[found], values[found], calls)
    assert (labels[found], values[found], calls) == (-6, 128022607, 7)


def scaled():
    """Validate across the original family of certificate-sized strips."""
    tests = total = sparse = marks = primes = nonempty = max_calls = 0
    rng = Random(59)
    for e in range(11, 54, 2):
        scale = 1 << e
        radius = isqrt(scale)
        for r in range(2, 18):
            q = 3**r
            if 4*scale >= q**3 or q > 2*radius:
                continue
            x = root(e, q)
            if x % 2 == 0:
                x += q
            a, b = -((radius+x)//(2*q)), (radius-x)//(2*q)
            if b < a:
                continue
            values = [scale-(x+2*q*j)**2 for j in range(a, b+1)]
            support = [i for i, n in enumerate(values) if odd_pairs(n)]
            tests += 1
            total += len(values)
            bits = reduce(xor, map(column, support), 0)
            decoded = decode(bits, len(values))
            if len(support) <= CAP:
                sparse += 1
                assert decoded == support
                assert residue_decode(lambda p: directed_table(support, p), len(values)) == support
                marks += len(decoded)
                for i in decoded:
                    passed = decide(values[i], r)
                    assert passed == bool(fmpz(values[i]).is_prime())
                    primes += int(passed)

            def parity(mask):
                return sum(mask(i) for i in support) % 2

            if support:
                nonempty += 1
                answer, calls = find_one(parity, len(values), rng)
                assert answer in support
                max_calls = max(max_calls, calls)
    assert (tests, total, sparse, marks, primes, nonempty) == (75, 1203, 71, 89, 85, 42)
    print("Strips, labels, sparse, recovered marks, proved primes", tests, total, sparse, marks, primes)
    print("Nonempty single recoveries, worst calls", nonempty, max_calls)


def aliases():
    """Check single-mark CRT collisions against the entire extended sieve."""
    u, v = 10000019, 65521
    assert fmpz(u).is_prime() and fmpz(v).is_prime()
    x, _ = sieve_data()
    primes = [p for p in small_primes(END) if p % 8 in (1, 7)]
    xs = [x % p for p in primes if p <= LIMIT]
    packed = PACKED.read_bytes()
    assert sha256(packed).hexdigest() == DIGEST
    extra = remainder_tree([p for p in primes if p > LIMIT], fmpz(int.from_bytes(packed, "little")))
    xs.extend(map(int, extra))
    offsets = np.array(xs, np.int64)
    moduli = np.array(primes, np.int64)
    scales = np.array([pow(2, E, p) for p in primes], np.int64)
    strides = np.array([2*pow(3, R, p) for p in primes], np.int64)
    for left in (-4082986, -17383749):
        right = left+u
        assert FIRST <= left < right <= LAST and left % 3 != right % 3
        assert (x+(left+right)*pow(3, R, v)) % v == 0
        for j in (left, right):
            t = (offsets+j*strides) % moduli
            assert np.all((scales-t*t) % moduli)
            assert (pow(2, E, v)-(x+2*j*pow(3, R, v))**2) % v == 29599
        print("CRT pair and eligible trial primes", left, right, len(primes))


def estimates():
    """Evaluate the conditional mask error and the earlier rough-cofactor model."""
    with localcontext() as context:
        context.prec = 40
        n = 34869742
        low, high = Decimal(85)/10**9, Decimal(86)/10**9
        square = 3*n*high/LIMIT+Decimal(2)**-100
        empty = (1-low)**n
        excess = 1-sum(comb(n, i)*high**i*(1-high)**(n-i) for i in range(CAP+1))
        missed = ((1+Decimal(32766)/SIZE)/2)**10
        print("Max random miss given a nonempty support", float(missed))
        print("Model, all marks and single mark", float(1-empty-excess-square),
              float((1-empty-square)*(1-missed)))


def main():
    ctx.threads = 1
    start = process_time()
    visual()
    scaled()
    aliases()
    estimates()
    # Exercise both edges of the full label range without assuming real marks there.
    for n in range(CAP+1):
        labels = sorted(Random(911+n).sample(range(COUNT), n))
        if n >= 2:
            labels[0], labels[-1] = 0, COUNT-1
        assert decode(reduce(xor, map(column, labels), 0), COUNT) == labels
        assert residue_decode(lambda p: directed_table(labels, p), COUNT) == labels
    rank = sum(comb(COUNT, i) for i in range(CAP+1))
    print("Information lower bound", (rank-1).bit_length())
    print("CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
