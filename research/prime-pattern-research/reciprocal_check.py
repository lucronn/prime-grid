"""Independent norm-one arithmetic, signed inverse pairs and finite start rank."""

from collections import Counter
from functools import reduce
from itertools import combinations, product
from math import gcd, isqrt, prod
from operator import xor

from overlap import SIEVE
from overlap_check import factor
from primitive import divisors
from reciprocal import B, BLOCKS, M, WIDTH, Y, progression, upper_tau
from structure import primes_through
from theta_decode import MODULI, Field


def multiply(a, b, degree):
    result = 0
    while b:
        if b & 1:
            result ^= a
        a <<= 1
        if a >> degree:
            a ^= (1 << degree) + MODULI[degree]
        b >>= 1
    return result


def power(g, exponent, degree):
    x = 1
    for digit in bin(exponent)[2:]:
        x = multiply(x, x, degree)
        if digit == "1":
            x = multiply(g, x, degree)
    return x


def independent_circles():
    checks = Counter()
    for degree, size in ((4, 5), (8, 17), (12, 65), (50, B)):
        z = Field(degree).generator(size)
        q = 1 << (degree//2)
        assert power(z, size, degree) == 1
        for p, _ in factor(size, primes_through(isqrt(size))):
            assert power(z, size//p, degree) != 1
        positions = (0, 1, B//2, B-2, B-1) if size == B else range(size)
        tags = [power(z, i, degree) for i in positions]
        seen = {0}
        for k in (1, 2):
            for subset in combinations(tags, k):
                s = reduce(xor, subset)
                assert s not in seen
                seen.add(s)
                conjugate = power(s, q, degree)
                assert (multiply(s, conjugate, degree) == 1) == (k == 1)
                if k == 2:
                    a, b = subset
                    assert multiply(conjugate, multiply(a, b, degree), degree) == s
                checks[k] += 1
    print("independent circle singles and pairs", dict(checks))


def valuation(n, cap):
    return min((n & -n).bit_length()-1, cap) if n else cap


def root_bound(a, delta, b, v):
    """Bound the odd roots of a*x^2-delta*x-b modulo 2^v."""
    t = min(valuation(a, v), valuation(b, v))
    if delta % (2**t):
        return 0
    if t == v:
        return 2**(v-1)
    a, delta, b = a >> t, delta >> t, b >> t
    if delta % 2:
        return 2**(t+1)
    if not (a*b) % 2:
        return 0
    s = valuation((delta//2)**2+a*b, v-t)
    return 4*2**(t+s//2)


def quadratic_controls():
    tests = repeated = 0
    for v in range(1, 9):
        modulus = 1 << v
        for a, delta, b in product(range(-4, 5), repeat=3):
            roots = sum((a*x*x-delta*x-b) % modulus == 0 for x in range(1, modulus, 2))
            assert roots <= root_bound(a, delta, b, v)
            tests += 1
            repeated += roots > 4
    print("quadratic checks, more than four odd roots", tests, repeated)


def inverse_pairs():
    totals = Counter()
    for m in BLOCKS:
        d, _, step, starts = progression(m)
        fractions = {(a*pow(b, -1, d)) % d: (a, b)
                     for a in range(-23, 24, 2) for b in (1, 3, 5) if gcd(a, b) == 1}
        for c in starts:
            points = []
            for j in range(5):
                n = c-step*j
                r = (d*d+1-n)//d
                points.extend((r, a) for a in divisors(n) if 1 < a < d)
            for (r, x), (s, y) in product(points, repeat=2):
                totals["ordered pairs"] += 1
                pair = fractions.get(x*y % d)
                if pair is None:
                    continue
                a, b = pair
                h, rem = divmod(b*x*y-a, d)
                assert 1 <= h < b*d and rem == 0
                u, rem = divmod(a*(d-r)-h, x)
                assert rem == 0
                w, rem = divmod(a*(d-s)-h, y)
                assert rem == 0
                delta = a*(s-r)
                assert u*x-w*y == delta
                assert (u*x*x-delta*x-w*a*pow(b, -1, d)) % d == 0
                totals["rational matches"] += 1
                totals["signed inverses"] += abs(a) == b == 1
                totals["cross position"] += r != s
                if not u or not w:
                    assert a == b == 1 and x*y in (d*d-r*d+1, d*d-s*d+1)
                    totals["exception"] += 1
                elif h <= b*isqrt(d):
                    assert 2*x*y >= h*d//b
                    totals["low"] += 1
                else:
                    assert (x*y)**2 > d**3 and (u*w)**2 < (2*25)**4*d
                    t = min(valuation(u, m), valuation(w, m))
                    assert t < m and delta % (1 << t) == 0
                    constant = (w >> t)*(a*pow(b, -1, d) % d)
                    assert ((u >> t)*x*x-(delta >> t)*x-constant) % d == 0
                    assert root_bound(u >> t, delta >> t, constant, m) > 0
                    totals["high"] += 1
    print("inverse controls", dict(totals))


def target_bounds():
    # For low h use 5*b*sqrt(D) times a uniform divisor ceiling.
    low = 3+SIEVE+M//2+upper_tau(3*M//2+1)
    product_bits = M//2+4*SIEVE+2
    t_max = product_bits//2
    # Divide the exact identity before reducing, preserving all m bits.
    assert t_max+1 < 2**(product_bits-M//2)
    high = 7+upper_tau(product_bits)+product_bits
    # Include all numerators, denominators, position pairs and the start charge.
    combined = 1+max(low, high)+3*SIEVE+2*B.bit_length()+29-WIDTH
    double = M//2+upper_tau(3*M//2+1)+29-WIDTH
    assert max(combined, double)+1 < -25_000_000
    print("per choice log2 count caps, joint log2 risk cap", low, high,
          max(combined, double)+1)
    bits = 13_780_000
    assert 2*bits+1 < 27_572_276
    # Count sieve primes by the wheel through 13, adding those six primes.
    ps = primes_through(13)
    count = 6+(Y//prod(ps)+1)*prod(p-1 for p in ps)
    assert count < bits-100
    assert 10*M < SIEVE*Y and 15*45*160 > 100_000
    print("wheel prime-count cap, finite column and recurrence log2 floors",
          count, bits-7, 2*bits-8)


MUL = [[multiply(x, y, 4) for y in range(16)] for x in range(16)]
INV = [0]+[row.index(1) for row in MUL[1:]]


def column_rank(columns):
    basis = {}
    for col in columns:
        v = col.copy()
        for i in range(len(v)):
            if not v[i]:
                continue
            if i not in basis:
                scale = MUL[INV[v[i]]]
                basis[i] = [scale[x] for x in v]
                break
            table = MUL[v[i]]
            v = [x ^ table[y] for x, y in zip(v, basis[i])]
    return len(basis)


def complexity(sequence):
    """Berlekamp–Massey on a finite vector in the degree-four field."""
    current = [1]
    previous = [1]
    length, delay, scale = 0, 1, 1
    for i, x in enumerate(sequence):
        diff = x
        for j in range(1, length+1):
            diff ^= MUL[current[j]][sequence[i-j]]
        if not diff:
            delay += 1
            continue
        saved = current.copy()
        current += [0]*max(0, len(previous)+delay-len(current))
        table = MUL[MUL[diff][INV[scale]]]
        for j, c in enumerate(previous):
            current[j+delay] ^= table[c]
        if 2*length <= i:
            previous, scale = saved, diff
            length, delay = i+1-length, 1
        else:
            delay += 1
    return length


def finite_rank():
    d, length = 2**28, 15*8192
    step, start = 2*d*length, d*d-d+1
    assert 5*length <= 2**20 and gcd(start, 15) == 1
    tags = [power(8, j, 4) for j in range(5)]
    for limit in (16, 32, 64):
        rows = 2*limit**2
        assert rows*15 <= length
        ds = [a for a in range(limit//2+1, limit+1) if gcd(a, 30) == 1]
        columns = []
        for a in ds:
            col = []
            for t in range(a):
                n = start-30*d*t
                col.append(reduce(xor, (tag for j, tag in enumerate(tags)
                                        if (n-step*j) % a == 0), 0))
            columns.append([col[i % a] for i in range(rows)])
        rank = column_rank(columns)
        order = complexity([reduce(xor, row) for row in zip(*columns)])
        lower = sum(sum(gcd(a, j) == 1 for j in range(a)) for a in ds)
        assert rank == len(ds) and lower <= order <= sum(ds)
        print("T, rows, rank, primitive modes, measured recurrence", limit,
              rows, rank, lower, order)


if __name__ == "__main__":
    independent_circles()
    quadratic_controls()
    inverse_pairs()
    target_bounds()
    finite_rank()
