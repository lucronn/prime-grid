"""Odd-root traces of GFN carry coefficients, with floor sums and exact jet ranks."""

from math import gcd, lcm, log, pi
from time import process_time_ns as clock

from gfn_carry_fold import coordinates, direct, fixed_lift, fold, literal
from pell import floor_sum
from quadratic_line_radius_strip_kernel import binary_rank
from structure import primes_through


def split(x, step, order):
    """Least Z divisible by 2A with X times the order dividing Z squared."""
    z = 2*step
    # Only small known smooth inputs in this replay.
    value = x*order
    for p in primes_through(101):
        exponent = 0
        while value % p == 0:
            value //= p
            exponent += 1
        z = lcm(z, p**((exponent+1)//2))
    assert value == 1 and x % z == 0 and z*z % (x*order) == 0
    return z, x//z


def polynomial_trace(x, step, d):
    # Long division over the binary field by 1+z^X.
    poly = literal(x, step)
    quotient = 0
    while poly:
        offset = poly.bit_length()-1-x
        assert offset >= 0
        quotient ^= 1 << offset
        poly ^= ((1 << x)+1) << offset
    return (fold(quotient, d) & 1) ^ (quotient.bit_count() % 2)


def residue_trace(x, step, d):
    trace = fixed = rows = 0
    for a, b, c in coordinates(x, step):
        bit = (-b*c % d) % 2
        trace ^= bit
        fixed ^= bit if a == b else 0
        rows += 1
    assert rows % 2 == 0
    return trace, fixed, rows


def grouped_trace(x, step, d, check=False):
    z, count = split(x, step, d)
    total = blocks = lower = 0
    for a, b, c in coordinates(z, step):
        slope, start = -b*b, -b*c
        upper = floor_sum(count, d*count, slope, start)
        total += upper
        blocks += 1
        if check:
            first = start+(slope-1)*(count-1)//2
            assert first == floor_sum(count, count, slope, start)
            lower += first
            local = 0
            for u in range(count):
                large_a = a+z*u
                large_b = pow(large_a, -1, x)
                carry = (large_a*large_b-1)//x
                digit, v = divmod(start+slope*u, count)
                assert large_b == b+z*v and digit % d == -large_b*carry % d
                local += digit % d
            assert local == first-d*upper
    assert lower % 2 == 0
    return total % 2, blocks


def controls():
    tests = literals = failed = rows = blocks = 0
    for step in (4, 8, 16):
        for weight in (4, 8, 16):
            for odd in range(5, 36, 2):
                if odd % 3 == 0:
                    continue
                x = step*weight*odd
                for d in range(5, odd+1, 2):
                    if odd % d:
                        continue
                    trace, fixed, n = residue_trace(x, step, d)
                    result, groups = grouped_trace(x, step, d, check=True)
                    assert trace == result
                    if x <= 512:
                        assert polynomial_trace(x, step, d) == trace
                        literals += 1
                    tests += 1
                    rows += n
                    blocks += groups
                    failed += fixed != trace
    assert failed and literals
    print("Trace tests, literal divisions, rows, blocks, fixed-only errors",
          tests, literals, rows, blocks, failed)


def collisions():
    results = []
    for p in (7, 19, 31, 97):
        x = (8*p)**2
        traces = []
        for d in (p, p*p):
            start = clock()
            bit, _, rows = residue_trace(x, 8, d)
            middle = clock()
            other, groups = grouped_trace(x, 8, d)
            stop = clock()
            assert other == bit
            traces.append(bit)
            print("Base, order, rows, groups, row and grouped us", 8*p, d, rows, groups,
                  (middle-start)/1000, (stop-middle)/1000)
        results.append((fixed_lift(x, 16), *traces, direct(x, 8)))
    assert results == [(14, 0, 1, 1), (14, 0, 0, 0), (4368, 0, 0, 1), (4368, 0, 0, 0)]
    print("Taylor, prime and square traces, exact bits", results)


def pair_vector(a, b, c, d, m):
    """Clear the nontrivial common denominator using an inverse in the jet ring."""
    word = 0
    for k in range(1, d, 2):
        for j in range(m):
            index = k*m+j
            word ^= 1 << ((c+a*index) % (m*d))
            word ^= 1 << ((c+b*index) % (m*d))
    high = word >> (m*(d-1))
    return word ^ (high*((1 << (m*d))-1)//((1 << m)-1))


def sparse_ranks():
    branches = pairs = ranks = 0
    for m in (1, 2, 4, 8):
        for r in (32, 64, 128):
            for odd in (5, 7, 11, 25, 35, 55):
                x = m*r*r*odd
                y = x//r
                base = 1+r//2
                a0 = base+r*((2-base)*pow(r, -1, odd) % odd)
                b0 = pow(a0, -1, y)
                carry = (a0*b0-1)//y
                last = -b0*carry % r
                branch = range(last+1) if last+1 >= r//2 else range(last+1, r)
                vectors = []
                for t in branch:
                    a = a0+t*y
                    b = b0+((-b0*carry-t) % r)*y
                    c, rem = divmod(a*b-1, x)
                    assert rem == 0 and a != b and b == pow(a, -1, x)
                    assert a % 8 == 1 and b % 8 == 1
                    vectors.append(pair_vector(a, b, c, odd, m))
                rank = binary_rank(vectors)
                assert rank == min(len(branch), m*(odd-1))
                branches += 1
                pairs += len(branch)
                ranks += rank
    print("Sparse branches, pairs, total rank", branches, pairs, ranks)


def full_ranks():
    # Use X=(2p)^24 for small p. The variables here check the smooth-power
    # congruences; they need not themselves label prime candidates.
    tests = pairs = rank_total = 0
    block_tests = block_rows = block_ranks = 0
    for p in (5, 7, 11, 13):
        x = (2*p)**24
        for d in (p, p*p):
            for m in (1, 2, 4, 8):
                modulus = m*d
                z, count = split(x, 8, modulus)
                k = count*modulus
                assert z % k == 0 and k % 8 == 0
                period = 2*max(8, m)
                slope = 4+d*((-3)*pow(d, -1, period) % period)
                if slope < modulus:
                    slope += d*period
                assert modulus <= slope < count
                # Lift the prescribed square roots modulo the two parts of K.
                even = k & -k
                root = 1
                place = period
                while place < even:
                    if (root*root-slope) % (2*place):
                        root += place//2
                    place *= 2
                odd = k//even
                other = 2
                place = p
                while place < odd:
                    delta = (slope-other*other)//place
                    other += place*(delta*pow(2*other, -1, p) % p)
                    place *= p
                a0 = root+even*((other-root)*pow(even, -1, odd) % odd)
                assert (a0*a0-slope) % k == 0 and a0 % d == 2 and a0 % max(m, 8) == 1
                b0 = pow(a0, -1, z)
                vectors = []
                seeds = []
                for target in range(modulus):
                    residue = a0*((1+target*x-a0*b0)//z) % k
                    v, u = divmod(residue, slope)
                    assert max(u, v) < count
                    a, b = a0+z*u, b0+z*v
                    c, rem = divmod(a*b-1, x)
                    assert rem == 0 and c % modulus == target and b == pow(a, -1, x)
                    vectors.append(pair_vector(a, b, c, d, m))
                    seeds.append((a, b, c))
                rank = binary_rank(vectors)
                assert rank == m*(d-1)
                tests += 1
                pairs += len(vectors)
                rank_total += rank
                if d == p*p and m >= 2:
                    for size in (2, p, 2*p):
                        block_ranks += differences(seeds, x, size, p, modulus//(size*p))
                        block_tests += 1
                        block_rows += len(seeds)*size
    print("Full jet tests, pairs, total rank", tests, pairs, rank_total)
    print("Block tests, paired terms, difference rank", block_tests, block_rows, block_ranks)


def differences(seeds, base, size, odd, depth):
    """Use square-root lifts at the block modulus and retest their complete blocks."""
    x = base*size
    modulus = odd*depth
    assert modulus*size*size <= x and x % (modulus*size*size) == 0
    blocks = {}
    for a, b, c in seeds:
        key = -b*c % (size*modulus)
        vector = 0
        for u in range(size):
            first = a+u*base
            second = pow(first, -1, x)
            carry = (first*second-1)//x
            assert second % base == b
            assert (carry+a*((key-b*b*u)//size)) % modulus == 0
            vector ^= pair_vector(first, second, carry, odd, depth)
        blocks[key] = vector
    assert len(blocks) == size*modulus
    rows = [blocks[i] ^ blocks[(i+1) % len(blocks)]
            for i in range(size-1, len(blocks), size)]
    rank = binary_rank(rows)
    assert rank == depth*(odd-1)
    return rank


def dense_flips():
    counts = []
    for odd in (1025, 2049, 4097, 8193, 16385):
        if odd % 3 == 0:
            continue
        x = (1 << 14)*odd
        y = x//32
        for a0 in range(4, y, odd):
            if a0 % 32 != 1:
                continue
            bits = []
            for t in range(32):
                a = a0+t*y
                b = pow(a, -1, x)
                c = (a*b-1)//x
                q = -b*c % odd
                bits.append((q+(-a*c % odd)) % 2)
                assert bits[-1] == (q+16*q//odd) % 2
            counts.append(sum(bits))
    assert min(counts) >= 6
    print("Dense blocks, minimum and maximum contributing pairs", len(counts), min(counts), max(counts))


def trace_bound():
    r = 1 << 24
    n = 1 << 34
    delta = 2.0**-19
    tail = 1/(2*n*delta)
    norm = 4*(1+log(n))/pi
    # Use only 78 extra p-adic digits for the endpoint term.
    assert (1 << 22)-77 >= 78
    geometric = 1+log(r)+r*(2/5**78+1/5**31)
    assert norm < 33 and geometric < 18
    loss = 4*tail+32*delta/(1-tail)+36/r*(33**2+4*33/(1-tail))
    assert loss < .002743
    print("Fejer norm, geometric bound, sign error, unordered fraction",
          norm, geometric, loss, (1-loss)/4, (1+loss)/4)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all trace, lift and rank checks")
    controls()
    collisions()
    sparse_ranks()
    full_ranks()
    dense_flips()
    trace_bound()
