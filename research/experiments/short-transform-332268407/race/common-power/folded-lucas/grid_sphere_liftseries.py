"""Evaluate the lifted count by one Lambert sieve and unitary convolutions."""
from collections import defaultdict
from math import gcd, isqrt, prod
from random import Random
from statistics import median
from time import process_time

from flint import ctx, fmpz

from grid_sphere_bandrotate import candidate
from grid_sphere_shortlift import DEPTH, R
from grid_strip_holdout import small_primes


def forbidden_rows(maximum, q):
    """Each off-class divisor contains at least one off-class prime."""
    for p in small_primes(isqrt(maximum)):
        if p != 2 and p % q != 1:
            yield p


class LiftSeries:
    """Coefficients indexed by j at the odd numbers 1+Q*j, Q=2^(depth+1)."""

    def __init__(self, depth, last):
        self.depth = depth
        q = self.q = 2 << depth
        self.support = bytearray([1])*(last+1)
        self.pairs = defaultdict(list)
        maximum = 1+last*q
        for d in forbidden_rows(maximum, q):
            # d*e=1 mod Q, taking the smaller of the two divisors first.
            e = d+(pow(d, -1, q)-d) % q
            first = d*e//q
            if first <= last:
                self.support[first::d] = bytes(1+(last-first)//d)
        # Both inputs have compressed indices. Store each nontrivial
        # unordered unitary divisor pair exactly once.
        for d in range(1+q, isqrt(maximum)+1, q):
            for e in range(d+q, maximum//d+1, q):
                if gcd(d, e) == 1:
                    self.pairs[d*e//q].append((d//q, e//q))

    def weight(self, index):
        """The T-fold unitary convolution of n times the support bit."""
        if not self.support[index]:
            return 0
        if index == 0:
            return 1
        # Including 1 and n gives exactly 2^omega ordered unitary pairs.
        half = 1+len(self.pairs.get(index, ()))
        assert half & (half-1) == 0
        return (1+self.q*index) << (self.depth*half.bit_length())

    def coefficient(self, index):
        if index == 0:
            return 1
        result = 1+self.weight(index)
        for i, j in self.pairs.get(index, ()):
            result += self.weight(i)+self.weight(j)
        return result


def affine_support(start, step, size, depth):
    """Extract only the Lambert support on start+step*i for i in [0,size)."""
    q = 2 << depth
    assert start % q == 1 and step % q == 0
    support = bytearray([1])*size
    maximum = start+(size-1)*step
    for d in forbidden_rows(maximum, q):
        common = gcd(step, d)
        if start % common:
            continue
        period = d//common
        first = -(start//common)*pow(step//common, -1, period) % period
        minimum = max(0, (d*d-start+step-1)//step)
        first = minimum+(first-minimum) % period
        if first < size:
            support[first::period] = bytes(1+(size-1-first)//period)
    return support


def controls():
    literal = 0
    compared = 0
    mixed = 0
    rng = Random(81923)
    for depth in range(1, 7):
        t = 1 << depth
        q = 2*t
        last = 131_072//q
        table = LiftSeries(depth, last)
        for j in range(1, 121//q+1):
            n = 1+q*j
            direct = sum(x*(pow(x, t, n*n)+1)**2 % (n*n) == 0 for x in range(n*n))
            assert table.coefficient(j) == direct
            literal += 1
        for j in range(last+1):
            n = 1+q*j
            if j > 500 and rng.randrange(8):
                continue
            marked = [int(p)**e for p, e in fmpz(n).factor() if (p-1) % q == 0]
            expected = prod(1+t*pe for pe in marked)
            assert table.coefficient(j) == expected
            assert bool(table.support[j]) == (prod(marked) == n)
            compared += 1
            mixed += bool(marked) and prod(marked) != n
        for step in (1, 3, 11, 15):
            begin = rng.randrange(5)
            projected = affine_support(1+q*begin, q*step, 49, depth)
            assert projected == table.support[begin:begin+49*step:step]
    assert mixed > 0
    print("Literal counts, local comparisons, mixed cases", literal, compared, mixed)


def elapsed(function):
    timings = []
    for _ in range(3):
        start = process_time()
        result = function()
        timings.append(process_time()-start)
    return result, round(1000*median(timings), 4)


def euler(values):
    return bytearray(pow(3, n//2, n) == n-1 for n in values)


def dense_comparison():
    """Each 1 mod 6 address j<Q yields a Proth candidate with a known sign."""
    for depth in (11, 13, 15, 17):
        q = 2 << depth
        indices = range(1, q, 6)
        values = [1+q*j for j in indices]
        direct, direct_ms = elapsed(lambda: euler(values))
        # No two divisors >1 that are 1 mod Q fit inside this prefix.
        flags, series_ms = elapsed(lambda: LiftSeries(depth, q-1).support[1:q:6])
        assert flags == direct
        print("Dense depth, labels, hits, Euler and Lambert ms", depth, len(values),
              sum(flags), direct_ms, series_ms)


def rotation_comparison():
    """Use all admissible coefficients of several small shortlift rotations."""
    for r in (15, 16, 17):
        step = 6 << (r+10)
        first = 1 if r % 2 else 5
        values = [candidate(r, 2, -3, c) for c in range(first, 1 << (r-11), 6)]
        q = 2 << r
        start, size = values[0], len(values)
        direct, direct_ms = elapsed(lambda: euler(values))
        flags, projected_ms = elapsed(lambda: affine_support(start, step, size, r))
        assert flags == direct
        last = values[-1]//q
        table, series_ms = elapsed(lambda: LiftSeries(r, last))
        for n, hit in zip(values, flags, strict=True):
            assert table.coefficient(n//q) == 1+(hit*n << r)
        print("Rotation r, labels, hits, prefix, Euler, Lambert and affine ms", r,
              size, sum(flags), last+1, direct_ms, series_ms, projected_ms)


def scale():
    # N > 2^(2R+4), Q = 2^(DEPTH+1), d=Q+1 < 2^(DEPTH+2).
    index_bits = 2*R+4-(DEPTH+1)
    sieve_bits = R+2
    pair_bits = index_bits-2*(DEPTH+2)
    assert (index_bits, sieve_bits, pair_bits) == (332192682, 166096405, 332192424)
    # The central binomial bound gives pi(2^s) >= (2^s-s-1)/s.
    # Remove a full residue class and even the whole 110-million wheel.
    s = sieve_bits
    assert 4*s < 3*(1 << 28) and s > 100
    assert s+1+s*110_000_000 < 1 << 60 and DEPTH+1 >= 100
    print("Lower exponents for prefix bytes, sieve slots, prime rows, stored pairs",
          index_bits, sieve_bits, s-28, pair_bits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    controls()
    dense_comparison()
    rotation_comparison()
    scale()
