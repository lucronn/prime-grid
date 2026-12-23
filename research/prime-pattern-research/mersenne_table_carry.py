"""Reuse one random carry table across exact Mersenne square and product trajectories."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import exp, gcd
from random import Random

from mersenne_folded_correction import N, Q, window_candidates
from mersenne_radix_five import P31, P61, direct, origins, value

HEIGHT = 128
BENCHMARK = 389_151_821
# The native 61-bit CRT quotient uses a single lazy fold after adding 2^60.
LIMIT = Q//2-8*P31


def parameters(width, bits):
    """Select enough midpoint spacing for the worst tripled, centered CRT carry."""
    half_spacing = Fraction(1, 2 << bits)
    radius = 3*(1 << (91-2*width))+2
    base = 1 << width
    rho = Fraction(radius, base)
    if rho >= half_spacing:
        raise ValueError("uncertain digit spans two thresholds")
    mean = half_spacing + 2*half_spacing**2 + 2*half_spacing**3
    moment = Fraction(1, 4) + (rho+half_spacing)**2
    perturbation = Fraction(2*base+1, base**2)
    return mean, moment, perturbation


def sums(n, p, t):
    """Total weight, sum of squared weights and a maximum for one output."""
    v = 1 << ((2*p+t)//n)
    return v*(2*n-1-t), v*v*(4*n-3*(t+1)), v*(1+(t < n-1))


def fits(n, p, bits, repeats=1):
    if repeats < 1 or n % repeats:
        raise ValueError("table period must divide the transform length")
    mean, moment, perturbation = parameters(p//n, bits)
    for t in {0, (-2*p) % n}:
        total, squares, bound = sums(n, p, t)
        margin = LIMIT - (mean+perturbation)*total - 2*repeats*bound
        variance_term = 4*moment**2*squares
        tail_term = 4*(1+mean)*bound*margin/3
        if margin <= 0 or margin**2 < HEIGHT*repeats*(variance_term+tail_term):
            return False
    return True


def effective_bits(width, bits):
    return min(bits, 11+3*(width-35))


def cutoff(bits, repeats=1):
    # At each width the two peak weights are nondecreasing up to the next width.
    end = 35*N-1
    for width in range(35, 39):
        active = effective_bits(width, bits)
        lo, hi = width*N-1, (width+1)*N
        while hi-lo > 1:
            mid = (lo+hi)//2
            if fits(N, mid, active, repeats):
                lo = mid
            else:
                hi = mid
        if lo >= width*N:
            assert end == width*N-1 and fits(N, width*N, active, repeats)
            end = lo
    return end


def profile():
    from bisect import bisect_right

    selected = window_candidates()
    assert all(gcd(p, N) == 1 for p in selected)
    for bits, repeats in ((6, 1), (8, 1), (10, 1), (12, 1), (14, 1), (16, 1),
                          (8, 8), (16, 8), (8, 128)):
        end = cutoff(bits, repeats)
        count = bisect_right(selected, end)
        steps = sum(selected[:count])
        print("table bits", bits, "repeat", repeats, "through", end, "count", count,
              "steps", steps, "benchmark", fits(N, BENCHMARK, bits, repeats),
              "table bytes", N*bits//(8*repeats))
    print("union bound", 2**75*exp(-HEIGHT))


def split(x, base):
    carry = (x+base//2)//base
    return x-base*carry, carry


def shift(digit, base, threshold, levels):
    return (digit*(2*levels)+(2*threshold+1)*base)//(base*2*levels)


def recode(raw, e, table, levels, scale=1):
    """Choose the high carry before the incoming carry for its pair is known."""
    n = len(raw)
    base = [1 << (e[i+1]-e[i]) for i in range(n)]
    partial = []
    for i in range(0, n, 2):
        low, mid = split(scale*raw[i], base[i])
        high, outgoing = split(scale*raw[i+1]+mid, base[i+1])
        correction = shift(high, base[i+1], table[i+1], levels)
        partial.append((low, high-base[i+1]*correction, outgoing+correction))
    digits = []
    for j, (low, high, _) in enumerate(partial):
        low, extra = split(low+partial[j-1][2], base[2*j])
        correction = shift(low, base[2*j], table[2*j], levels)
        digits.extend([low-base[2*j]*correction, high+extra+correction])
    assert value(digits, e) == scale*value(raw, e) % ((1 << e[-1])-1)
    return digits


def moments():
    """Enumerate ambiguous bins on small grids, including negative endpoint choices."""
    tested = 0
    for bits in range(1, 6):
        levels = 1 << bits
        base = 8*levels
        radius = 3
        eps = Fraction(1, 2*levels)
        second = Fraction(1, 4)+(eps+Fraction(radius, base))**2
        for digit in range(base):
            centers, radii, worst = [], [], []
            for t in range(levels):
                low = digit-base*shift(digit+radius, base, t, levels)
                high = digit-base*shift(digit-radius, base, t, levels)
                assert -base <= low <= high <= base
                centers.append(Fraction(low+high, 2*base))
                radii.append(Fraction(high-low, 2*base))
                worst.append(Fraction(max(low**2, high**2), base**2))
            assert abs(sum(centers)) <= levels*eps
            assert sum(map(abs, centers)) <= levels*(Fraction(1, 2)+eps**2)
            assert sum(radii) <= levels*eps
            assert sum(worst) <= levels*second
            tested += 1
    print("digit laws", tested)


def controls():
    # Counterexample for the tighter canonically centered margin under a lazy fold.
    a = P31-1
    b = (1 << 60)+(1 << 30)-1+a
    u = b+P61-a
    v = u+(u >> 30)+((u << 31) & P61)+(1 << 60)
    lazy = ((v & P61)+(v >> 61)-(1 << 60))*P31+a
    exact = (1-(1 << 60))*P31+a
    assert exact % P61 == b and exact % P31 == a
    assert LIMIT < abs(exact) <= Q//2-P31 and lazy == exact+Q
    assert LIMIT+((1 << 60)+7)*P31 < Q
    rng = Random(202612201)
    cases = Counter()
    for n in (4, 6, 8, 10, 12, 16, 20, 32):
        for r in range(1, n):
            p = 12*n+r
            if gcd(p, n) != 1:
                continue
            e = origins(n, p)
            bases = [1 << (e[i+1]-e[i]) for i in range(n)]
            for k in range(n):
                weights = []
                for i in range(n):
                    j = (k-i) % n
                    v = bases[i]*bases[j] << (e[i]+e[j]-e[k]-p*((i+j)//n))
                    weights.append(v)
                assert sums(n, p, (-p*(k+2)) % n) == (
                    sum(weights), sum(x*x for x in weights), max(weights))
                cases["weight sums"] += 1
            # Reuse the same thresholds on both operands and through every step.
            levels = 4
            tables = (product(range(levels), repeat=n) if n == 4 else
                      [tuple(rng.randrange(levels) for _ in range(n)) for _ in range(3)])
            for table in tables:
                a = [-b//2 for b in bases]
                b = [rng.randrange(-v//2, v//2) for v in bases]
                x, y = recode(a, e, table, levels), recode(b, e, table, levels)
                modulus = (1 << p)-1
                for square, scale in ((True, 1), (False, 1), (True, 3), (False, 1)):
                    other = x if square else y
                    expected = scale*value(x, e)*value(other, e) % modulus
                    x = recode(direct(x, other, e), e, table, levels, scale)
                    assert value(x, e) == expected
                    cases["square" if square else "product"] += 1
    print("changing inputs", dict(cases))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    moments()
    controls()
    profile()
