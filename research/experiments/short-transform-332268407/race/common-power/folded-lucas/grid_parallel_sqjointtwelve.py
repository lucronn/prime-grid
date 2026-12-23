"""One small circle count for a fresh grid of primes one above a square."""
from collections import Counter
from fractions import Fraction
from math import isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly
import numpy as np

from grid_parallel_sqjointcm import measure
from grid_parallel_sqjointcmalias import multiply
from grid_parallel_sqjointlevels import buckets
from grid_parallel_sqtheta import split_product
from grid_parallel_transfer import smooth_constant


W = 27_000_000
A = 63_000_000
Z_BITS = 83_484_745
D_BITS = 83_048_220
COUNT = 694_031_743 + 6_723_555


def reciprocal_fourth():
    # For each subset, the multiples of its product that equal 1 mod 4
    # have counting discrepancy at most 1 on every interval (W,x].
    small = [3, 5, 7, 11, 13, 17, 19, 23]
    density = prod(Fraction(p-1, p) for p in small)/4
    return density/(3*W**3) + Fraction(1 << len(small), W**4)


def full_scale():
    count, wheel = split_product(W)
    ell = wheel*smooth_constant()
    assert (count, wheel.bit_length(), ell.bit_length()) == (841_363, 19_468_913, 19_611_657)
    assert ell % 2 == 1 and ell % 3 != 0
    scale_bits = A+ell.bit_length()+Z_BITS
    assert scale_bits == 166_096_402
    assert 6*49 > 256 and 12 < 16
    lower = scale_bits-1+8
    upper = scale_bits+33+4
    assert (2*lower, 2*upper) == (332_192_818, 332_192_878)
    assert 2*D_BITS >= upper
    assert 2*upper+1 < 6*A
    digits = arb(2).log()/arb(10).log()
    assert 2*lower*digits > 100_000_002 and 2*upper*digits < 100_000_021
    print("Split primes, wheel bits, L bits", count, wheel.bit_length(), ell.bit_length())
    print("Norm exponents and log2 of the ratio between the d and z bounds",
          2*lower, 2*upper, D_BITS-Z_BITS)
    tail = reciprocal_fourth()
    assert tail < Fraction(13857, 10**28)
    main = 2*COUNT*tail**2
    assert COUNT < 1 << 30
    assert D_BITS-Z_BITS+32 < -436_492
    assert main + Fraction(1, 1 << 256) < Fraction(1, 1 << 128)
    print("S4 cap, mod 12 main error bound", float(tail), float(main))
    # Extra option: C mod 30 forces at least three copies of every prime
    # in h. There must be a d=q*r (allowing q=r) with d^3 | h.
    assert 3*55_365_480 >= upper
    sixth_tail = tail/W**2
    print("Mod 30 coarse main bound", float(2*COUNT*sixth_tail**2))
    assert 2*COUNT*sixth_tail**2 < Fraction(1, 1 << 226)
    cut_bits = 2*upper-4*A
    assert Z_BITS < 2*A-1 and cut_bits+1 < 2*A
    assert cut_bits+1+2+30-Z_BITS == -3_291_834
    print("Common order-cut failure bound exponent", cut_bits+1+2+30-Z_BITS)


def series(length, modulus):
    x = [0]*length
    y = [0]*length
    radius = isqrt(length)+1
    for j in range(-radius, radius+1):
        a, b = j*(3*j+1)//2, 6*j*j+4*j
        if a < length:
            assert x[a] == 0
            x[a] = 1
        if b < length:
            assert y[b] == 0
            y[b] = 1
    return nmod_poly(x, modulus).mul_low(nmod_poly(y, modulus), length)


def shared_counts(length, indices):
    """Add the sparse columns directly, retaining only residues 17 mod 24."""
    bound = 24*length-7
    assert isqrt(bound)//4 < 65536
    out = np.zeros(length, dtype=np.uint16)
    x = np.arange(1, isqrt(bound)+1, 2)
    left = (x[x % 3 != 0]**2-1)//24
    for y in range(4, isqrt(bound)+1, 4):
        if y % 3:
            offset = (y*y-16)//24
            end = np.searchsorted(left, length-offset)
            out[left[:end]+offset] += 1
    return out[indices].tolist()


def compare(limit):
    ys = [8*v for v in range(1, limit+1) if v % 3]
    indices = [(y*y-16)//24 for y in ys]
    direct, prime_time = measure(lambda: [bool(fmpz(y*y+1).is_prime()) for y in ys], 15)
    counts, count_ms = measure(lambda: shared_counts(indices[-1]+1, indices))
    assert counts == [sum(buckets(y*y+1).values()) for y in ys]
    assert [c == 1 for c in counts] == direct
    print("Square inputs, primes, FLINT and shared count ms", len(ys), sum(direct), prime_time, count_ms)
    for m in (2, 12, 30):
        def scan():
            result = series(indices[-1]+1, m)
            return [int(result[i]) for i in indices]
        residues, cost = measure(scan)
        assert residues == [c % m for c in counts]
        assert all(v == 1 or not prime for v, prime in zip(residues, direct, strict=True))
        print("Modulus, excess hits, CPU ms", m, residues.count(1)-sum(direct), cost)


def check_cut():
    visits = primes = split = 0
    for a in range(3, 8):
        r = 1 << (2*a)
        for v in range(1, r//2, 2):
            if v % 3 == 0:
                continue
            n = 1+r*v*v
            assert n % 24 == 17 and 2*n < r**3
            t, s = divmod(v*v, r)
            disc = s*s-4*t
            rejected = t > 0 and disc >= 0 and isqrt(disc)**2 == disc
            if rejected:
                b, c = (s-isqrt(disc))//2, (s+isqrt(disc))//2
                assert b > 0 and (1+r*b)*(1+r*c) == n
            decision = not rejected and pow(3, (n-1)//2, n) == n-1
            assert decision == bool(fmpz(n).is_prime())
            visits += 1
            primes += decision
            split += rejected
    print("Order decisions, primes, proper splits", visits, primes, split)


def check_false_pass(f, g, y, prime, modulus):
    """Construct every circle point of n=5^(2f) 13^(2g) p."""
    h = 5**f*13**g
    n = y*y+1
    assert n == h*h*prime and fmpz(prime).is_prime() and prime > 13
    assert y % 8 == 0 and n % 24 == 17
    power = (1, 0)
    choices = [(1, 0)]
    for (a, b), e in (((1, 2), 2*f), ((3, 2), 2*g)):
        forward, backward = [(1, 0)], [(1, 0)]
        for _ in range(e):
            forward.append(multiply(forward[-1], (a, b)))
            backward.append(multiply(backward[-1], (a, -b)))
        power = multiply(power, forward[-1])
        terms = [multiply(forward[i], backward[e-i]) for i in range(e+1)]
        choices = [multiply(z, w) for z in choices for w in terms]
    real, imag = multiply((1, y), (power[0], -power[1]))
    assert real % (h*h) == imag % (h*h) == 0
    core = real//(h*h), imag//(h*h)
    assert core[0]**2+core[1]**2 == prime
    points = {tuple(map(abs, multiply(core, z))) for z in choices}
    assert len(points) == (2*f+1)*(2*g+1) and (1, y) in points
    assert all(x % 2 and x*x+v*v == n for x, v in points)
    assert len(points) % modulus == 1
    print("Composite passing modulus, n, actual count", modulus, n, len(points))


def lifted_root(p, exponent):
    root = int(fmpz(p-1).sqrtmod(p))
    modulus = p**exponent
    for _ in range((exponent-1).bit_length()):
        root = (root-(root*root+1)*pow(2*root, -1, modulus)) % modulus
    assert (root*root+1) % modulus == 0
    return root


def check_residues():
    # All three ways a product of two split primes can use this tiny wheel.
    seen = Counter()
    for q, r in ((5, 5), (5, 13), (13, 13)):
        d = q*r
        for exponent in (4, 6):
            m = d**exponent
            if q == r:
                root = lifted_root(q, 2*exponent)
                residues = {root, -root % m}
            else:
                mq, mr = q**exponent, r**exponent
                x, y = lifted_root(q, exponent), lifted_root(r, exponent)
                residues = {(u+mq*((v-u)*pow(mq, -1, mr) % mr)) % m
                            for u in (x, -x) for v in (y, -y)}
            z_values = {((t*pow(8, -1, m)-1)*pow(6, -1, m)) % m for t in residues}
            assert len(z_values) == (2 if q == r else 4)
            assert all((1+(8*(6*z+1))**2) % m == 0 for z in z_values)
            if exponent == 4 and q == r == 5:
                assert z_values == {z for z in range(m) if (1+(8*(6*z+1))**2) % m == 0}
            seen[exponent] += len(z_values)
    print("Distinct root classes across three tiny products", sorted(seen.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 144
    ctx.threads = 1
    started = process_time()
    full_scale()
    check_cut()
    check_residues()
    for limit in (64, 128, 256):
        compare(limit)
    check_false_pass(6, 0, 1_832_311_432, 13_751_767_793, 12)
    check_false_pass(2, 2, 168_881_432, 1_597_755_713, 12)
    check_false_pass(3, 6, 117_627_267_617_445_311_432, 38_008_065_337_648_328_028_233, 30)
    print("CPU seconds", round(process_time()-started, 3))
