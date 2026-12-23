"""Small witnesses and exact inequalities for modular quadratic rankings."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import cos, gcd, log, pi

import numpy as np
from flint import fmpz

from prime_cube_compact import LOG_LO


DENOMINATORS = (4, 8, 16, 32, 64)
RATIONALS = ((1, 3), (2, 7), (5, 17), (13, 61), (47, 127), (127, 257))
LENGTHS = (1, 2, 3, 5, 11, 23, 47)


def centered(n, q):
    return (n+q//2) % q-q//2


def first_stride(a, q, D):
    for u in range(1, q+1):
        res = centered(a*u*u, q)
        if abs(res)*D <= q:
            return u, res
    raise AssertionError("the denominator always works")


def enumerate_strides():
    stats = Counter()
    for D in DENOMINATORS:
        largest = (0, 0, 0)
        for q in range(1, 257):
            for a in range(q):
                u, res = first_stride(a, q, D)
                largest = max(largest, (u, a, q))
                dyadic = next((1 << k for k in range(q.bit_length())
                               if abs(centered(a*(1 << (2*k)), q))*D <= q), None)
                assert dyadic is None or u <= dyadic
                stats["rationals"] += 1
                stats["dyadic miss"] += dyadic is None
                stats["strict gain"] += dyadic is not None and u < dyadic
                stats["negative"] += res < 0
        print("D, largest first stride and one rational", D, largest)
    assert all(pow(4, j, 3) == 1 for j in range(16))
    assert stats["dyadic miss"] and stats["negative"] and stats["strict gain"]
    print("first strides", dict(stats))


def sine_coefficients(D):
    theta = pi/D
    vector = np.sin(theta*np.arange(1, D))
    shifted = np.array([.5, -cos(2*theta), .5])
    coeff = np.convolve(np.convolve(vector, vector[::-1]), shifted)
    assert len(coeff) == 2*D-1
    zero = coeff[D-1]
    assert abs(zero - (cos(theta)-cos(2*theta))*D/2) < 1e-12
    assert np.max(abs(coeff-coeff[::-1])) < 1e-8 and zero >= 3/D
    assert coeff.min() >= 0 and coeff.max() <= 2*zero
    assert abs(coeff[0]-.5*vector[0]**2) < 1e-12
    samples = np.arange(8*D)/(8*D)
    values = np.fft.fft(np.roll(np.pad(coeff, (0, 8*D-len(coeff))), 1-D)).real
    direct = (np.cos(2*pi*samples)-cos(2*theta))*abs(np.fft.fft(vector, 8*D))**2
    assert np.all(abs(values-direct) <= 1e-8*np.maximum(1, abs(direct)))
    assert max(values[8:-7]) < 1e-8
    return coeff[D-1:]


def dirichlet(a, q, limit):
    """Minimize the distance to an integer for multiples up to the toy limit."""
    k = min(range(1, limit+1), key=lambda j: abs(centered(a*j, q)))
    b = (a*k-centered(a*k, q))//q
    common = gcd(k, b)
    k, b = k//common, b//common
    assert abs(a*k-b*q)*limit <= q
    return b, k


def grid(a, q, D, U, stats):
    limit = D*U
    b, k = dirichlet(2*a, q, limit)
    if 2*k <= U:
        assert abs(centered(a*(2*k)**2, q))*D <= q
        stats["direct return"] += 1
        return
    stats["long denominator"] += 1
    stats["exact rational"] += b*q == 2*a*k
    total = 0
    for start in range(1, limit+1, k):
        size = min(k, limit+1-start)
        stats["partial grid"] += size != k
        residues = sorted(abs(centered(2*a*m, q)) for m in range(start, start+size))
        assert all(2*k*r >= (j-3)*q for j, r in enumerate(residues, 1))
        block = sum(min(U, q/(2*r)) if r else U for r in residues)
        assert block <= 3*U+k*(1+log(k))
        total += block
        stats["blocks"] += 1
    assert total <= 2*limit*(7+log(limit))


def sums():
    stats = Counter()
    for D in DENOMINATORS:
        coeff = sine_coefficients(D)
        for (a, q), U in product(RATIONALS, LENGTHS):
            grid(a, q, D, U, stats)
            roots = np.exp(2j*pi*np.arange(q)/q)
            n = np.arange(1, U+1)
            h = np.arange(1, D)[:, None]
            y = a*n*n % q
            raw = roots[h*y % q].sum(axis=1)
            weighted = coeff[0]*U + 2*coeff[1:] @ raw.real
            signal = np.sin(pi*h[:, 0]/D) @ roots[h*y % q]
            direct = (roots[y].real-cos(2*pi/D)) @ (abs(signal)**2)
            assert abs(direct-weighted) <= 1e-8*max(1, abs(direct))
            difference = np.zeros(D-1)
            for t in range(1, U):
                gap = (y[t:]-y[:-t]) % q
                difference += roots[h*gap % q].sum(axis=1).real
            square = abs(raw)**2
            assert np.all(abs(square-(U+2*difference)) <= 1e-8*np.maximum(1, square))
            multiplicities = Counter((h*np.arange(1, U)).ravel().tolist())
            with_repeats, distinct = 0, 0
            for m, count in multiplicities.items():
                r = abs(centered(2*a*m, q))
                cap = min(U, q/(2*r)) if r else U
                with_repeats += cap*count
                distinct += cap
            assert sum(multiplicities.values()) == (D-1)*(U-1)
            assert np.sum(abs(raw)**2) <= (D-1)*U+2*with_repeats+1e-8
            stats["lost products"] += distinct < with_repeats
            if min(min(i, q-i) for i in y)*D > q:
                assert weighted < 1e-8
                assert sum(abs(raw)) >= U/4
                assert sum(abs(raw)**2) >= U*U/(16*D)
                stats["misses"] += 1
            stats["frequencies"] += D-1
            stats["sums"] += 1
    # At zero all phases align. Collapsing products without their weights breaks the bound.
    U, D = 64, 64
    products = {h*t for h in range(1, D) for t in range(1, U)}
    assert (D-1)*U**2 > (D-1)*U+2*U*len(products)
    assert all(stats[k] for k in ("misses", "lost products", "direct return",
                                  "long denominator", "partial grid", "exact rational"))
    print("Fourier controls", dict(stats))


def selector():
    n, q, D, size = 4097, 65537, 512, 4
    flags = [int(fmpz(31+24**2*x).is_prime()) for x in range(n)]
    tests = ((-3, 7, -1), (1, -11, 47), (2, 19, q-1))
    stats = Counter()
    for a in (12345, -12345):
        step, residual = first_stride(a, q, D)
        assert 0 < abs(residual)*D <= q and step < n//size
        correction = (a*step*step-residual)//q
        seen = set()
        for residue in range(step):
            for start in range(residue, n, step*size):
                stats["blocks"] += 1
                stop = min(n, start+step*size)
                stats["short"] += len(range(start, stop, step)) < size
                for t, x in enumerate(range(start, stop, step)):
                    assert x not in seen
                    seen.add(x)
                    direct, answer = [], []
                    for multiplier, linear, shift in tests:
                        width = q//2
                        real = multiplier*a*x*x + linear*x-shift
                        line = (multiplier*a*start*start+linear*start-shift
                                + (2*multiplier*a*start+linear)*step*t)
                        reduced = line+multiplier*residual*t*t
                        assert abs(reduced-line)*D <= 3*size**2*q
                        for offset in (0, width):
                            assert ((real-offset)//q == (reduced-offset)//q
                                    + multiplier*correction*t*t)
                        direct.append(real % q < width)
                        answer.append(reduced//q - (reduced-width)//q)
                        stats["wrong tangent"] += (line % q < width) != direct[-1]
                    assert direct == answer
                    hit = sum(answer) >= 2
                    stats["selected"] += hit
                    stats["selected primes"] += hit*flags[x]
                    stats["terms"] += len(answer)
        assert seen == set(range(n))
    assert stats["wrong tangent"] and stats["short"]
    print("joint panel", dict(stats), "primes per panel", sum(flags))


def physical():
    H, block, loss, scale, rank = 114094290, 18000000, 8094290, 250000, 11000
    u = H-block
    d = 2*block+loss+scale
    bits = u+d
    assert sum(gcd(i, 210) == 1 for i in range(210)) == 48
    for e in range(256):
        assert e+1 <= 21*2**(e//21)
        assert (e+1)**2 <= 4*2**e
        assert e+1 <= 2**e
    primes = 4+48*((2**21+209)//210)
    divisor_bits = (bits+20)//21 + primes + 5*2**11
    assert 16*(1+4*(7+bits)) < 2**34
    assert u >= 2*d+divisor_bits+34
    print("D, U, product, tau exponents and remaining bits",
          d, u, bits, divisor_bits, u-2*d-divisor_bits-34)
    lattice = block-1-(2*rank+1).bit_length()-8000000-(816+4*rank.bit_length())*rank
    holes = loss-4-rank.bit_length()-8000000
    assert min(lattice, holes) >= 24
    upper = 69/(800*LOG_LO)+Fraction(1, 2**12)+Fraction(2, 2**24)
    assert upper < Fraction(1, 8)
    print("lattice, strip margin and prime upper", lattice, holes, float(upper))
    # A separate conservative tent bound U = 256 D^3, at the same coefficient range.
    s = 12600000
    tent = 3*(2*s+loss+scale)+8
    assert tent+s <= H and tent+s+7*500000 > H
    print("tent block, stride exponent and margin", s, tent, H-s-tent)


if __name__ == "__main__":
    enumerate_strides()
    sums()
    selector()
    physical()
