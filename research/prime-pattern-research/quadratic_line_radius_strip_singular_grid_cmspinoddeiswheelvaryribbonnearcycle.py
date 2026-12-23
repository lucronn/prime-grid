"""Exact dyadic circle, triangular sections and the unperturbed rational grid."""

from collections import Counter
from cmath import exp
from fractions import Fraction as F
from functools import reduce
from math import comb, gcd, isqrt, pi, prod
from operator import xor

from quadratic_line_radius_code import artin_schreier_basis
from quadratic_line_radius_strip_primitive_hecke import euler_product
from quadratic_line_radius_strip_singular_one_word import decode
from quadratic_line_radius_strip_ternary_line import log_interval, pairs
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnear import eisenstein
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband import D_BITS, H, K
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridge import sums
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcube import dependent
from structure import primes_through
from theta_decode import Field


def physical():
    wheel = primes_through(1129)
    w = prod(wheel[1:])
    ratio = F(2*w, prod(p-1 for p in wheel))
    lo, hi = log_interval(3)
    assert w.bit_length() == 1590 and D_BITS+1+1590 == K-456
    assert D_BITS % 2 and 2*K == H
    assert K+449+115 < 102*2**21
    assert 3+103*hi < 75 and 1+2050*(1+102*hi) < 2**18
    assert 75*F(1, 2**55)+F(1, 2**90) < F(1, 2**48)
    assert 4+67*hi < 51 and 51*F(1, 2**48)+F(8, 2**65) < F(1, 2**42)
    assert 2*72**2 < 128**2 and 24*2**21 < 2**26
    assert 2**102//2048 == 2**91
    assert (1+F(151, 2**328))*(F(H, H-1)+F(3, 2**63))**5 < 1+F(1, 2**25)
    assert F(3, 4)+F(1, 128)+F(24, 256) < F(7, 8)
    n = 1 << 24
    eps = F(1, 2**25)
    p, upper = ratio/(H*hi), ratio/(H*lo)
    four, five_a, five_b = dependent(24)
    lower = (1-eps)*(n*p+2*(comb(n, 4)-four)*p**4)
    lower -= (1+eps)*(comb(n, 2)*upper**2+5*(comb(n, 5)-five_a-five_b)*upper**5
                      +(3*five_a+5*five_b)*upper**4)
    credit = lower-F(".002002")-F(1, 2**35)
    assert credit > F(".52635592599")
    assert (K+449+24*195+7)//8 == 20762692
    print("credit before execution, primitive, ordinary", float(lower), float(credit), float(credit-F(".00028")))
    print("description bits", K+449+24*195)


def character(x):
    return exp(2j*pi*x)


def geometric(freq, n):
    # Normalized sum on 1 through n, evaluated independently of any character table.
    freq -= round(freq)
    if abs(freq) < 1e-14:
        return 1
    return character(freq)*(1-character(n*freq))/(n*(1-character(freq)))


def grid_checks():
    stats = Counter()
    peak = singleton = 0
    primes = (17, 23, 29, 41, 47, 53)
    for c, y in ((4, 71), (8, 128), (8, 193)):
        shifts = {}
        for r in primes:
            n = r//c
            shifts[r] = [c*y*b//r for b in range(1, n+1)]
        for f in range(-(y//2), (y+1)//2):
            if not f:
                continue
            phase = f/y
            joint = []
            for r in primes:
                n = r//c
                direct = sum(character(phase*d) for d in shifts[r])/n
                expanded = 0j
                for j in range(-(r//2), r//2+1):
                    coef = geometric(-(phase+j)/r, r)*character((phase+j)/r)
                    if j:
                        assert abs(coef) <= 1/(2*abs(j)-1)+1e-10
                    raw = c*(f+j*y)
                    h = (raw+r//2) % r-r//2
                    b_avg = geometric(h/r, n)
                    if h == raw:
                        assert j == 0 and abs(b_avg) <= pi/(2*n)+1e-10
                        stats["exact resonance"] += 1
                    expanded += coef*b_avg
                assert abs(direct-expanded) < 1e-10
                stats["cyclic"] += 1
                stats["rounding changes"] += abs(direct-geometric(c*f/r, n)) > 1e-10
                joint.append(direct)
            peak = max(peak, abs(sum(joint)/len(primes)))
            singleton = max(singleton, max(map(abs, joint)))
        for length in (1, 2, y//3):
            for r, sample in shifts.items():
                n = len(sample)
                assert sum(v >= y-length for v in sample) <= (n+1)*length/y+1
                stats["endpoints"] += 1
        for f in (-y//2, -1, 0, 1, y//2):
            for residual in (-.5, -.25, .25, .5):
                alpha = (f+residual)/y
                direct = sum(sum(character(alpha*d) for d in s)/len(s) for s in shifts.values())/len(primes)
                reference = sum(character(alpha*d) for d in range(y))/y
                length = max(1, y//16)
                smooth = [sum(character(residual*((t+i) % y)/y) for i in range(length))/length
                          for t in range(y)]
                value = sum(sum(character(f*d/y)*smooth[d] for d in s)/len(s)
                            for s in shifts.values())/len(primes)
                flat = sum(character(f*d/y)*smooth[d] for d in range(y))/y
                mass = sum(sum(d >= y-length for d in s)/len(s) for s in shifts.values())/len(primes)
                assert abs(direct-value)+abs(reference-flat) <= pi*length/y+2*(mass+length/y)+1e-10
                stats["real"] += 1
    assert singleton > peak and stats["exact resonance"] and stats["rounding changes"]
    print("frequency tests", dict(stats), "max toy bias mixed, single", peak, singleton)


def addresses(m, period, c, primes, nums):
    p = prod(primes)
    y, tail = divmod(period, c*m)
    highs, lows, shifts = [], [], []
    for r, b in zip(primes, nums):
        d, rem = divmod(c*y*b, r)
        h = p//r*b
        u = p//r*(b*tail+m*rem)
        assert u == period*h-p*m*d and 0 < u < 2*m*p
        highs.append(h)
        lows.append(u)
        shifts.append(d)
    return sums(highs), sums(lows), sums(shifts)


def triangular(k, p):
    size = 1 << (k-1)
    period = 1 << (2*k)
    tri = [i*(i+1)//2 for i in range(size)]
    left = [4*p*t % period for t in tri]
    right = [3*p*t % period for t in tri]
    inverse = {v % size: (i, v) for i, v in enumerate(right)}
    assert len(inverse) == size
    ordinary = bytearray(period)
    primitive = bytearray(period)
    for i, x in enumerate(left):
        for j, v in enumerate(right):
            index = (x+v) % period
            ordinary[index] ^= 1
            primitive[index] ^= gcd(2*i+1, 2*j+1) == 1
    return left, inverse, ordinary, primitive


def aliases(value, k):
    x = 1 << (2*k)
    # At length X/2 all candidate exponents differ by integral multiples of X/2.
    # Enumerate the lifts independently of the triangular coefficient tables.
    flags = Counter()
    for lift in range(-1, 13):
        n = value+lift*(x//2)
        for v in range(1, min(1 << k, isqrt(n//3)+1), 2):
            u = isqrt((n-3*v*v)//4)
            if u >= 1 << k or not u % 2 or 4*u*u+3*v*v != n:
                continue
            weight = 1+2*(gcd(u, v) == 1)
            if not lift:
                flags["original"] ^= weight
            if lift % 8 == 0:
                flags["half"] ^= weight
            if lift % 4 == 0:
                flags["quarter raw"] ^= weight
                if u % 3:
                    flags["quarter unit"] ^= weight
                    if 4*u*u < x:
                        flags["quarter cut"] ^= weight
            if 4*u*u < x and 3*v*v < x:
                if lift % 2 == 0:
                    flags["eighth cut"] ^= weight
                if u % 3:
                    flags["sixteenth cut"] ^= weight
    for key in ("half", "quarter cut", "eighth cut", "sixteenth cut"):
        assert flags[key] == flags["original"]
    return flags


def panels(heights):
    stats = Counter()
    field = Field(8)
    z = field.generator(17)
    basis = artin_schreier_basis(field)
    tags = [field.power(z, i) for i in range(8)]
    primes, m, c = (137, 167, 263), 48, 128
    p = prod(primes)
    for k in heights:
        x = 1 << (2*k)
        tested = set()
        left, inverse, ordinary, primitive = triangular(k, p)
        euler = euler_product((x-7)//24, (1, 2, 4))
        size = len(left)
        for b in (1, 2):
            nums = (1, 1, b)
            highs, lows, shifts = addresses(m, 8*x, c, primes, nums)
            low = [u//8 for u in lows]
            assert all(u % 8 == 0 for u in lows)
            correction = (8*x % (m*c))//8
            for a in range(5):
                base = 3*x//4+7+m*a
                assert base+m*shifts[-1] < x
                target = p*((base-7)//8) % x
                full = exact = smaller = wrong = unscaled = 0
                expected = []
                for i, s in enumerate(shifts):
                    value = base+m*s
                    index = (target-low[i]) % x
                    assert index == p*((value-7)//8) % x
                    assert ordinary[index] == pairs(value) % 2 == (euler >> ((value-7)//24)) & 1
                    bit = sum(gcd(v, w) == 1 for v, w in eisenstein(value)) % 2
                    assert primitive[index] == bit
                    if value not in tested:
                        tested.add(value)
                        flags = aliases(value, k)
                        assert flags["original"] == ordinary[index]+2*bit
                        stats["alias labels"] += 1
                        for key in ("quarter raw", "quarter unit"):
                            stats[key] += flags[key] != flags["original"]
                    changed = (index+highs[i]*correction) % x
                    full ^= tags[i]*ordinary[index]
                    exact ^= tags[i]*bit
                    smaller ^= tags[i]*(ordinary[index] ^ ordinary[index ^ (x//2)])
                    wrong ^= tags[i]*ordinary[changed]
                    unscaled ^= tags[i]*ordinary[(value-7)//8]
                    if bit:
                        expected.append(tags[i])
                    stats["visits"] += 1
                    stats["extra marks"] += ordinary[index] != bit
                # Contract one whole mask, by low triangular inversion and high carry.
                folded = clean = no_carry = 0
                for j, lhs in enumerate(left):
                    for delta, weight in zip(low, tags):
                        residue = (target-lhs-delta) % size
                        v, rhs = inverse[residue]
                        carry = (lhs % size+rhs % size+delta % size)//size
                        high = lhs//size+rhs//size+delta//size
                        if (high+carry) % (x//size) == target//size:
                            folded ^= weight
                            clean ^= weight*(gcd(2*j+1, 2*v+1) == 1)
                        if high % (x//size) == target//size:
                            no_carry ^= weight
                        stats["joins"] += 1
                assert (folded, clean) == (full, exact)
                assert exact == reduce(xor, expected, 0)
                if len(expected) <= 2:
                    assert decode(field, basis, exact) == set(expected)
                    stats["decoded"] += 1
                stats["words"] += 1
                stats["wrong remainder"] += wrong != full
                stats["wrong period"] += smaller != full
                stats["wrong dilation"] += unscaled != full
                stats["wrong carry"] += no_carry != full
    print("heights", heights, dict(stats))
    assert not stats["wrong period"] and stats["wrong remainder"] and stats["wrong carry"]


if __name__ == "__main__":
    physical()
    grid_checks()
    panels((6, 7, 8))
    panels((9, 10))
