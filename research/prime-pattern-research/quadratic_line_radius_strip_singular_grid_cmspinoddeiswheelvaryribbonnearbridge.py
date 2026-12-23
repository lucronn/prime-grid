"""Separating high and low mask factors, then removing the square dilation."""

from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import product
from math import gcd, isqrt, prod
from operator import xor

from quadratic_line_radius_strip_riesel import mark
from quadratic_line_radius_strip_ternary_line import log_interval, pairs, trial
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnear import eisenstein
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband import K
from pell import floor_sum
from theta_decode import Field


def sums(values):
    out = [0]
    for value in values:
        out.extend([x+value for x in out])
    return out


def binary_rank(rows):
    basis = {}
    for row in rows:
        while row:
            i = row.bit_length()
            if i not in basis:
                basis[i] = row
                break
            row ^= basis[i]
    return len(basis)


def split_checks():
    stats = Counter()
    field = Field(8)
    z = field.generator(17)
    for d in range(2, 6):
        primes = (11, 17, 23, 29, 41)[:d]
        q = prod(primes)**2
        for bits, jitter in product((6, 9, 15), (0, 1, 3)):
            y = 1 << bits
            b = [r//2-i for i, r in enumerate(primes)]
            high = [y*(q//r)*v for r, v in zip(primes, b)]
            low = [q*jitter-(q//r)*(v*y % r) for r, v in zip(primes, b)]
            delta = [y*v//r+jitter for r, v in zip(primes, b)]
            assert all(h+l == q*t for h, l, t in zip(high, low, delta))
            stats["negative"] += sum(l < 0 for l in low)
            stats["positive"] += sum(l > 0 for l in low)
            upper, lower = sums(high), sums(low)
            shifts = sums(delta)
            assert len(set(upper)) == len(set(lower)) == len(upper)
            size = 1 << d
            assert binary_rank(1 << i for i in range(size)) == size
            assert binary_rank([(1 << size)-1]*size) == 1
            # The toy ranges may overlap. Test the low carry separately.
            wide = 1 << sum(abs(t) for t in low).bit_length()
            target = q*7+sum(max(0, t) for t in low)
            correction = (sum(max(0, -t) for t in low)-7*q) % wide
            assert (target+correction) % wide == sum(abs(t) for t in low)
            stats["nonzero translation"] += correction != 0
            for a in (6, 12, 19):
                base = 7+24*a
                direct = completed = 0
                for i, left in enumerate(upper):
                    for j, right in enumerate(lower):
                        value = q*base+24*(left+right)
                        assert value > 0 and value % 24 == 7
                        for k, r in enumerate(primes):
                            assert value % r == 0
                            assert bool(value % (r*r)) == bool((i ^ j) >> k & 1)
                        if i == j:
                            assert value == q*(base+24*shifts[i])
                            stats["diagonal"] += 1
                        else:
                            stats["mismatch"] += 1
                        if d == 2 and bits == 6 and jitter == 0:
                            live = mark(value)
                            assert live == (i == j and pairs(base+24*shifts[i]) % 2)
                            if live:
                                completed ^= field.power(z, i)
                            stats["enumerated"] += 1
                    if d == 2 and bits == 6 and jitter == 0 and pairs(base+24*shifts[i]) % 2:
                        direct ^= field.power(z, i)
                assert direct == completed
                stats["nonempty decoded input"] += bool(direct)
    assert stats["nonempty decoded input"]
    print("independent factors", dict(stats))


def failed_controls():
    # Choose the first mismatched term. Strip a known inert square for a cheap
    # independent search, then confirm the full positive norm count at the hit.
    for kind, primes, step, nums, denominators, low_index in (
        ("zero", (11, 17), 24, (0, 4), (11, 17), 0),
        ("repeated", (11, 11), 24, (3, 3), (11, 11), 2),
        ("split", (7, 17), 24, (3, 4), (7, 17), 0),
        ("shared", (11, 17), 24*11, (3, 4), (11, 17), 0),
        ("square", (11, 17), 24, (3, 4), (121, 289), 0),
    ):
        q = prod(primes)**2
        y = 64
        high = [y*(q//r)*v for r, v in zip(denominators, nums)]
        low = [-(q//r)*(v*y % r) for r, v in zip(denominators, nums)]
        change = sums(high)[1]+sums(low)[low_index]
        for a in range(256):
            value = q*(7+step*a)+step*change
            cofactor, remainder = divmod(value, primes[1]**2)
            assert remainder == 0 and cofactor % 24 == 7
            if pairs(cofactor) % 2:
                assert mark(value)
                print("live mismatch", kind, a, value)
                break
        else:
            raise AssertionError(kind)


def stretch_checks():
    field = Field(8)
    z = field.generator(17)
    stats = Counter()
    for d in (2, 3, 4):
        primes = (67, 71, 73, 79)[:d]
        p = prod(primes)
        length = 1 << (p.bit_length()-1)
        # The primes include split primes. Stretching has no inertness premise.
        for bits in (8, 11, 13):
            y = 1 << bits
            for restricted in (True, False):
                remainders = [1 if restricted else r-1 for r in primes]
                nums = [rho*pow(y, -1, r) % r for r, rho in zip(primes, remainders)]
                highs = sums([(p//r)*v for r, v in zip(primes, nums)])
                shifts = sums([v*y//r for r, v in zip(primes, nums)])
                assert len(set(shifts)) == 1 << d
                for a in (0, 2, 5):
                    expected = actual = 0
                    for i, (h, s) in enumerate(zip(highs, shifts)):
                        j, residue = divmod(p*a+y*h, p)
                        if restricted:
                            assert j == a+s and residue < length
                            assert (p*(7+24*a)+24*y*h-24*residue) == p*(7+24*j)
                            assert gcd(p, 24) == 1
                            stats["short misses"] += residue >= length//64
                        else:
                            stats["unrestricted errors"] += j != a+s or residue >= length
                        stats["reads"] += 1
                        # Boolean tapes deliberately independent of the geometric mask.
                        bit = ((a+s)**3+7*(a+s)+4) % 17 < 8
                        if bit:
                            expected ^= field.power(z, i)
                        if residue < length and (j**3+7*j+4) % 17 < 8:
                            actual ^= field.power(z, i)
                    if restricted:
                        assert actual == expected
                        stats["words"] += 1
                    if restricted and d == 2 and bits == 8:
                        # Literal low geometric polynomial times each high binomial.
                        mask = dict.fromkeys(range(length), 1)
                        for j in range(d):
                            power = highs[1 << j]*y
                            mask = {k+power: v for k, v in mask.items()} | {
                                k: field.mul(v, field.power(z, 1 << j))
                                for k, v in mask.items()}
                            assert len(mask) == length << (j+1)
                        target = p*a+y*highs[-1]
                        word = reduce(xor, (v for e, v in mask.items() if (target-e) % p == 0
                                             and mark(7+24*((target-e)//p))), 0)
                        oracle = reduce(xor, (field.power(z, i) for i, s in enumerate(shifts)
                                               if pairs(7+24*(a+s)) % 2), 0)
                        assert word == oracle
                        stats["literal coefficients"] += len(mask)
    assert stats["unrestricted errors"] and stats["short misses"]
    print("unscaled geometric product", dict(stats))


def exact_marker():
    primes = (67, 71)
    p = prod(primes)
    length = 1 << (p.bit_length()-1)
    y = 256
    nums = [pow(y, -1, r) for r in primes]
    upper = sums([(p//r)*v for r, v in zip(primes, nums)])
    shifts = sums([v*y//r for r, v in zip(primes, nums)])
    field = Field(8)
    z = field.generator(17)
    stats = Counter()
    for d in (7, 9):
        base, step = (1 << d)-1, 6 << d
        for i, h in enumerate(upper):
            offsets = [step*(y*h-u) for u in range(length) if step*(y*h-u) % p == 0]
            assert offsets == [p*step*shifts[i]]
            stats["low terms"] += length
        for a in range(1, 33):
            actual = direct = ordinary = 0
            for i, h in enumerate(upper):
                index = p*(base+step*a)+step*(y*h-y*h % p)
                n, remainder = divmod(index, p)
                assert not remainder and n == base+step*(a+shifts[i])
                assert n % 24 == 7 and n < base**3
                primitive = sum(gcd(x, v) == 1 for x, v in eisenstein(n)) % 2
                prime = trial(n)
                assert primitive == prime
                tag = field.power(z, i)
                actual ^= tag*primitive
                direct ^= tag*prime
                ordinary ^= tag*(pairs(n) % 2)
                stats["visits"] += 1
                stats["primes"] += prime
            assert actual == direct
            stats["words"] += 1
            stats["ordinary changes"] += actual != ordinary
    assert stats["ordinary changes"]
    print("primitive word", dict(stats))


def fold_controls():
    stats = Counter()
    for power, size in ((6, 2), (8, 4)):
        scale = 1 << power
        m = scale//8
        start = 224*size+3
        inverse = {(24*e*e+9*e) % m: e for e in range(m)}
        assert len(inverse) == m
        for u in range(size):
            b = start+6*u
            root = 1+scale*b
            n = root*root-2
            found = set()
            for x in range(2-8*(root//8), root, 8):
                a = (x-2)//8
                phi = 2*a*a+a
                e0 = inverse[(scale//16-1-phi) % m]
                c = 48*e0+9
                h, rem = divmod(1+phi+24*e0*e0+9*e0-scale//16*start, m)
                assert not rem
                # The high equality supplies at most one absolute y per x.
                v = isqrt((n-x*x)//3)
                if not v or x*x+3*v*v != n:
                    continue
                y = v if v % 16 == 3 else -v
                t, rem = divmod(y-3-16*e0, 16*m)
                assert not rem and (c*t-3*u+h) % (scale//4) == 0
                assert h+c*t+24*m*t*t == 3*u+scale//4*b*b
                found.add((abs(x), abs(y)))
            assert found == {(abs(x), abs(y)) for x, y in eisenstein(n)}
            stats["labels"] += 1
            stats["points"] += len(found)
            stats["primitive"] += sum(gcd(*v) == 1 for v in found)
        modulus = 8*size
        for slope, intercept, u in product((0, 1, 7, 9, modulus-1), (0, 7, modulus-1), range(size)):
            count = 0
            for stop in range(18):
                left = intercept+modulus-8*u
                hits = floor_sum(stop, modulus, slope, left)-floor_sum(stop, modulus, slope, left-8)
                assert hits == count
                count += (intercept+slope*stop) % modulus//8 == u
                stats["prefixes"] += 1
    print("fold", dict(stats))


def margins():
    _, log2 = log_interval(3)
    available = Fraction(2**102, 206)/log2-2**60
    assert available > Fraction(7, 4)*2**94
    assert Fraction(K+180+103, 102) < Fraction(25, 16)*2**20
    resonance = Fraction(25, 28*2**74)
    cyclic = resonance*(1+2*33+66*97*log2)
    real = 59*cyclic+Fraction(136, 2**77)
    assert cyclic < Fraction(1, 2**62) and real < Fraction(1, 2**56)
    assert 24*2*real+Fraction(1, 2**85) < Fraction(1, 2**50)
    assert K+180-24*103 == 166094112
    print("bias times 2^62, 2^56", float(cyclic*2**62), float(real*2**56))
    print("accepted bits", K+300+24*200)


if __name__ == "__main__":
    split_checks()
    failed_controls()
    stretch_checks()
    exact_marker()
    fold_controls()
    margins()
