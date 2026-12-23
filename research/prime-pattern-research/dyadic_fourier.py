"""Fourier and binary lower bounds on affine rows of the actual inverse graph."""

from collections import Counter
from functools import cache
from math import gcd

from dyadic import N_BITS, ORDER
from overlap_check import factor
from structure import primes_through


@cache
def masks(n, bound):
    primes = primes_through(bound)
    trial, ordinary = set(), set()
    for k in range(1, bound+1):
        if any(((k << n)-1) % p == 0 for p in primes):
            continue
        trial.add(k)
        powers = [e for _, e in factor(k << n, primes)]
        if len(powers) > 1 and gcd(*powers) == 1:
            ordinary.add(k)
    return set(range(1, bound+1)), trial, ordinary


@cache
def roots(length):
    """The Fermat prime 65537 supports every small power-of-two order used."""
    z = pow(3, 65536//length, 65537)
    assert pow(z, length//2, 65537) == 65536
    return [pow(z, j, 65537) for j in range(length)]


@cache
def characters(length, support):
    """Count nonzero Fourier coefficients independently in odd characteristic."""
    table = roots(length)
    return sum(sum(table[x*j % length] for x in support) % 65537 != 0
               for j in range(length))


def parity_rank(length, support):
    """L minus the multiplicity of X+1 by binary polynomial division."""
    value = sum(1 << x for x in support)
    rank = length
    shift = length//2
    while shift:
        # After a failed divisibility check reduce modulo (X+1)^shift.
        high, low = divmod(value, 1 << shift)
        if high == low:
            rank -= shift
            value = high
        else:
            value = high ^ low
        shift //= 2
    return rank


def row_checks():
    totals = Counter()
    examples = []
    for n in range(9, 18, 2):
        h = 1 << n
        for bits in range(2, 5):
            bound = 1 << bits
            for r in (n//2, (n-bits)//2):
                length = 1 << r
                width = h//length
                for d0 in range(1, width, 4):
                    first = -pow(d0, -1, h) % h
                    slope = pow(d0, -2, length)
                    points = []
                    for x in range(length):
                        d = d0+width*x
                        e = (first+width*slope*x) % h
                        assert e == -pow(d, -1, h) % h
                        k = (d*e+1)//h
                        if k <= bound:
                            points.append((x, k, gcd(d, e)))
                        totals["inverses"] += 1
                    if width**2 >= bound*h:
                        assert len(points) <= 2
                    for mask in masks(n, bound):
                        for unitary in (False, True):
                            support = tuple(x for x, k, g in points
                                            if k in mask and (not unitary or g == 1))
                            if not support:
                                continue
                            spectrum = characters(length, support)
                            rank = parity_rank(length, support)
                            assert min(spectrum, rank)*len(support) >= length
                            overlap = any((x ^ (length//2)) in support for x in support)
                            if overlap:
                                totals["half overlaps"] += 1
                                assert (2*bound-1)**2+1 >= h//2
                                if not examples:
                                    examples.append((n, bound, width, d0, support))
                            else:
                                assert rank > length//2
                            totals["rows"] += 1
    print("affine and spectral controls", dict(totals), "first collision", examples)


def walsh_bits(x0, r, bits):
    """Pick a zero in each first third, leaving two thirds for products."""
    chosen = []
    for j in range(0, r-3*bits+1, 3*bits):
        bit = next(i for i in range(j, j+bits) if not (x0 >> i) & 1)
        chosen.append(bit)
    return chosen


def band_checks():
    totals = Counter()
    for n in range(41, 62, 2):
        h = 1 << n
        length = 1 << (n//2)
        width = h//length
        for bound in (16, 32, 64, 128):
            allowed = masks(n, bound)[2]
            for p in primes_through(2*bound):
                if p <= bound or p % 4 != 3:
                    continue
                k = pow(h, -1, p)
                if k not in allowed or (h*k-1) % (p*p) == 0:
                    continue
                x0, t = divmod(length*k, p)
                d0 = (width*t-1)//p
                d = d0+width*x0
                assert d*p+1 == h*k and gcd(d, p) == 1 and d % 4 == 1
                assert x0 > bound
                # If x>B only y=0 can contribute. For x>=1 and y>=1
                # the bound 2xy<=B in fact gives x<=B/2.
                clipped = []
                for x in range(bound//2+1):
                    y = p*(t+p*x) % length
                    endpoint = d0+width*x
                    partner = -pow(endpoint, -1, h) % h
                    assert partner == p+width*y
                    carry = (endpoint*partner+1)//h
                    if carry <= bound and carry in allowed:
                        clipped.append((x, carry))
                if p*(t+p*(bound//2)) < length:
                    assert not clipped
                    totals["no wrap"] += 1
                totals["extra retained"] += len(clipped)
                size = (length+p*p-1)//(p*p)
                for u in sorted({0, 1, size//2, size-1, 5*((size-1)//5)}):
                    a, b = d+width*u, p+width*p*p*u
                    assert a < h and b == -pow(a, -1, h) % h
                    carry = (a*b+1)//h
                    assert carry == k+width*p*k*u+2*p*p*u*u
                    assert (carry <= bound) == (u == 0)
                    if not u % 5:
                        assert carry % 5 == k % 5
                    totals["progression probes"] += 1
                bits = walsh_bits(x0, n//2, p.bit_length())
                totals["empty cubes"] += not bits
                for subset in range(1 << len(bits)):
                    u = sum(1 << j for i, j in enumerate(bits) if subset >> i & 1)
                    y = 0
                    for j in bits:
                        if u >> j & 1:
                            y ^= p*p << j
                    assert y == p*p*u < length and x0+u == (x0 ^ u) < length
                    assert p+width*y == -pow(d+width*u, -1, h) % h
                    totals["cube points"] += 1
                totals["band pairs"] += 1
    print("band controls", dict(totals))


def target():
    r = N_BITS//2
    assert N_BITS == 2*r+1 and r > 100
    # p<2^28, t<p and x<=B suffice for the maximum-fiber identity.
    assert 2**56*(1+2**27) < 2**100
    assert (2**28-1)**2+1 < 2**100
    assert (2**27)*ORDER < 2**56
    print("maximal row bits, no-wrap and periodic strict exponents, Walsh bits",
          r, r-56, r-112, r//84)
    print("terms under generous throughput", 20_632_910*10**15)


if __name__ == "__main__":
    target()
    row_checks()
    band_checks()
