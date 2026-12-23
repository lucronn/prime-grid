"""Exact ordinary versus primitive two-square parity controls on small GFNs."""

from math import gcd, isqrt, lcm

from flint import fmpz
import gmpy2
import numpy as np


def find_bases(modulus, scale):
    b = -modulus//2
    for j in range(4096):
        a = -scale*b+1+2*j
        q = a*a+b*b
        if fmpz(q).is_prime():
            break
    else:
        raise AssertionError("no split prime in the chosen interval")
    assert q % 8 == 1 and gcd(q, modulus) == 1
    c = (a*a-b*b)*pow(2*a*b, -1, q*q) % (q*q)
    assert (c*c+1) % (q*q) == 0
    r = int(fmpz(c).sqrtmod(q))
    r = min(r, q-r)
    u = r+q*((c-r*r)//q * pow(2*r, -1, q) % q)
    assert (u*u-c) % (q*q) == 0
    start = u+q*q*((16-u)*pow(q*q, -1, modulus) % modulus)
    for offset in range(2048):
        base = start+offset*modulus*q*q
        tail, rem = divmod(base**4+1, q*q)
        assert rem == 0
        if gmpy2.is_prime(tail):
            break
    else:
        raise AssertionError("no residual prime candidate")
    for k in range(1, 2049):
        control = base+k*modulus
        if gmpy2.is_prime(control**4+1):
            print("M, a, q, split offset, tail offset, control offset",
                  modulus, a, q, j, offset, k)
            print("Composite base", base)
            print("Prime control base", control)
            print("Residual and prime control bits", tail.bit_length(),
                  (control**4+1).bit_length())
            return base, control, a
    raise AssertionError("no control prime candidate")


def parity(points, modulus, primitive):
    bins = set()
    for x, y in points:
        if not primitive or gcd(x, y) == 1:
            bins.symmetric_difference_update([(x % modulus, y % modulus)])
    return bins


def verify(power, modulus, base, control, a, match_size=False, match_angles=False):
    b = -modulus//2
    q = a*a+b*b
    x = base**(power//2)
    y = control**(power//2)
    n, prime = x*x+1, y*y+1
    tail, rem = divmod(n, q*q)
    assert not rem and q != tail and min(q, tail, prime) > 32
    assert all(fmpz(value).is_prime() for value in (q, tail, prime))
    assert (base-control) % modulus == 0
    assert all(n % d and prime % d for d in range(2, 33))
    real, imag = a*a-b*b, 2*a*b
    u, r1 = divmod(real*x+imag, q*q)
    w, r2 = divmod(real-imag*x, q*q)
    assert r1 == r2 == 0 and u*u+w*w == tail
    points = [(x, 1), (q*u, q*w), (real*u+imag*w, real*w-imag*u)]
    assert len(set(points)) == 3
    assert [gcd(s, t) for s, t in points] == [1, q, 1]
    for s, t in points:
        assert s > 0 and t > 0 and s % 2 == 0 and t % 2 == 1
        assert s*s+t*t == n and (s % modulus, t % modulus) == (y % modulus, 1)
    for cut in (0, 1):
        ordinary = parity(points[cut:], modulus, False)
        reference = parity([(y, 1)][cut:], modulus, False)
        assert ordinary == reference != parity(points[cut:], modulus, True)
    print("Proved power, M, residue, gcds", power, modulus, (x % modulus, 1),
          [gcd(s, t) for s, t in points])
    if match_size:
        assert base % modulus == 16 and (x & -x) == 256
        for left, right in ((base, control), (x, y), (n, prime)):
            bits = left.bit_length()
            common = bits-(left ^ right).bit_length()
            print("Bits and shared prefix", bits, common)
            assert bits == right.bit_length() and common >= 128
        for d in range(1, 33):
            assert modulus % d == 0
            assert parity(points, d, False) == parity([(y, 1)], d, False)
        pairing = []
        for i, (s, t) in enumerate(points):
            v, w = points[i-1]
            h, k = points[i-2]
            pairing.append(gcd(v-h, w-k, s-y, t-1))
        assert pairing == [modulus]*3
        assert gcd(points[1][0]-points[2][0], points[1][1]-points[2][1]) == modulus
        shift = x.bit_length()-9
        tags = [(s >> shift, t >> shift) for s, t in points+[(y, 1)]]
        print("Leading nine-bit pairs and octants", tags, [s > t for s, t in points])
        if match_angles:
            assert len(set(tags)) == 1 and all(s > t for s, t in points)


def folded_box(x):
    """XOR all primitive norm bins in the box via odd squarefree divisors."""
    masks = np.zeros((32, 32), dtype=np.uint32)
    for d in range(1, 32, 2):
        for a in range(2, 33, 2):
            for b in range(1, 32, 2):
                bit = 1 << (d*d*(a*a+b*b) % 32)
                masks[d, max(a, b):] ^= bit
    # d=2i+1 only. Remove every multiple of an odd square.
    flags = np.ones((x//2+1)//2, dtype=bool)
    for s in range(3, isqrt(x//2)+1, 2):
        flags[s*s//2::s*s] = False
    bins = 0
    for start in range(0, len(flags), 65536):
        odd = 2*(start+np.flatnonzero(flags[start:start+65536]))+1
        bins ^= int(np.bitwise_xor.reduce(masks[odd % 32, (x//odd) % 32]))
    return [i for i in range(32) if int(bins) >> i & 1]


def boxes():
    for base in range(2, 21, 2):
        x = base**2
        bins = set()
        for a in range(2, x+1, 2):
            for b in range(1, x+1, 2):
                if gcd(a, b) == 1:
                    bins.symmetric_difference_update([(a*a+b*b) % 32])
        assert folded_box(x) == sorted(bins)
    for first, second, support in ((1072, 1360, [5, 9, 29]),
                                   (1552, 2288, [1, 5, 9, 13, 17, 29])):
        for base in (first, second):
            n = base**4+1
            assert base % 32 == 16 and base % 3 and all(n % i for i in range(2, 33))
            assert bool(fmpz(n).is_prime()) == (base == first)
            assert folded_box(base*base) == support
        print("Primitive box match", first, second, support)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact checks")
    verify(8, 192, 121339702661776, 208, 289)
    verify(4, 3*2**16, 78591704553669893541626904592, 16, 294949)
    wheel = lcm(2**16, *range(1, 33))
    boxes()
    verify(4, wheel, *find_bases(wheel, 3), match_size=True)
    verify(4, wheel, *find_bases(wheel, 2**12), match_size=True, match_angles=True)
