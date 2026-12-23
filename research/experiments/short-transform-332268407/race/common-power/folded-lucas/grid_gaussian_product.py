"""Pack Gaussian-grid primality obstructions as one theta-series coefficient block."""
from functools import cache
from hashlib import sha256
from math import gcd, isqrt, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_gaussian_bitmap import BETA, BITS


def marker(scale, base, shifts, cyclic=None):
    """Apply the signed substitutions to monomials. Optionally wrap exponents."""
    width = 1 << len(shifts)
    slots = width*len(base)
    norm = prod(1+d*d for d in shifts)
    if cyclic:
        mask = (1 << cyclic)-1

    def single(a):
        return 1 << a if cyclic else {a}

    def shift(poly, d):
        if not cyclic:
            return {v+d for v in poly}
        d %= cyclic
        return ((poly << d) | (poly >> (cyclic-d))) & mask

    @cache
    def tree(j, a, b):
        if not j:
            return single(a)
        d = shifts[j-1]
        low = (a-b*d, b+a*d)
        high = (a+b*d, b-a*d)
        if cyclic:
            low = (low[0] % cyclic, low[1] % cyclic)
            high = (high[0] % cyclic, high[1] % cyclic)
        return tree(j-1, *low) ^ shift(tree(j-1, *high), 1 << (j-1))

    total = 0 if cyclic else set()
    for h, (a, b) in enumerate(base):
        start = h*width-slots*(1+scale**2*(a*a+b*b)*norm)
        poly = tree(len(shifts), -2*slots*scale*a, 2*slots*scale*b)
        total ^= shift(poly, start)
    print("Marker slots, cyclic length, substitution states", slots, cyclic,
          tree.cache_info().currsize)
    tree.cache_clear()
    return total


def theta(maximum):
    """Store a squarefree monomial as one bit of each coefficient."""
    odd = np.arange(1, isqrt(maximum)+1, 2, dtype=np.int64)**2
    series = {int(x): 1 for x in odd}
    for bit in range(4):
        # Choose the digit of the valuation. Move the monomial and the exponent.
        unit = 1 << bit
        factor = 4**unit
        series.update({n*factor: v << unit for n, v in series.items()
                       if n*factor <= maximum})
    powers = np.array(list(series), dtype=np.int64)
    weights = np.array(list(series.values()), dtype=np.uint16)
    assert maximum < 4**16 and len(powers) == isqrt(maximum)
    assert all(series[n*n] == (n & -n) for n in range(1, isqrt(maximum)+1))
    result = np.zeros(maximum+1, dtype=np.uint16)
    for square in odd:
        indices = square+powers
        valid = indices <= maximum
        result[indices[valid]] ^= weights[valid]
    return result


def controls():
    s = 7
    scale = 1 << s
    shifts = [2, 4]
    base = [(0, 1), (2, 1)]
    offsets = marker(scale, base, shifts)
    slots = len(base) << len(shifts)
    labels = []
    for a, b in base:
        for t in range(1 << len(shifts)):
            x, y = a, b
            for j, d in enumerate(shifts):
                sign = 1 if t & (1 << j) else -1
                x, y = x-sign*d*y, y+sign*d*x
            x, y = 1+scale*x, scale*y
            n = x*x+y*y
            assert len(labels)-slots*n in offsets
            assert n < 1 << (4*s-4) and isqrt(n)**2 != n
            labels.append((n, gcd(x, y)))
    assert len(offsets) == slots
    series = theta(1 << 23)
    block = [0]*slots
    for offset in offsets:
        # This is the entire intersection with [0,slots) of the shifted series.
        index, slot = divmod(offset, slots)
        block[slot] ^= int(series[-index])
    found = [j for j, (_, d) in enumerate(labels) if d == 1 and block[j] == 1 << s]
    assert found == [j for j, (n, _) in enumerate(labels) if fmpz(n).is_prime()]
    print("Reduced indices, coefficient masks, prime slots", labels, block, found)

    # Test every eligible primitive circle in the truncated range.
    positions = {}
    for y in range(2, isqrt(len(series)-1)+1, 2):
        depth = (y & -y).bit_length()-1
        if depth < 3:
            continue
        top = min(len(series)-1, (1 << (4*depth-4))-1)
        if top <= y*y:
            continue
        for x in range(1, isqrt(top-y*y)+1, 2):
            n = x*x+y*y
            if gcd(x, y) == 1 and isqrt(n)**2 != n:
                assert n not in positions
                positions[n] = depth
    primes = hard = 0
    example = None
    for n, depth in positions.items():
        code = int(series[n])
        assert code >> depth == 1
        prime = bool(fmpz(n).is_prime())
        assert (code == 1 << depth) == prime
        primes += prime
        if not prime and code.bit_count() % 2:
            hard += 1
            p, = [int(p) for p, e in fmpz(n).factor() if int(e) % 2]
            b, = [b for b in range(2, isqrt(p)+1, 2) if isqrt(p-b*b)**2 == p-b*b]
            assert code & -code == b & -b
            example = example or (n, depth, p, b, code)
    assert (len(positions), primes, hard) == (23_831, 5020, 835)
    assert series[4993] == series[9*4993] == 1 << 5
    print("Primitive cases, primes, deceptive parity, example", len(positions),
          primes, hard, example)


def large_marker():
    """Check the actual marker modulo q^3375−1 using two distinct algorithms."""
    modulus = 15**3
    size = 1 << 20
    scale = int(fmpz.primorial_ui(1 << 25)//30 % modulus)*pow(2, 83_090_433, modulus) % modulus
    shifts = [15*pow(2, BITS << j, modulus) % modulus for j in range(20)]
    packed = marker(scale, BETA, shifts, modulus)
    a = np.ones(size, dtype=np.int64)
    b = np.zeros(size, dtype=np.int64)
    for j, d in enumerate(shifts):
        m = 1 << j
        a[m:2*m] = (a[:m]-d*b[:m]) % modulus
        b[m:2*m] = (b[:m]+d*a[:m]) % modulus
        a[:m], b[:m] = (a[:m]+d*b[:m]) % modulus, (b[:m]-d*a[:m]) % modulus
    direct = np.zeros(modulus, dtype=np.int64)
    addresses = np.arange(size, dtype=np.int64)
    for h, (u, v) in enumerate(BETA):
        x = (1+scale*(a*u-b*v)) % modulus
        y = (scale*(a*v+b*u)) % modulus
        indices = (h*size+addresses-(8*size)*(x*x+y*y)) % modulus
        direct += np.bincount(indices, minlength=modulus)
    assert direct.sum() == 8*size
    bits = np.packbits((direct & 1).astype(np.uint8), bitorder="little")
    assert int.from_bytes(bits.tobytes(), "little") == packed
    digest = sha256(bits).hexdigest()
    assert digest == "5a1f98849f4e81b538776a041508bbfe0268a4c97ff3e82f1b673aff48799f63"
    print("Wrapped marker weight and SHA-256", packed.bit_count(), digest)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    begin = process_time()
    controls()
    large_marker()
    print("CPU seconds", process_time()-begin)
