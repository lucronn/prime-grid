"""Recover all packed labels on one line and test whole families of rows."""
from collections import defaultdict
from hashlib import sha256
from random import Random
from time import process_time

from flint import ctx, fmpz
from gmpy2 import gcd, invert, is_square, isqrt, mpz
import numpy as np

from grid_axis_packed import CUTOFF, DEPTH, OFF, ONE, choices, multiplier
from grid_axis_project import quarter_sum
from grid_parallel_sqtheta import split_product


K = 114_371_854
TOP = 64


def odd_root(value, k):
    """Lift the square root congruent to one mod four, unique mod 2^(k-1)."""
    assert k >= 3 and value % 8 == 1
    z, bits = ONE, 3
    while bits < k:
        extra = min(bits-2, k-bits)
        modulus = ONE << extra
        change = ((value-z*z) >> bits)*invert(z, modulus) % modulus
        z += change << (bits-1)
        bits += extra
    assert z % 4 == 1 and (z*z-value) % (ONE << k) == 0
    return z


def short_direction(slope, modulus, bound):
    """Return (q,d) with d = slope*q mod modulus and a small remainder."""
    a, d = modulus, slope
    p, q = mpz(0), ONE
    while 4*bound*d >= modulus:
        quotient, remainder = divmod(a, d)
        a, d = d, remainder
        p, q = q, p-quotient*q
    assert abs(q) <= 4*bound and (q*slope-d) % modulus == 0
    return q, d


def integer_roots(a, b, c):
    if a == 0:
        assert b
        if c % b == 0:
            yield -c//b
        return
    discriminant = b*b-4*a*c
    if discriminant < 0:
        return
    v = isqrt(discriminant)
    if v*v != discriminant:
        return
    for term in {v, -v}:
        root, rem = divmod(term-b, 2*a)
        if rem == 0:
            yield root


def line(k, scale, bound, a, b, address):
    """Return positive primitive (t,x,y) with ax+by=address and t²<=bound."""
    assert b % 2 and k >= 4
    c = a*a+b*b
    diff = c-address*address
    if diff % 8 != 1:
        return
    modulus = ONE << (k-2)
    coefficient = c*scale**2
    height = isqrt(c+(coefficient*bound << k))//(2*modulus)+1
    assert modulus > 16*height*bound
    z = odd_root(diff, k)
    constant = (diff-z*z) >> k
    inverse = invert(z, modulus)
    q, d = short_direction(coefficient*inverse % modulus, modulus, bound)
    assert 2*(abs(q)*height+d*bound) < modulus
    delta = (q*constant*inverse+modulus//2) % modulus-modulus//2
    for h in integer_roots(modulus*d, z*d-coefficient*q, coefficient*delta-constant*d):
        if abs(h) > height:
            continue
        u, rem = divmod(modulus*h*h+z*h-constant, coefficient)
        if rem or not 1 <= u <= bound or q*h-d*u != delta:
            continue
        t = isqrt(u)
        if t*t != u:
            continue
        projection = z+2*modulus*h
        for signed in (projection, -projection):
            x, rx = divmod(a*address-b*signed, c)
            y, ry = divmod(b*address+a*signed, c)
            if rx or ry or x <= 0 or y <= 0 or x % 2 == 0 or gcd(x, y) != 1:
                continue
            assert a*x+b*y == address and x*x+y*y == 1+((scale*t)**2 << k)
            yield t, x, y


def controls():
    """Use all row addresses and randomly supplemented diagonals."""
    k = 20
    weights = choices(2, 1)
    actual = {int(multiplier(i, 1, weights)) for i in range(4)}
    limit = max(actual)
    rows = []
    primes = 0
    for t in sorted(actual):
        n = 1+(t*t << k)
        points = []
        for y in range(4, int(isqrt(n))+1, 4):
            x = isqrt(n-y*y)
            if x*x+y*y == n and gcd(x, y) == 1:
                points.append((t, x, y))
        assert len(points) % 2 == fmpz(n).is_prime()
        primes += len(points) % 2
        rows.extend(points)
    rng = Random(421)
    probes = 0
    for a, b in [(0, 1), (1, 1), (-1, 1), (2, 3), (3, -1)]:
        expected = defaultdict(list)
        for t, x, y in rows:
            expected[a*x+b*y].append((t, x, y))
        if a == 0:
            addresses = range(0, (limit << (k//2))+1)
        else:
            addresses = set(expected).union(rng.randrange(-200_000, 200_001) for _ in range(2000))
        for address in addresses:
            found = [row for row in line(k, ONE, limit**2, a, b, address) if row[0] in actual]
            assert sorted(found) == sorted(expected.get(address, ()))
            probes += 1
    print("Line controls, primitive points, primes", probes, len(rows), primes)
    pair = sorted(line(22, mpz(3679), 23**2, 0, 1, 75_665_864))
    assert pair == [(13, 62_199_839, 75_665_864), (23, 155_903_969, 75_665_864)]
    assert list(line(12, mpz(32), 1, 0, 1, 2048)) == [(1, 1, 2048)]
    for k in range(8, 17, 2):
        n = 1+(1 << k)
        count = sum(1 for y in range(4, (1 << (k//2))+1, 4) for _ in line(k, ONE, 1, 0, 1, y))
        assert count % 2 == quarter_sum(n) % 4 == fmpz(n).is_prime()
    print("Two labels on one row", pair)


def benchmark():
    """Compare row lookups with a direct scan of prebuilt reduced labels."""
    depth, k = 10, 5000
    weights = choices(depth, 1)
    scale = (ONE << 1750)+1
    indices = [multiplier(i, 1, weights) for i in range(1 << depth)]
    positions = set(indices)
    bound = indices[-1]**2
    labels = [(t, 1+((scale*t)**2 << k)) for t in indices]
    addresses = [(scale*indices[i] << (k//2))+offset
                 for i in (0, 113, 401, 702, 1000) for offset in (0, 4)]
    started = process_time()
    recovered = [sorted(row for row in line(k, scale, bound, 0, 1, y) if row[0] in positions)
                 for y in addresses]
    joined = process_time()-started
    started = process_time()
    reference = []
    for y in addresses:
        row = []
        square = y*y
        for t, n in labels:
            if square >= n or not is_square(n-square):
                continue
            x = isqrt(n-square)
            if gcd(x, y) == 1:
                row.append((t, x, y))
        reference.append(row)
    direct = process_time()-started
    assert recovered == reference
    print("Labels, bits, probes, hits, line/direct CPU ms", len(labels), labels[0][1].bit_length(),
          labels[-1][1].bit_length(), len(addresses), sum(map(len, recovered)),
          round(1000*joined, 3), round(1000*direct, 3))


def leading_words():
    """Keep all the leaf prefixes of the packed multiplier traversal."""
    count, wheel = split_product(CUTOFF)
    f = mpz(int(wheel))
    assert count == 4_248_401 and f.bit_length() == 108_906_454
    digest = sha256(f.to_bytes((f.bit_length()+7)//8, "big")).hexdigest()
    assert digest == "1a27312fd0e7e294f78bf97aabe8243bfa18ec3f1b703898f51cb8d4934446c2"
    weights = choices(DEPTH, OFF, 2*DEPTH+2)
    largest = multiplier((1 << DEPTH)-1, OFF, weights)
    assert (largest**2).bit_length() == 8_396_658
    assert (1+((f*largest)**2 << K)).bit_length() == 340_581_418
    levels = []
    width = TOP
    for on in weights:
        square = on**2
        shift = square.bit_length()
        levels.append((shift, (ONE << width)-1, square))
        width += shift
    assert width < K-2
    root = (f*f >> (K-2-width)) & ((ONE << width)-1)
    low = mpz(OFF**2)
    prefixes = np.empty(1 << DEPTH, dtype=np.uint64)

    def visit(value, level, index):
        shift, mask, high = levels[level-1]
        zero = ((value*low) >> shift) & mask
        one = ((value*high) >> shift) & mask
        if level == 1:
            prefixes[index] = int(zero)
            prefixes[index+1] = int(one)
            return
        visit(zero, level-1, index)
        visit(one, level-1, index+(1 << (level-1)))

    visit(root, DEPTH, 0)
    for index in (0, 1, 2310, (1 << DEPTH)-1):
        t = multiplier(index, OFF, weights)
        word = int(((f*t)**2 >> (K-2-TOP)) % (ONE << TOP))
        assert (word-int(prefixes[index])) % (1 << TOP) <= DEPTH
        decoded = (t*invert(mpz(OFF)**DEPTH, ONE << 71) >> 48) % (ONE << DEPTH)
        assert decoded == index
    return prefixes


def scaled_distance(words, factor):
    """Minimum circular distance from a scaled word to any original word."""
    nearest = 1 << TOP
    for start in range(0, len(words), 1 << 16):
        block = words[start:start+(1 << 16)]
        targets = block*np.uint64(factor % (1 << TOP))
        slots = np.searchsorted(words, targets)
        after = words[slots % len(words)]-targets
        before = targets-words[slots-1]
        nearest = min(nearest, int(after.min()), int(before.min()))
    return nearest


def full():
    radius_bits = 340_581_418//2
    h_bits = radius_bits-(K-1)+1
    normalized_bits = radius_bits-K//2
    shift_bits = 1_267_000
    assert K-2 > 4+8_396_658+h_bits+49_000_000
    assert K-2 > TOP+h_bits+3
    # 2*r*A*z+z^2+h for r in {1,2,3}, A=F*t, |z|<=2^shift_bits.
    assert normalized_bits+shift_bits+3 < K-2-TOP-1
    assert max(2*shift_bits, h_bits+3) < K-2-TOP-2
    assert 108_906_453 > max(shift_bits, h_bits)+3
    words = leading_words()
    words.sort()
    spacing = int(words[0])+(1 << TOP)-int(words[-1])
    for start in range(0, len(words), 1 << 16):
        spacing = min(spacing, int(np.diff(words[start:start+(1 << 16)+1]).min()))
    assert spacing > 2*(DEPTH+1)+1
    zero = min(int(words[0]), (1 << TOP)-int(words[-1]))
    assert zero > DEPTH+2
    print("Nearest word to zero", zero)
    print("Distinct row count and minimum circular spacing", len(words), spacing)
    for factor in (-1, 4, 9):
        distance = scaled_distance(words, factor)
        assert distance > (abs(factor)+1)*(DEPTH+1)+1
        print("Scaled row coefficient and minimum circular distance", factor, distance)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions for the replay")
    ctx.threads = 1
    started = process_time()
    controls()
    benchmark()
    print("Small checks CPU seconds", round(process_time()-started, 3))
    started = process_time()
    full()
    print("Full grid CPU seconds", round(process_time()-started, 3))
