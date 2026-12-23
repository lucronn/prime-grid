"""Collect all zero positions and the unmasked Jacobi product on an interval."""

from collections import Counter
from math import gcd, prod
from random import Random
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx

from proth_diffusion_fareypool import FIRST, SIZE, U
from proth_diffusion_fareygenus import symbol, odd_part
from proth_eta_strassen import interval
from proth_shared import root_product

SAMPLES = ((-607, 3544), (-151, 4981), (-596, 4037), (-596, 4037),
           (-1457, 8744), (-425, 4251), (-1, 68241))


def combine(samples):
    a, b = 0, 1
    for v, u in samples:
        a, b = a*u+b*v, b*u-58*a*v
    scalar = gcd(a, b)
    return a//scalar, b//scalar


def jac(x, odd):
    return int(fmpz(x).jacobi(odd))


def parameters(a, b, u, first):
    """At every index i the symbol is a constant sign times (c+i | m)."""
    assert u >= 3 and gcd(a, b) == 1
    norm = b*b+58*a*a
    m = odd_part(norm)
    orientation = -1 if norm % 2 == 0 and a % 8 in (3, 5) else 1
    if m % 4 == 3 and a % 4 == 3:
        orientation *= -1
    if m % 29 == 0:
        assert b % 29 == 0
        orientation *= jac(a, 29)
        m //= 29
    step = b*pow(2, u, m) % m
    assert m == 1 or gcd(6*step, m) == 1
    c = (a+step*first)*pow(6*step, -1, m) % m
    return orientation*jac(6*step, m), c, m


def locate(c, lo, length, hit, counts):
    """The modulus here divides the block product. Every prime hits one slot."""
    pos = (-c-lo) % hit
    if pos < length:
        return [(lo+pos, hit)]
    counts["splits"] += 1
    mid = length//2
    value, _ = interval(c+lo-1, c+lo+mid-1, hit)
    left = gcd(value, hit)
    result = []
    if left > 1:
        result.extend(locate(c, lo, mid, left, counts))
    if left < hit:
        result.extend(locate(c, lo+mid, length-mid, hit//left, counts))
    return result


def repair(c, length, m, value, slots, factorials):
    """Remove all zero positions. Use the first derivative on each affected prime."""
    left = m
    sign = 1
    for j, divisor in slots:
        full = gcd(left, pow(divisor, left.bit_length(), left))
        left //= full
        derivative = (-1)**j*factorials[j]*factorials[length-1-j]
        excluded = prod(k-j for k, _ in slots if k != j)
        sign *= jac(derivative*excluded, full)
    sign *= jac(value*prod(c+j for j, _ in slots), left)
    assert sign in (-1, 1)
    return sign


def blocks(c, length, width, m):
    """Return a square multiple of every full block product in one evaluation."""
    ring = fmpz_mod_poly_ctx(m)
    assert width % 2 == 0
    poly = root_product(ring, [j*j % m for j in range(1, width, 2)])
    starts = [pow(2*(c+j)+width-1, 2, m) for j in range(0, length-width+1, width)]
    values = poly.multipoint_evaluate(starts)
    for j, value in zip(range(0, length-width+1, width), values, strict=True):
        yield j, width, int(value)
    if length % width:
        j = length-length % width
        tail, _ = interval(c+j-1, c+length-1, m)
        yield j, length-j, tail


def collect(a, b, u, first, length, width):
    sign, c, m = parameters(a, b, u, first)
    counts = Counter()
    if m == 1:
        return sign**length, [], counts
    # Check the condition without factoring the norm.
    assert 2 <= width <= length and width % 2 == 0
    assert gcd(interval(0, width, m)[0], m) == 1
    factorials = [1]
    for j in range(1, width):
        factorials.append(j*factorials[-1] % m)
    zeros = []
    unit_product = 1
    answer = 1
    for offset, size, value in blocks(c, length, width, m):
        h = gcd(value, m)
        if h == 1:
            unit_product = unit_product*value % m
            continue
        counts["affected"] += 1
        slots = locate(c+offset, 0, size, h, counts)
        assert prod(g for j, g in slots) == h
        answer *= repair(c+offset, size, m, value, slots, factorials)
        zeros.extend((j+offset, g) for j, g in slots)
    answer *= sign**(length-len(zeros))*jac(unit_product, m)
    assert answer != 0
    return answer, zeros, counts


def sieve(a, b, u, first, length, factors):
    """Baseline, given the prime support of the norm."""
    result = set()
    for p in factors:
        step = b*pow(2, u, p) % p
        j = -(a+step*first)*pow(6*step, -1, p) % p
        result.update(range(j, length, p))
    return sorted(result)


def controls():
    rng = Random(2026121831)
    cases = total = zeros = multiple = splits = 0
    signs = Counter()
    for _ in range(5000):
        a, b = rng.randrange(-500, 501), rng.randrange(-500, 501)
        if gcd(a, b) != 1:
            continue
        u = rng.randrange(3, 49)
        first = 1+6*rng.randrange(100)
        length = rng.randrange(32, 164)
        width = rng.choice((4, 6, 8, 10, 12))
        m = parameters(a, b, u, first)[2]
        if any(gcd(j, m) > 1 for j in range(2, width+1)):
            continue
        ans, found, stats = collect(a, b, u, first, length, width)
        want, excluded = 1, []
        for j in range(length):
            s = (first+6*j) << u
            x, n = a+b*s, 1+58*s*s
            val = jac(x, n)
            if val:
                want *= val
            else:
                excluded.append((j, gcd(x, n)))
        assert ans == want and found == excluded
        cases += 1
        total += length
        zeros += len(found)
        multiple += len(found) > 1
        splits += stats["splits"]
        signs[ans] += 1
        if cases == 1024:
            break
    assert cases == 1024 and splits > 0 and len(signs) == 2
    print("Direct groups, symbols, zeros, multiple zeros, splits, signs",
          cases, total, zeros, multiple, splits, signs)


def benchmark():
    a, b = combine(SAMPLES)
    _, c, m = parameters(a, b, U, FIRST)
    assert m < 1 << 256
    print("a, b, modulus, shift", a, b, m, c)
    begin = process_time()
    answer, hits, counts = collect(a, b, U, FIRST, SIZE, 16384)
    end = process_time()
    print("Full sign, hits, stats and CPU", answer, hits, counts, end-begin)
    for j, g in hits:
        s = FIRST+6*j
        assert (1+29*s*s*pow(2, 2*U+1, g)) % g == 0
        assert (a+b*s*pow(2, U, g)) % g == 0
    pieces = [collect(a, b, U, FIRST+6*j, SIZE//4, 8192)
              for j in range(0, SIZE, SIZE//4)]
    split = process_time()
    assert prod(piece[0] for piece in pieces) == answer
    assert [(k*(SIZE//4)+j, g) for k, piece in enumerate(pieces)
            for j, g in piece[1]] == hits
    print("Quarter signs and combined CPU", [row[0] for row in pieces], split-end)
    factors = {int(p): e for p, e in fmpz(m).factor()}
    factored = process_time()
    recovered = sieve(a, b, U, FIRST, SIZE, factors)
    done = process_time()
    assert recovered == [j for j, _ in hits]
    print("Factor and ordinary sieve CPU", factored-split, done-factored, factors)
    for bits in (12, 16):
        length = 1 << bits
        start = process_time()
        small, exclusions, _ = collect(a, b, U, FIRST, length, 2 << (bits//2))
        mid = process_time()
        reference = [int(symbol(a, b, U, FIRST+6*j)) for j in range(length)]
        finish = process_time()
        assert small == prod(x for x in reference if x)
        assert [j for j, _ in exclusions] == [j for j, x in enumerate(reference) if not x]
        direction, shift, modulus = parameters(a, b, U, FIRST)
        cached = [direction*jac(shift+j, modulus) for j in range(length)]
        cached_end = process_time()
        assert cached == reference
        print("Length, aggregate, scalar and cached scalar CPU",
              length, mid-start, finish-mid, cached_end-finish)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    benchmark()
    print("Internal CPU", process_time()-start)
