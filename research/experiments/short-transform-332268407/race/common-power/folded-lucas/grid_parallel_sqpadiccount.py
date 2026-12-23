"""Exact prime-bit summation and a common end interval on balanced labels."""
from math import isqrt
from statistics import median
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_sqceiling import floors
from grid_parallel_sqcomplement import SURVIVORS, survivor_flags
from grid_parallel_sqfactorial import term
from grid_parallel_sqgenerate import endpoint
from grid_parallel_sqjoint import halves
from grid_parallel_sqprimitive import HEIGHT
from grid_reciprocal_divisor import block_sum, tail
from grid_strip_holdout import small_primes
from rational_roots import convergents


LAST_LAYER = 963
PERIOD = 360


def floor_difference(square, n, j, length):
    """Sum both neighboring rational floors on one balanced-grid block."""
    d = 12*j+1
    assert n == 144*square+1 and n*length**3 <= 2*d**3 and d*d < n
    if length == 1:
        return direct(square, j, length)
    slope, scale = n+11*d*d, 24*d*d
    for u, v in convergents(slope, scale):
        if abs(u*scale-v*slope)*length <= scale:
            break
    assert 1 <= v <= length and 2*u >= v
    b, rem = divmod(v*(square-j-11*j*j), 2*d)
    inverse = pow(u, -1, v)
    quadratic = 24*u-11*v
    total = 0
    for e in (0, 1, 2):
        linear = 24*(b+e)-2*d*u+v*(1+22*j)
        residue = (b+e)*inverse % v
        for shift, sign in ((0, -1), (1, 1)):
            disc = linear*linear+4*quadratic*(2*e*d-rem+2*shift*v)
            if disc <= 0:
                continue
            radius = isqrt(disc-1)
            start = max(0, (linear-radius+2*quadratic-1)//(2*quadratic))
            end = min(length-1, (linear+radius)//(2*quadratic))
            if end >= start:
                total += sign*((end-residue)//v-(start-1-residue)//v)
    return total


def direct(square, j, length):
    total = 0
    for index in range(j, j+length):
        numerator, denominator = square+index*index, 12*index+1
        total += numerator//denominator-(numerator-1)//denominator
    return total


def count(base):
    """A complete evaluation of the scalar on a small balanced label."""
    assert base % 6 == 0
    c = base*base//2
    square = c*c
    n = 144*square+1
    cutoff = int(fmpz((n-1)//2).root(3))+1
    j = min(c, (6*cutoff+10)//12)
    total = direct(square, 1, j-1)
    blocks = 0
    while j < c:
        length = min((12*j+1)//cutoff, c-j)
        total += floor_difference(square, n, j, length)
        j += length
        blocks += 1
    return total, blocks


def controls():
    labels = positives = blocks = 0
    for r, v in [(2, 1), (1, 2), (1, 4), (2, 3), (3, 2), (1, 6),
                 (2, 5), (3, 4), (4, 1), (4, 3)]:
        base = 3**r << v
        n = 1+36*base**4
        measured, calls = count(base)
        assert measured == int(fmpz(n).divisor_sigma(0))//2-1
        assert (measured == 0) == bool(fmpz(n).is_prime())
        if n < 4_000_000:
            assert (measured == 0) == sum(term(n, x) for x in range(n))
        labels += 1
        positives += measured == 0
        blocks += calls
    print("Complete labels, primes, paired blocks", labels, positives, blocks)

    # Check both the transformed floors and the correct treatment of exact ties.
    rng = Random(8033)
    tested = count_nonzero = 0
    for r in range(1, 6):
        for v in range(1, 12):
            if (r+v) % 2 == 0:
                continue
            base = 3**r << v
            c = base*base//2
            n = 144*c*c+1
            cutoff = int(fmpz((n-1)//2).root(3))+1
            first = (cutoff+10)//12
            for _ in range(12):
                j = rng.randrange(first, c)
                length = min((12*j+1)//cutoff, c-j, 512)
                result = floor_difference(c*c, n, j, length)
                assert result == direct(c*c, j, length)
                count_nonzero += result != 0
                tested += 1
    print("Direct block checks, nonzero", tested, count_nonzero)


def timings():
    # Equal denominator ranges on both paths. Only the grid-specific
    # calculation omits the eleven impossible classes modulo twelve.
    rng = Random(3415)
    for height in (17, 33):
        item = halves(height)[2][0]
        base = 3**item.r << item.v
        c = base*base//2
        n = int(item.n)
        cutoff = int(fmpz((n-1)//2).root(3))+1
        previous_cutoff = int(fmpz(n-1).root(3))+1
        starts = [rng.randrange(c//2, 3*c//4) for _ in range(32)]
        regions = [(j, (12*j+1)//cutoff) for j in starts]
        ordinary = []
        for j, length in regions:
            start = 12*j+1
            stop = start+12*length
            while start < stop:
                step = min(stop-start, start//previous_cutoff)
                ordinary.append((start, step))
                start += step
        def paired():
            return sum(floor_difference(c*c, n, j, length) for j, length in regions)
        def previous():
            return sum(block_sum(n, d, length)-block_sum(n-1, d, length)
                       for d, length in ordinary)
        samples = {paired: [], previous: []}
        for rep in range(4):
            results = []
            for routine in ((previous, paired) if rep % 2 else (paired, previous)):
                start = process_time()
                results.append(routine())
                samples[routine].append(1000*(process_time()-start))
            assert results[0] == results[1]
        new, old = median(samples[paired]), median(samples[previous])
        print("Bits, previous blocks, denominator slots, paired and previous ms, ratio",
              n.bit_length(), len(ordinary), sum(length for _, length in ordinary),
              round(new, 5), round(old, 5), round(old/new, 2))


def whole_timings():
    base = 3**3 << 4
    n = 1+36*base**4
    cutoff = int(fmpz(n-1).root(3))+1

    def previous():
        short = sum(n//j-(n-1)//j for j in range(2, cutoff+1))
        return short+(tail(n, cutoff)-tail(n-1, cutoff))//2 == 0

    def paired():
        return count(base)[0] == 0

    def fixed():
        return (2*pow(5, (n-1)//12, n)-endpoint(base)) % n == 0

    samples = []
    for routine, repeats in ((previous, 1), (paired, 1), (fixed, 1000)):
        timings = []
        for _ in range(3):
            start = process_time()
            for i in range(repeats):
                assert routine()
            timings.append(1000*(process_time()-start)/repeats)
        samples.append(median(timings))
    print("Full prime, ms previous, paired, direct power, gain over previous",
          n, *(round(x, 6) for x in samples), round(samples[0]/samples[1], 2))


def possible_layers():
    """A is divisible by 2^34 and 3^17, leaving the low digits fixed."""
    allowed = []
    for h in range(1, LAST_LAYER+1):
        value = h*(36*h+1)
        odd = value
        while odd % 4 == 0:
            odd //= 4
        third = value
        while third % 9 == 0:
            third //= 9
        assert value < min(2**31, 3**16)
        if odd % 8 == 1 and third % 3 == 1:
            allowed.append(h)
    assert len(allowed) == 64
    return np.array(allowed, dtype=np.int64)


def layer_table(prime, layers):
    """For each A mod p, one bit per still possible layer."""
    squares = np.zeros(prime, dtype=np.uint8)
    squares[np.arange(prime)**2 % prime] = 1
    possible = (np.arange(prime)[:, None]*(72*layers+1)+layers*(36*layers+1)) % prime
    return np.packbits(squares[possible], axis=1, bitorder="little").view("<u8").ravel()


def residues(prime, r, v):
    """A=9^r 4^v/12 on the field, valid after reducing exponents mod (p−1)/2."""
    period = (prime-1)//2
    four = np.array([pow(4, j, prime) for j in range(period)])
    nine = np.array([pow(9, j, prime) for j in range(period)])
    return four[v % period]*nine[r % period]*pow(12, -1, prime) % prime


def terminal():
    start = process_time()
    assert 76**2 < (LAST_LAYER+1)*(6-arb(912)/arb(2)**HEIGHT)
    assert (arb(76).log()+HEIGHT*arb(2).log())/arb(10).log() > 25_000_002
    flags = survivor_flags()
    assert flags.sum() == SURVIVORS
    layers = possible_layers()
    pairs = np.arange(PERIOD**2, dtype=np.int64)
    active = np.full(len(pairs), 2**64-1, dtype=np.uint64)
    primes = [p for p in small_primes(761) if p > 3]
    shared = [p for p in primes if 2*PERIOD % (p-1) == 0]
    for p in shared:
        table = layer_table(p, layers)
        active &= table[residues(p, pairs//PERIOD, pairs % PERIOD)]
    remaining = []
    for lo in range(0, len(flags), 262144):
        r = np.flatnonzero(flags[lo:lo+262144])+lo+1
        v = HEIGHT-r-2*floors(r)
        assert np.all(v >= 18) and np.all(r >= 9)
        bits = active[(r % PERIOD)*PERIOD+(v % PERIOD)]
        selected = bits != 0
        remaining.append((r[selected], v[selected], bits[selected]))
    r, v, bits = [np.concatenate(parts) for parts in zip(*remaining)]
    assert np.count_nonzero(active) == 2908 and len(bits) == 115188
    assert int(np.bitwise_count(bits).sum()) == len(bits)
    print("Eligible layers, common primes, active 360×360 cells, positions, pairs",
          len(layers), shared, int(np.count_nonzero(active)), len(bits), int(np.bitwise_count(bits).sum()))
    tested = len(shared)
    for p in primes:
        if p in shared:
            continue
        mask = layer_table(p, layers)
        bits &= mask[residues(p, r, v)]
        selected = bits != 0
        r, v, bits = r[selected], v[selected], bits[selected]
        tested += 1
        if tested % 5 == 0 or not len(bits):
            print("Primes, latest p, remaining positions, pairs",
                  tested, p, len(bits), int(np.bitwise_count(bits).sum()))
        if not len(bits):
            break
    print("Terminal mask CPU seconds", round(process_time()-start, 4))
    assert tested == 34 and not len(bits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.prec = 144
    ctx.threads = 1
    terminal()
    controls()
    timings()
    whole_timings()
