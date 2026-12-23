"""Sum positive circle representations on a whole interval using neighboring Farey slopes."""
from math import gcd, isqrt
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_circle_arcs import check_final
from grid_circle_single import PHI, POWER, Q, RESIDUE, bounds
from grid_circle_tracks import ROWS, accepts, weighted_row
from grid_record_pixels import viewer_rows
from grid_strip_holdout import small_primes

WIDTH = 1 << 25


def window_bound():
    bounds()
    # Use the same marginal estimates as the single-row calculation.
    a, b = arb("1.62860429e-8"), arb("1.62860529e-8")
    log_x = POWER*arb(2).log()
    log_z = arb("0.499")*log_x
    exponent = sum(arb(1)/(k*(k-1)) for k in range(2, 201) if gcd(k, Q) == 1)
    average = (exponent+arb(1)/200).exp()
    main = 2*average*(Q/(PHI*log_z))**2
    remainder = (2*log_z-log_x).exp()*(1+log_z)**2
    ratio = (main+remainder)/b**2
    assert ratio < arb("8.55")
    per_window = (10*WIDTH*a-arb("8.55")*(WIDTH*b)**2)/30
    success = 1-(1-per_window)**ROWS
    assert success > arb("0.51")
    print("Ordered-pair coefficient, per window and seven windows", ratio, per_window, success)
    print("Positions per window, total, packed MiB at two bits", WIDTH, ROWS*WIDTH, WIDTH >> 22)


def directions(h):
    """Successive Farey fractions v/d and their left and right mediant boundaries."""
    a, b, v, d = 0, 1, 1, h
    yield 0, 1, 0, 1, 1, h+1
    while v != d:
        k = (h+b)//d
        c, e = k*v-a, k*d-b
        yield v, d, a+v, b+d, v+c, d+e
        a, b, v, d = v, d, c, e
    yield 1, 1, a+1, b+1, 1, 1


def points(low, width, h=None):
    """Each positive solution u > t gets exactly one angular cell, even on a boundary."""
    assert low >= RESIDUE and low % Q == RESIDUE and width >= 1
    high = low+Q*(width-1)
    if h is None:
        h = int(fmpz(high).root(6))
    assert h >= 1
    loss = low//((h+1)**2)
    max_cross = isqrt(high)//(h+1)
    for v, d, left, den_left, right, den_right in directions(h):
        scale = d*d+v*v
        bottom, top = low*scale, high*scale
        last = isqrt(top)
        first = isqrt(bottom-loss-1)+1
        if first > last:
            continue
        slope = -v*pow(d, -1, scale) % scale
        for projection in range(first, last+1):
            square = projection*projection
            largest = min(max_cross, isqrt(top-square))
            smallest = isqrt(bottom-square-1)+1 if bottom > square else 0
            if smallest > largest:
                continue
            residue = slope*projection % scale
            for sign in (1, -1):
                start = smallest if sign > 0 else max(1, smallest)
                start += (sign*residue-start) % scale
                for size in range(start, largest+1, scale):
                    norm = (square+size*size)//scale
                    if norm % Q != RESIDUE:
                        continue
                    cross = sign*size
                    u = (d*projection-v*cross)//scale
                    t = (v*projection+d*cross)//scale
                    if 0 < t < u and left*u <= den_left*t and den_right*t < right*u:
                        assert u*u+t*t == norm and low <= norm <= high
                        yield (norm-low)//Q, (u if u % 2 else t)


def flags(low, width):
    """State 0 is empty, 1 is a sole primitive point, 2 is a definitive rejection."""
    states = bytearray(width)
    for index, odd in points(low, width):
        if states[index] or gcd(low+Q*index, odd) != 1:
            states[index] = 2
        else:
            states[index] = 1
    return bytes(int(state == 1) for state in states)


def direct(low, width):
    high = low+Q*(width-1)
    for u in range(2, isqrt(high)+1):
        first = isqrt(max(0, low-u*u-1))+1
        for t in range(first, min(u-1, isqrt(high-u*u))+1):
            norm = t*t+u*u
            if norm % Q == RESIDUE:
                yield (norm-low)//Q, (u if u % 2 else t)


def controls():
    for order in range(1, 32):
        directions_seen = [(v, d) for v, d, *_ in directions(order)]
        expected = [(v, d) for d in range(1, order+1) for v in range(d+1) if gcd(v, d) == 1]
        assert sorted(directions_seen) == sorted(expected)
    cases, labels, contacts = 0, 0, 0
    for index, width in ((0, 512), (170, 1), (311, 16), (10**4, 48),
                         (100_000, 64), (4_000_000, 257), (10**7, 37), (10**9, 9)):
        low = RESIDUE+Q*index
        expected = sorted(direct(low, width))
        for order in (1, 2, 3, 4, 7, 9, 16, 31, None):
            assert sorted(points(low, width, order)) == expected
            cases += 1
        sums = [0]*width
        for i, odd in expected:
            sums[i] += odd
        raw = flags(low, width)
        assert all(bool(flag) == accepts(low+i*Q, sums[i]) == bool(fmpz(low+i*Q).is_prime())
                   for i, flag in enumerate(raw))
        if index <= 4_000_000:
            data = viewer_rows(f"process.stdout.write(primeProgression({low+Q*(width-1)},{width},{Q}).reverse());")
            assert raw == data
        labels += width
        contacts += len(expected)
    print("Angular checks, labels, points", cases, labels, contacts)


def benchmark():
    for exponent in (20, 24, 28, 32):
        width = 8
        low = RESIDUE+Q*((1 << exponent)//Q)
        labels = [low+i*Q for i in range(width)]
        methods = [
            lambda: bytes(check_final(n) == (1, 1, 1) for n in labels),
            lambda: b"".join(flags(n, 1) for n in labels),
            lambda: flags(low, width),
            lambda: bytes(fmpz(n).is_prime() for n in labels),
        ]
        times = [[] for _ in methods]
        reference = methods[-1]()
        for trial in range(3):
            for offset in range(len(methods)):
                i = (trial+offset) % len(methods)
                repeats = (1, 5, 10, 500)[i]
                start = process_time()
                for _ in range(repeats):
                    result = methods[i]()
                times[i].append((process_time()-start)/repeats)
                assert result == reference
        seconds = list(map(median, times))
        print("Range, primes, microseconds old / one / shared / direct, shared gain", low, sum(reference),
              [round(t*1e6, 3) for t in seconds], round(seconds[0]/seconds[2], 2))


def full_width():
    """Use direct square rows where the annulus is broad. Test every label against a sieve."""
    start = WIDTH
    maximum = RESIDUE+Q*(start+WIDTH-1)
    assert RESIDUE+Q*start > isqrt(maximum)
    t0 = process_time()
    expected = bytearray([1])*WIDTH
    for p in small_primes(isqrt(maximum)):
        if Q % p == 0:
            continue
        first = (-RESIDUE*pow(Q, -1, p)-start) % p
        expected[first::p] = bytes(1+(WIDTH-1-first)//p)
    t1 = process_time()
    chunk = 1 << 21
    contacts = marks = unique = verified = 0
    for base in range(start, start+WIDTH, chunk):
        sums, counts = weighted_row(base+chunk-1, base)
        contacts += int(counts.sum())
        marks += int(np.count_nonzero(sums & 1))
        singles = np.flatnonzero(counts == 1)
        unique += len(singles)
        numbers = RESIDUE+Q*(base+singles)
        prime = np.zeros(chunk, np.uint8)
        prime[singles] = np.gcd(sums[singles], numbers) == 1
        verified += int(prime.sum())
        assert prime.tobytes() == expected[base-start:base-start+chunk]
    print("Width, last number, points, marks, unique, primes", WIDTH, maximum, contacts,
          marks, unique, verified)
    print("CPU seconds direct sieve, square rows and comparison", t1-t0, process_time()-t1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    window_bound()
    controls()
    benchmark()
    full_width()
