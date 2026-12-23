"""Read consecutive positions by the parity of cumulative disk counts."""
from math import gcd, isqrt
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_circle_cube import PHI, POWER, Q, RESIDUE, ROWS, add_extras, rates, verify_finalist
from grid_strip_holdout import small_primes

DEPTH = 21
LENGTH = 1 << DEPTH
ATTEMPTS = 26


def bounds():
    lower, upper, extra = rates()
    log_h = (POWER-6)*arb(2).log()
    log_z = arb("0.499")*log_h
    log_average = sum(arb(1)/(k*(k-1)) for k in range(13, 101) if gcd(k, Q) == 1)
    average = (log_average+arb(1)/100).exp()
    main = 2*average*(Q/(PHI*log_z))**2
    remainder = (2*log_z-log_h).exp()*(1+log_z)**2
    coefficient = arb("8.3")
    assert main+remainder < coefficient*upper**2
    good = LENGTH*lower-coefficient*(LENGTH*upper)**2-LENGTH*extra
    bad = LENGTH*extra
    first = good/(good+bad)*(1-(1-good-bad)**ATTEMPTS)
    print("Averaged pair upper coefficient", (main+remainder)/upper**2)
    print("Good lower, bad upper, first of 26 lower", good, bad, first)
    assert first > arb("0.50202")
    print("Disk bits, seconds each with half a year reserved for proof",
          2*ATTEMPTS+DEPTH, 365*86400/(2*(2*ATTEMPTS+DEPTH)))


def residues():
    """For each allowed x mod Q, tabulate positive y counts mod 2 by endpoint."""
    offsets = []
    for r in ROWS:
        roots = [0]+[int((y*y+r-RESIDUE) % Q == 0) for y in range(1, Q+1)]
        assert sum(roots) % 2 == 0
        prefix = bytes(np.bitwise_xor.accumulate(np.array(roots, np.uint8)))
        for x in range(1, Q+1, 2):
            if x*x % Q == r:
                offsets.append((x, prefix))
    return sorted(offsets)


def disk(index, offsets):
    radius_sq = Q*index+RESIDUE
    result = 0
    limit = isqrt(radius_sq)
    for start, prefix in offsets:
        for x in range(start, limit+1, Q):
            y = isqrt(radius_sq-x*x)
            result ^= prefix[y % Q]
    return result


def locate(start, offsets):
    left, right = start-1, start+LENGTH-1
    checks = {left: disk(left, offsets), right: disk(right, offsets)}
    if checks[left] == checks[right]:
        return None, checks
    while right-left > 1:
        mid = (left+right)//2
        checks[mid] = disk(mid, offsets)
        if checks[mid] == checks[left]:
            left = mid
        else:
            right = mid
    assert len(checks) == DEPTH+2
    return right, checks


def independent_sieve(start, length):
    """Direct sieve of the individual labels in a scaled interval."""
    end = Q*(start+length-1)+RESIDUE
    assert Q*start > isqrt(end)
    values = bytearray([1])*length
    for p in small_primes(isqrt(end)):
        if Q % p == 0:
            continue
        first = (-RESIDUE*pow(Q, -1, p)-start) % p
        if first < length:
            values[first::p] = bytes(1+(length-1-first)//p)
    return np.frombuffer(values, np.uint8)


def controls():
    # Eight disjoint windows at the actual width, with fixed starts for repeatability.
    start = 1 << 30
    width = 8*LENGTH
    t0 = process_time()
    offsets = residues()
    print("Allowed horizontal residues", len(offsets))
    runs = [locate(start+i*LENGTH, offsets) for i in range(8)]
    t1 = process_time()
    primes = independent_sieve(start, width)
    t2 = process_time()
    marks = add_extras(primes, start)
    t3 = process_time()
    total = 0
    for i, (result, checks) in enumerate(runs):
        base = i*LENGTH
        # The independently checked interval omits the common disk prefix.
        initial = checks[start+base-1]
        for end, bit in checks.items():
            expected = int(marks[base:end-start+1].sum()) % 2
            assert bit ^ initial == expected
        total += len(checks)
        value = None
        if result is not None:
            assert marks[result-start]
            value = Q*result+RESIDUE
            exact = verify_finalist(value) == (1, 1, 1)
            assert exact == bool(primes[result-start]) == bool(fmpz(value).is_prime())
        print("Window, primes, marks, queries, returned number", i,
              int(primes[base:base+LENGTH].sum()), int(marks[base:base+LENGTH].sum()),
              len(checks), value)
    print("Distinct labels, primes, marks, queries", width, int(primes.sum()), int(marks.sum()), total)
    print("CPU disk / direct sieve / independent extra marks", t1-t0, t2-t1, t3-t2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 150
    ctx.threads = 1
    bounds()
    controls()
