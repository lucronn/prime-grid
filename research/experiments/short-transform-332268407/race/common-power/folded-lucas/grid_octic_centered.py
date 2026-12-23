"""Compute shifted divisor scores on a common grid without supplied components."""
from math import isqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_octic import LAST, value
from grid_octic_layers import END
from grid_octic_strips import pixels


def blocks(primes, limit, prefix=1, start=0):
    """All d up to limit with only allowed prime divisors, in sorted factor order."""
    stop = int(np.searchsorted(primes, limit//prefix, side="right"))
    for lo in range(start, stop, 65_536):
        yield prefix*primes[lo:min(lo+65_536, stop)].astype(np.int64)
    cutoff = int(np.searchsorted(primes, isqrt(limit//prefix), side="right"))
    for i in range(start, cutoff):
        yield from blocks(primes, limit, prefix*int(primes[i]), i)


def centered_score(n, lower, delta):
    """Only positive summands. Complementary divisor pairs have equal terms."""
    log_two = arb(2).log()
    length = arb(n).log()/log_two
    z = length+delta
    scale = arb.pi()/z
    mass, slope = arb(0), arb(0)
    for d in lower:
        assert d*d < n and n % d == 0
        x = arb(d).log()/log_two
        angle = scale*(x+delta/2)
        mass += angle.sin()
        slope += scale*(length/2-x)*angle.cos()/z
    assert mass > 0 and slope > 0
    return delta*slope/mass


def sweep(batch):
    """Read the two progressions once. Include composite divisors in the sum."""
    primes = pixels()
    limit = isqrt(max(batch.values()))
    assert limit <= LAST
    lower = {t: [1] for t in batch}
    total = comparisons = 0
    roots = {t: isqrt(n) for t, n in batch.items()}
    for d in blocks(primes, limit):
        total += len(d)
        # d = 48k+r and the larger divisor must also be r modulo 48.
        r = d % 48
        target = (r*d-1)//48
        for t, n in batch.items():
            if d[0] > roots[t]:
                continue
            stop = np.searchsorted(d, roots[t], side="right")
            comparisons += stop
            matched = ((n-1)//48-target[:stop]) % d[:stop] == 0
            lower[t].extend(d[:stop][matched].tolist())
    print("Max smaller divisor, shared positions, label comparisons", limit, total, comparisons)
    print("Smaller divisors including 1", sum(map(len, lower.values())))
    return lower


def position_bound():
    """A subset of the positions left by the extended screen."""
    count = 0
    for a in range(END, 2**33-7, 48):
        for r in (1, 7):
            if fmpz(a+r).is_prime():
                count += 1
            if count == 4096:
                assert 33*count*1023 < 166_096_406
                print("Prime positions above cutoff, last, log2 position bound", count, a+r, count*10)
                return
    raise AssertionError("Insufficient eligible primes")


def run():
    ctx.prec = 160
    ctx.threads = 1
    # The entire t = 4 mod 14 progression for which the square root fits onscreen.
    grid = {t: value(t) for t in range(-94, 89, 14)}
    assert min(value(-108), value(102)) > LAST**2
    assert all(n % 48 == 1 and n % 7 == 5 for n in grid.values())
    start = process_time()
    lower = sweep(grid)
    delta = arb(2)**-116
    scores = {t: centered_score(n, lower[t], delta) for t, n in grid.items()}
    sums = [sum(q*t**j for t, q in scores.items()) for j in range(4)]
    print("Shifted moments", [s.str(15) for s in sums])
    print("Python CPU seconds", round(process_time()-start, 4))
    start = process_time()
    actual = [t for t, n in grid.items() if fmpz(n).is_prime()]
    print("Independent prime inputs, FLINT CPU seconds", actual, round(process_time()-start, 6))
    assert all(abs(q-int(t in actual)) < 3*delta for t, q in scores.items())
    assert all(abs(s-sum(t**j for t in actual)) < arb(1)/8 for j, s in enumerate(sums))
    # Independent divisor sets, including prime powers, used only for validation.
    for t, n in grid.items():
        divisors = [1]
        for p, exponent in fmpz(n).factor():
            divisors = [d*int(p)**e for d in divisors for e in range(exponent+1)]
        assert sorted(lower[t]) == sorted(d for d in divisors if d*d < n)
    assert 5_504_563*(1 << 87)*3*delta < arb(1)/16
    print("Maximum composite score", max(float(q) for t, q in scores.items() if t not in actual))
    print("Minimum prime score exceeds 1 - 2^-116",
          all(scores[t] > 1-delta for t in actual))
    position_bound()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run()
